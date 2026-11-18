package org.reactome.release;

import org.gk.model.ReactomeJavaConstants;
import org.reactome.curation.model.SimpleInstance;

import java.util.*;

import static org.reactome.release.GOAGeneratorConstants.*;
import static org.reactome.release.GOAGeneratorConstants.N_MENINGITIDIS_CROSS_REFERENCE;
import static org.reactome.release.GOAGeneratorConstants.S_AUREUS_CROSS_REFERENCE;
import static org.reactome.release.GOAGeneratorConstants.S_TYPHIMURIUM_CROSS_REFERENCE;
import static org.reactome.release.GOAGeneratorConstants.T_GONDII_CROSS_REFERENCE;

public abstract class AnnotationBuilder {
    // CrossReference IDs of excluded microbial species:
    // C. trachomatis, E. coli, N. meningitidis, S. typhimurium, S. aureus, and T. gondii
    private static final List<String> microbialSpeciesToExclude = Arrays.asList(
        C_TRACHOMATIS_CROSS_REFERENCE, E_COLI_CROSS_REFERENCE, N_MENINGITIDIS_CROSS_REFERENCE,
        S_AUREUS_CROSS_REFERENCE, S_TYPHIMURIUM_CROSS_REFERENCE, T_GONDII_CROSS_REFERENCE
    );

    private static Map<String, Integer> dates = new HashMap<>();

    private CuratorToolAPI curatorToolAPI;

    public AnnotationBuilder(CuratorToolAPI curatorToolAPI) {
        this.curatorToolAPI = curatorToolAPI;
    }

    /**
     * Checks the protein to determine if it is invalid (no species or not from UniProt) or has a species that is one
     * in a pre-determined list of microbial species (C. trachomatis, E. coli, N. meningitidis, S. typhimurium,
     * S. aureus, and T. gondii).
     *
     * Returns a String describing the first issue found or an empty String if there is no issue.
     *
     * @param protein Protein to check for issue disqualifying it for using in GAF annotation
     * @return -- String describing first issue found or an empty String if no issue.
     */
    public String getAnyIssueForAnnotationDisqualification(SimpleInstance protein) {
        throwIfSimpleInstanceIsNotAnEWAS(protein);

        String proteinIssue = "";
        if (!isValidProtein(protein)) {
            proteinIssue = protein.getDisplayName() + " is an invalid protein, skipping GO annotation";
        } else if (hasExcludedMicrobialSpecies(protein)) {
            proteinIssue = protein.getDisplayName() + " is from an excluded microbial species, " +
                "skipping GO annotation";
        }

        return proteinIssue;
    }

    public static String getDateForGOALine(String goaLine) {
        return dates.get(goaLine).toString();
    }

    /**
     * Builds most of the GO annotation line that will be added to gene_association.reactome.
     *
     * @param protein -- SimpleInstance, protein for which to get an annotation line.
     * @param goLetter -- String, can be "C", "F" or "P" for Cellular Component, Molecular Function, or Biological
     * Process annotations, respectively.
     * @param goQualifier -- String, GO Qualifier that describes the association meaning between a protein and a
     * GO term
     * @param goAccession -- String, GO accession taken from the protein/catalyst/reaction instance.
     * @param eventIdentifier -- String, StableIdentifier of the protein/catalyst/reaction. Will have either a
     * 'REACTOME' or 'PMID' prefix.
     * @param evidenceCode -- String, Will be either "TAS" (Traceable Author Statement) or "EXP" (Experimentally
     * Inferred). Most will be TAS, unless there is a PMID accession.
     * @return -- GO annotation line, excluding the DateTime and 'Reactome' columns.
     */
    String generateGOALine(SimpleInstance protein, String goLetter, String goQualifier,
                                         String goAccession, String eventIdentifier, String evidenceCode) {

        throwIfSimpleInstanceIsNotAnEWAS(protein);

        List<String> goaLine = new ArrayList<>();
        goaLine.add(UNIPROT_KB_STRING);
        goaLine.add(getReferenceEntityIdentifier(protein));
        goaLine.add(getSecondaryIdentifier(protein));
        goaLine.add(goQualifier);
        goaLine.add(goAccession);
        goaLine.add(eventIdentifier);
        goaLine.add(evidenceCode);
        goaLine.add("");
        goaLine.add(goLetter);
        goaLine.add("");
        goaLine.add("");
        goaLine.add(PROTEIN_STRING);
        goaLine.add(TAXON_PREFIX + getTaxonIdentifier(protein));
        return String.join("\t", goaLine);
    }

    /**
     * Returns the "Reactome Identifier" used in GO Annotation File (GAF) annotations.  The identifier is the prefix
     * "REACTOME:" and a stable identifier, for example, REACTOME:R-HSA-12345
     * @param reactionLikeEvent Reactome reactionLikeEvent instance
     * @return String Reactome Identifier, for example, "REACTOME:R-HSA-12345"
     */
    String getReactomeIdentifier(SimpleInstance reactionLikeEvent) {
        return REACTOME_IDENTIFIER_PREFIX + getStableIdentifierIdentifier(reactionLikeEvent);
    }

    /**
     * Returns the value for the 'secondaryIdentifier' column in the GOA line.
     * @param protein -- SimpleInstance, protein from which to get a secondary identifier.
     * @return -- String, value taken from the secondaryIdentifier, geneName or identifier attributes, whichever is
     * not null.  NOTE:  This method of obtaining a secondary identifier is only used in the GO association file
     * generation.  It is a secondary identifier for GO and not exactly equivalent for the secondary identifier for
     * Reference Gene Products in Reactome
     */
    String getSecondaryIdentifier(SimpleInstance protein) {
        SimpleInstance referenceEntity = getReferenceEntityFromProtein(protein);

        List<String> secondaryIdentifiers =
            (List<String>) referenceEntity.getAttribute(ReactomeJavaConstants.secondaryIdentifier);
        List<String> geneNames =
            (List<String>) referenceEntity.getAttribute(ReactomeJavaConstants.geneName);
        if (secondaryIdentifiers != null) {
            return secondaryIdentifiers.get(0);
        } else if (geneNames != null) {
            return geneNames.get(0);
        } else {
            return referenceEntity.getAttribute(ReactomeJavaConstants.identifier).toString();
        }
    }

    /**
     * Finds most recent modification date for a GOA line. This is a bit of a moving target since GOA lines can be
     * generated convergently for each type of GO annotation. Depending on if it is looking at the individual protein
     * or whole reaction level, the date attribute may not be the most recent. If it is found that the goaLine was
     * generated earlier but that a more recent modification date exists based on the entity that is currently being
     * checked, then it will just update that date value in the hash associated with the line. (Yes, this is weird).
     * @param entityInst -- SimpleInstance, Protein/catalyst/reaction that is receiving a GO annotation.
     * @param goaLine -- String, GO annotation line, used for checking the 'dates' structure.
     * @return -- int, parsed from the dateTime of the entityInst's modified or created attributes.
\     */
    void assignDateForGOALine(SimpleInstance entityInst, String goaLine) {
        int instanceDate;
        SimpleInstance latestModifiedInstance = (SimpleInstance) entityInst.getAttribute(ReactomeJavaConstants.modified);
        if (latestModifiedInstance != null) {
            latestModifiedInstance = getCuratorToolAPI().inflate(latestModifiedInstance);
            instanceDate = getDate(latestModifiedInstance);
        } else {
            SimpleInstance createdInst = (SimpleInstance) entityInst.getAttribute(ReactomeJavaConstants.created);
            createdInst = getCuratorToolAPI().inflate(createdInst);
            instanceDate = getDate(createdInst);
        }

        // Stores date in global hash that allows date value to be updated if a more recent date was found.
        if (dates.get(goaLine) == null || instanceDate > dates.get(goaLine)) {
            dates.put(goaLine, instanceDate);
        }
    }

    /**
     * Verifies existence of the protein's ReferenceEntity and Species, and that the ReferenceDatabase associated with
     * the ReferenceEntity is from UniProt.
     * @param protein -- SimpleInstance, Protein to check for correct ReferenceEntity (i.e. UniProt) and existence of
     * species
     * @return -- true/false indicating protein validity.
     */
    private boolean isValidProtein(SimpleInstance protein) {
        return proteinHasSpecies(protein) &&
            getReferenceDatabaseNameForReferenceEntity(protein).equals(UNIPROT_STRING);
    }

    private boolean proteinHasSpecies(SimpleInstance protein) {
        return getSpecies(protein) != null;
    }

    private String getReferenceDatabaseNameForReferenceEntity(SimpleInstance protein) {
        SimpleInstance referenceDatabase = getReferenceDatabaseForReferenceEntity(protein);

        return referenceDatabase != null ? referenceDatabase.getDisplayName() : "";
    }

    private SimpleInstance getReferenceDatabaseForReferenceEntity(SimpleInstance protein) {
        SimpleInstance referenceEntity = getReferenceEntityFromProtein(protein);

        return referenceEntity != null ?
            (SimpleInstance) referenceEntity.getAttribute(ReactomeJavaConstants.referenceDatabase) :
            null;
    }

    private String getReferenceEntityIdentifier(SimpleInstance protein) {
        SimpleInstance referenceEntity = getReferenceEntityFromProtein(protein);
        if (referenceEntity == null) {
            System.out.println(
                "WARNING: " + protein.getDisplayName() + "(" + protein.getDbId() + ") has no reference entity"
            );
            return "";
        }

        referenceEntity = getCuratorToolAPI().inflate(referenceEntity);
        return (String) referenceEntity.getAttribute(ReactomeJavaConstants.identifier);
    }

    /**
     * Retrieves the Reference Entity for the Protein.
     * @param protein Protein for which to retrieve the reference entity
     * @return SimpleInstance representing the protein's reference entity (or null if the protein has no reference entity)
     */
    private SimpleInstance getReferenceEntityFromProtein(SimpleInstance protein) {
        throwIfSimpleInstanceIsNotAnEWAS(protein);

        SimpleInstance referenceEntity = (SimpleInstance) protein.getAttribute(ReactomeJavaConstants.referenceEntity);
        if (referenceEntity == null) {
            return null;
            //throw new RuntimeException("No reference entity for " + protein.getDisplayName() + "(" + protein.getDbId() + ")");
        }
        return getCuratorToolAPI().inflate(referenceEntity);
    }

    private SimpleInstance getSpecies(SimpleInstance instance) {
        return (SimpleInstance) instance.getAttribute(ReactomeJavaConstants.species);
    }

    /**
     * Checks if the protein's species is from an microbial taxon that is excluded from being used in GO annotation.
     * @param protein -- SimpleInstance, Protein of which to check its species' CrossReference identifier.
     * @return -- true if the taxonIdentifier is found in the microbialSpeciesToExclude array, false if not.
     */
    private boolean hasExcludedMicrobialSpecies(SimpleInstance protein) {
        return microbialSpeciesToExclude.contains(getTaxonIdentifier(protein));
    }

    /**
     * Retrieves date from instance and formats it for GO annotation file.
     * @param instanceEditInst -- SimpleInstance, instanceEdit from either a Modified or Created instance.
     * @return -- Integer, from instanceEdit's dateTime. Parsed to remove the Timestamp.
     */
    private static int getDate(SimpleInstance instanceEditInst) {
        return Integer.valueOf(
            instanceEditInst.getAttribute(ReactomeJavaConstants.dateTime)
                .toString()
                .split(" ")[0]
                .replaceAll("-", "")
        );
    }

    /**
     * Gets the taxon identifier associated with the species of the protein
     * @param protein SimpleInstance, Protein for which to obtain the taxon identifier (indirectly through its species)
     * @return -- Taxon identifier
     */
     String getTaxonIdentifier(SimpleInstance protein) {
        throwIfSimpleInstanceIsNotAnEWAS(protein);

        SimpleInstance speciesInst = (SimpleInstance) protein.getAttribute(ReactomeJavaConstants.species);
        speciesInst = getCuratorToolAPI().inflate(speciesInst);

        SimpleInstance crossReference = getFirstCrossReference(speciesInst);
        if (crossReference != null) {
            crossReference = getCuratorToolAPI().inflate(crossReference);
            return (String) crossReference.getAttribute(ReactomeJavaConstants.identifier);
        } else {
            throw new RuntimeException(speciesInst + " has no cross-reference");
        }
    }

    private void throwIfSimpleInstanceIsNotAnEWAS(SimpleInstance instance) {
        if (!instance.getSchemaClassName().equals(ReactomeJavaConstants.EntityWithAccessionedSequence)) {
            throw new IllegalArgumentException(instance.getDisplayName() + " is not an EWAS");
        }
    }

    private SimpleInstance getFirstCrossReference(SimpleInstance speciesInst) {
         List<SimpleInstance> crossReferences =
             (List<SimpleInstance>) speciesInst.getAttribute(ReactomeJavaConstants.crossReference);
         return crossReferences != null && !crossReferences.isEmpty() ?
             crossReferences.get(0) : null;
    }

    /**
     * Retrieves the stable identifier string associated with the incoming instance
     * @param eventInst -- SimpleInstance, Reaction or other Event instance
     * @return -- String, stable identifier string
     */
    private String getStableIdentifierIdentifier(SimpleInstance eventInst) {
        SimpleInstance stableIdentifierInst =
            (SimpleInstance) eventInst.getAttribute(ReactomeJavaConstants.stableIdentifier);

        stableIdentifierInst = getCuratorToolAPI().inflate(stableIdentifierInst);

        return stableIdentifierInst.getAttribute(ReactomeJavaConstants.identifier).toString();
    }

    CuratorToolAPI getCuratorToolAPI() {
         return this.curatorToolAPI;
    }
}
