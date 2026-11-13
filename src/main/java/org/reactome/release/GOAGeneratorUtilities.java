package org.reactome.release;

import org.apache.logging.log4j.LogManager;
import org.apache.logging.log4j.Logger;
import org.gk.model.ReactomeJavaConstants;
import org.reactome.curation.model.SimpleInstance;
import org.reactome.server.graph.domain.model.DatabaseObject;
import org.reactome.server.graph.domain.model.EntitySet;

import java.time.Instant;
import java.time.ZoneId;
import java.time.format.DateTimeFormatter;
import java.util.*;

import static org.reactome.release.GOAGeneratorConstants.*;

public class GOAGeneratorUtilities {
    private static final Logger logger = LogManager.getLogger();

    // CrossReference IDs of excluded microbial species:
    // C. trachomatis, E. coli, N. meningitidis, S. typhimurium, S. aureus, and T. gondii
    private static final List<String> microbialSpeciesToExclude = Arrays.asList(
        C_TRACHOMATIS_CROSS_REFERENCE, E_COLI_CROSS_REFERENCE, N_MENINGITIDIS_CROSS_REFERENCE,
        S_AUREUS_CROSS_REFERENCE, S_TYPHIMURIUM_CROSS_REFERENCE, T_GONDII_CROSS_REFERENCE
    );
    private static Map<String, Integer> dates = new HashMap<>();

    private GOAGeneratorUtilities() {
        // No-op constructor to ensure the class is used only by static access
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
     * @throws Exception -- Thrown if there is a problem in retrieving information from the database for species or
     * reference database
     */
    public static String getAnyIssueForAnnotationDisqualification(SimpleInstance protein) throws Exception {
        throwIfGKInstanceIsNotAnEWAS(protein);

        String proteinIssue = "";
        if (!isValidProtein(protein)) {
            proteinIssue = protein.getDisplayName() + " is an invalid protein, skipping GO annotation";
        } else if (hasExcludedMicrobialSpecies(protein)) {
            proteinIssue = protein.getDisplayName() + " is from an excluded microbial species, " +
                "skipping GO annotation";
        }

        return proteinIssue;
    }

    /**
     * Retrieves protein instances from a CatalystActivity instance's "activeUnit" attribute (or "physicalEntity"
     * attribute when the "activeUnit" is empty) when the attribute value is either:
     * 1) An EWAS
     * 2) An EntitySet whose members are exclusively EWASs
     * @param catalystActivity -- SimpleInstance, CatalystActivity instance from a ReactionlikeEvent
     * @return Set of GKInstances, retrieved protein instances from either ActiveUnit or PhysicalEntity.
     * NOTE: Returns an empty set if the CatalystActivity's ActiveUnit (or PhysicalEntity if ActiveUnit is empty) is
     * not an EWAS or EntitySet with only member EWASs.
     * @throws Exception -- MySQLAdaptor exception.
     */
    public static Set<SimpleInstance> getGOAnnotatableProteinsFromCatalystActivity(SimpleInstance catalystActivity)
        throws Exception {

        String warningMessage = validateCatalystActivity(catalystActivity);
        if (!warningMessage.isEmpty()) {
            logger.warn(warningMessage);
            return new HashSet<>();
        }

        Set<SimpleInstance> proteinInstances = new HashSet<>();
        SimpleInstance activeUnitOrPhysicalEntity = getActiveUnitIfFilledOrElsePhysicalEntity(catalystActivity);
        if (isAnEWAS(activeUnitOrPhysicalEntity)) {
            proteinInstances.add(activeUnitOrPhysicalEntity);
        } else if (isASetWithOnlyEWASMembers(activeUnitOrPhysicalEntity)) {
            proteinInstances.addAll(
                (Collection<? extends SimpleInstance>) activeUnitOrPhysicalEntity.getAttribute(ReactomeJavaConstants.hasMember)
            );
        }
        return proteinInstances;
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
    public static String generateGOALine(SimpleInstance protein, String goLetter, String goQualifier,
                                         String goAccession, String eventIdentifier, String evidenceCode) {

        throwIfGKInstanceIsNotAnEWAS(protein);

        List<String> goaLine = new ArrayList<>();
        goaLine.add(UNIPROT_KB_STRING);
        goaLine.add(
            getReferenceEntityFromProtein(protein).getAttribute(ReactomeJavaConstants.identifier).toString()
        );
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
    public static String getReactomeIdentifier(SimpleInstance reactionLikeEvent) {
        return REACTOME_IDENTIFIER_PREFIX + getStableIdentifierIdentifier(reactionLikeEvent);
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
     * @throws Exception -- MySQLAdaptor exception.
     */
    public static void assignDateForGOALine(SimpleInstance entityInst, String goaLine) {
        int instanceDate;
        Collection<SimpleInstance> modifiedInstances = (Collection<SimpleInstance>) entityInst.getAttribute(ReactomeJavaConstants.modified);
        if (!modifiedInstances.isEmpty()) {
            List<SimpleInstance> modifiedInstancesList = new ArrayList<>(modifiedInstances);
            SimpleInstance mostRecentModifiedInst = modifiedInstancesList.get(modifiedInstancesList.size() - 1);
            instanceDate = getDate(mostRecentModifiedInst);
        } else {
            SimpleInstance createdInst = (SimpleInstance) entityInst.getAttribute(ReactomeJavaConstants.created);
            instanceDate = getDate(createdInst);
        }

        // Stores date in global hash that allows date value to be updated if a more recent date was found.
        if (dates.get(goaLine) == null || instanceDate > dates.get(goaLine)) {
            dates.put(goaLine, instanceDate);
        }
    }

    public static String getDateForGOALine(String goaLine) {
        return dates.get(goaLine).toString();
    }

    /**
     * Verifies existence of the protein's ReferenceEntity and Species, and that the ReferenceDatabase associated with
     * the ReferenceEntity is from UniProt.
     * @param protein -- GKInstance, Protein to check for correct ReferenceEntity (i.e. UniProt) and existence of
     * species
     * @return -- true/false indicating protein validity.
     * @throws Exception -- MySQLAdaptor exception.
     */
    static boolean isValidProtein(SimpleInstance protein) {
        return proteinHasSpecies(protein) &&
            getReferenceDatabaseNameForReferenceEntity(protein).equals(UNIPROT_STRING);
    }

    /**
     * Retrieves the Reference Entity for the Protein.
     * @param protein Protein for which to retrieve the reference entity
     * @return SimpleInstance representing the protein's reference entity (or null if the protein has no reference entity)
     * @throws IllegalArgumentException Thrown if the "protein" argument is not an EWAS
     * @throws Exception Thrown if there is a problem in retrieving the protein's reference entity from the database
     */
    static SimpleInstance getReferenceEntityFromProtein(SimpleInstance protein) {
        throwIfGKInstanceIsNotAnEWAS(protein);

        return (SimpleInstance) protein.getAttribute(ReactomeJavaConstants.referenceEntity);
    }

    /**
     * Gets the taxon identifier associated with the species of the protein
     * @param protein SimpleInstance, Protein for which to obtain the taxon identifier (indirectly through its species)
     * @return -- Taxon identifier
     */
    static String getTaxonIdentifier(SimpleInstance protein) {
        throwIfGKInstanceIsNotAnEWAS(protein);

        SimpleInstance speciesInst = (SimpleInstance) protein.getAttribute(ReactomeJavaConstants.species);

        return ((SimpleInstance) speciesInst.getAttribute(ReactomeJavaConstants.crossReference))
            .getAttribute(ReactomeJavaConstants.identifier).toString();
    }

    /**
     * Returns the value for the 'secondaryIdentifier' column in the GOA line.
     * @param protein -- SimpleInstance, protein from which to get a secondary identifier.
     * @return -- String, value taken from the secondaryIdentifier, geneName or identifier attributes, whichever is
     * not null.  NOTE:  This method of obtaining a secondary identifier is only used in the GO association file
     * generation.  It is a secondary identifier for GO and not exactly equivalent for the secondary identifier for
     * Reference Gene Products in Reactome
     * @throws Exception -- MySQLAdaptor exception.
     */
    static String getSecondaryIdentifier(SimpleInstance protein) {
        SimpleInstance referenceEntity = getReferenceEntityFromProtein(protein);
        if (referenceEntity.getAttribute(ReactomeJavaConstants.secondaryIdentifier) != null) {
            return referenceEntity.getAttribute(ReactomeJavaConstants.secondaryIdentifier).toString();
        } else if (referenceEntity.getAttribute(ReactomeJavaConstants.geneName) != null) {
            return referenceEntity.getAttribute(ReactomeJavaConstants.geneName).toString();
        } else {
            return referenceEntity.getAttribute(ReactomeJavaConstants.identifier).toString();
        }
    }

    /**
     * Checks if the protein's species is from an microbial taxon that is excluded from being used in GO annotation.
     * @param protein -- SimpleInstance, Protein of which to check its species' CrossReference identifier.
     * @return -- true if the taxonIdentifier is found in the microbialSpeciesToExclude array, false if not.
     */
    static boolean hasExcludedMicrobialSpecies(SimpleInstance protein) {
        return microbialSpeciesToExclude.contains(getTaxonIdentifier(protein));
    }

    /**
     * Retrieves the stable identifier string associated with the incoming instance
     * @param eventInst -- SimpleInstance, Reaction or other Event instance
     * @return -- String, stable identifier string
     */
    static String getStableIdentifierIdentifier(SimpleInstance eventInst) {
        SimpleInstance stableIdentifierInst =
            (SimpleInstance) eventInst.getAttribute(ReactomeJavaConstants.stableIdentifier);

        return stableIdentifierInst.getAttribute(ReactomeJavaConstants.identifier).toString();
    }

    /**
     * Returns the current (today's) date in the format YYYYMMDD (e.g. 20210322)
     * @return Today's date as a String formatted as YYYYMMDD
     */
    static String getCurrentDateAsYYYYMMDD() {
        return Instant.now().atZone(ZoneId.systemDefault()).format(DateTimeFormatter.ofPattern("yyyy-MM-dd"));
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

    private static SimpleInstance getActiveUnitIfFilledOrElsePhysicalEntity(SimpleInstance catalystActivity) {
        SimpleInstance activeUnitInst = (SimpleInstance) catalystActivity.getAttribute(ReactomeJavaConstants.activeUnit);

        if (activeUnitInst != null) {
            return activeUnitInst;
        } else {
            return (SimpleInstance) catalystActivity.getAttribute(ReactomeJavaConstants.physicalEntity);
        }
    }

    private static String validateCatalystActivity(SimpleInstance catalystActivity) throws Exception {
        SimpleInstance activeUnitOrPhysicalEntity = getActiveUnitIfFilledOrElsePhysicalEntity(catalystActivity);
        String warningMessage = "";
        if (activeUnitOrPhysicalEntity == null) {
            warningMessage = "Active Unit/Physical Entity in " + catalystActivity.getDisplayName() +
                " is null - skipping annotation";
        } else if (!hasCompartment(activeUnitOrPhysicalEntity)) {
            warningMessage = "Active Unit/Physical Entity " + activeUnitOrPhysicalEntity.getDisplayName() +
                " has no compartment in Catalyst Activity " + catalystActivity.getDisplayName() + " -" +
                " skipping annotation";
        } else if (!isAnEWAS(activeUnitOrPhysicalEntity) && !isASetWithOnlyEWASMembers(activeUnitOrPhysicalEntity)) {
            warningMessage = "Active Unit/Physical Entity " + activeUnitOrPhysicalEntity.getDisplayName() +
                " is not an EWAS or an EntitySet with only EWAS members - skipping annotation";
        }
        return warningMessage;
    }

    /**
     * Shared catalyst validation method between MolecularFunction and BiologicalProcess classes that checks for
     * existence of compartment attribute.
     * @param catalystPEInst -- PhysicalEntity attribute from a Catalyst instance
     * @return -- true/false indicating PhysicalEntity validity.
     */
    private static boolean hasCompartment(SimpleInstance catalystPEInst) {
        return catalystPEInst != null && catalystPEInst.getAttribute(ReactomeJavaConstants.compartment) != null;
    }

    private static boolean isAnEWAS(SimpleInstance physicalEntity) {
        return physicalEntity.getSchemaClassName().equals(ReactomeJavaConstants.EntityWithAccessionedSequence);
    }

    private static boolean isASetWithOnlyEWASMembers(SimpleInstance physicalEntity) {
        return isAnEntitySet(physicalEntity) && hasOnlyEWASMembers(physicalEntity);
    }

    // Uses the graph model class hierarchy so EntitySet subclasses (DefinedSet, CandidateSet) are also matched.
    private static boolean isAnEntitySet(SimpleInstance physicalEntity) {
        Class<? extends DatabaseObject> modelClass = physicalEntity.getGraphModelClass();
        return modelClass != null && EntitySet.class.isAssignableFrom(modelClass);
    }

    /**
     * Checks that the incoming EntitySet instance only has EWAS members
     * @param entitySetInst -- GKInstance,  ActiveUnit/PhysicalEntity of a catalyst that is an EntitySet
     * @return -- boolean, true if the instance only contains EWAS' in its hasMember attribute, false if not.
     */
    private static boolean hasOnlyEWASMembers(SimpleInstance entitySetInst) {
        Collection<SimpleInstance> memberInstances = (Collection<SimpleInstance>) entitySetInst.getAttribute(
            ReactomeJavaConstants.hasMember
        );
        return memberInstances
            .stream()
            .allMatch(member -> member.getSchemaClassName().equals(ReactomeJavaConstants.EntityWithAccessionedSequence));
    }

    private static boolean proteinHasSpecies(SimpleInstance protein) {
        return getSpecies(protein) != null;
    }

    private static SimpleInstance getSpecies(SimpleInstance instance) {
        return (SimpleInstance) instance.getAttribute(ReactomeJavaConstants.species);
    }

    private static String getReferenceDatabaseNameForReferenceEntity(SimpleInstance protein) {
        SimpleInstance referenceDatabase = getReferenceDatabaseForReferenceEntity(protein);

        return referenceDatabase != null ? referenceDatabase.getDisplayName() : "";
    }

    private static SimpleInstance getReferenceDatabaseForReferenceEntity(SimpleInstance protein) {
        SimpleInstance referenceEntity = getReferenceEntityFromProtein(protein);

        return referenceEntity != null ?
            (SimpleInstance) referenceEntity.getAttribute(ReactomeJavaConstants.referenceDatabase) :
            null;
    }

    private static void throwIfGKInstanceIsNotAnEWAS(SimpleInstance instance) {
        if (!instance.getSchemaClassName().equals(ReactomeJavaConstants.EntityWithAccessionedSequence)) {
            throw new IllegalArgumentException(instance.getDisplayName() + " is not an EWAS");
        }
    }
}
