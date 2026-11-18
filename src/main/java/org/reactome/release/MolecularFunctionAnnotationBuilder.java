package org.reactome.release;

import org.apache.logging.log4j.LogManager;
import org.apache.logging.log4j.Logger;
import org.gk.model.ReactomeJavaConstants;
import org.reactome.curation.model.SimpleInstance;

import java.util.*;

import static org.reactome.release.CatalystProcessor.getCatalystActivities;
import static org.reactome.release.GOAGeneratorConstants.*;

public class MolecularFunctionAnnotationBuilder extends AnnotationBuilder{

    private static final Logger logger = LogManager.getLogger();

    private CatalystProcessor catalystProcessor;

    public MolecularFunctionAnnotationBuilder(CuratorToolAPI curatorToolAPI) {
        super(curatorToolAPI);
        this.catalystProcessor = new CatalystProcessor(curatorToolAPI);
    }

    /**
     * Initial Molecular Function annotations method that iterates through and validates the reaction's catalyst
     * instances, if any exist.
     * @param reactionLikeEvent -- SimpleInstance from ReactionlikeEvent class.
     * @return Set of Molecular Function annotations
     * @throws Exception -- MySQLAdaptor exception.
     */
    public Set<String> processMolecularFunctions(SimpleInstance reactionLikeEvent) throws Exception {
        Set<String> goaLines = new LinkedHashSet<>();

        for (SimpleInstance catalystActivity : getCatalystActivitiesWithAnActivityValue(reactionLikeEvent)) {
            for (SimpleInstance protein : getGOAnnotatableProteinsFromCatalystActivity(catalystActivity)) {
                protein = getCuratorToolAPI().inflate(protein);

                String proteinDisqualificationMessage = getAnyIssueForAnnotationDisqualification(protein);
                if (proteinDisqualificationMessage.isEmpty()) {
                    goaLines.addAll(generateGOMolecularFunctionLines(catalystActivity, protein, reactionLikeEvent));
                } else {
                    logger.warn(proteinDisqualificationMessage);
                }
            }
        }
        return goaLines;
    }

    /**
     * Generating GOA lines for MF annotations depends on if the catalyst has any literatureReferences (meaning it has
     * a PubMed annotation). If it does, multiple GOA lines that are specific to each PubMed annotation will be output,
     * or, if there are no literatureReferences just a single line with a Reactome identifier will be output.
     * The GOA line generation will be called differently depending on this.
     * @param catalystInst -- SimpleInstance, catalyst instance from reaction.
     * @param protein -- SimpleInstance, protein for which to generate a annotation line
     * @param reactionInst -- SimpleInstance, parent reaction instance that protein/catalyst comes from.
     * @throws Exception -- MySQLAdaptor exception.
     */
    private List<String> generateGOMolecularFunctionLines(SimpleInstance catalystInst, SimpleInstance protein,
                                                                SimpleInstance reactionInst) throws Exception {
        List<String> goaLines = new ArrayList<>();

        if (isProteinBindingAnnotation(catalystInst)) {
            logger.info("Accession is for protein binding, skipping GO annotation");
            return goaLines;
        }

        List<String> pubMedIdentifiers = getPubMedIdentifiers(catalystInst, reactionInst);
        if (!pubMedIdentifiers.isEmpty()) {
            return generateGOMolecularFunctionLinesForLiteratureReferences(protein, catalystInst, pubMedIdentifiers);
        } else {
            return generateGOMolecularFunctionLinesForReactomeReferences(
                protein, catalystInst, getReactomeIdentifier(reactionInst)
            );
        }
    }

    private List<String> generateGOMolecularFunctionLinesForLiteratureReferences(
        SimpleInstance protein, SimpleInstance catalystActivity, List<String> pubMedIdentifiers
    ) {
        List<String> goMFLinesForLiteratureReferences = new ArrayList<>();
        for (String pubmedIdentifier : pubMedIdentifiers) {
            goMFLinesForLiteratureReferences.add(
                generateGOMolecularFunctionLineForAnnotationWithLiteratureReference(
                    protein, catalystActivity, pubmedIdentifier
                )
            );
        }
        return goMFLinesForLiteratureReferences;
    }

    private List<String> generateGOMolecularFunctionLinesForReactomeReferences(
        SimpleInstance protein, SimpleInstance catalystActivity, String reactomeIdentifier
    ) {
        List<String> goMFLinesForReactomeReference = new ArrayList<>();
        goMFLinesForReactomeReference.add(
            generateGOMolecularFunctionLine(
                protein, catalystActivity, reactomeIdentifier, TRACEABLE_AUTHOR_STATEMENT_CODE
            )
        );
        return goMFLinesForReactomeReference;
    }

    private String generateGOMolecularFunctionLineForAnnotationWithLiteratureReference(
        SimpleInstance protein, SimpleInstance catalystActivity, String identifier
    ) {
        return generateGOMolecularFunctionLine(protein, catalystActivity, identifier, INFERRED_FROM_EXPERIMENT_CODE);
    }

    private String generateGOMolecularFunctionLine(
        SimpleInstance protein, SimpleInstance catalystActivity, String identifier, String evidenceCode
    ) {
        String goaLine = generateGOALine(
            protein,
            MOLECULAR_FUNCTION_LETTER,
            MOLECULAR_FUNCTION_QUALIFIER,
            getGOAccession(catalystActivity),
            identifier,
            evidenceCode
        );

        assignDateForGOALine(catalystActivity, goaLine);
        return goaLine;
    }

    @SuppressWarnings("unchecked")
    private List<SimpleInstance> getCatalystActivitiesWithAnActivityValue(SimpleInstance reactionLikeEvent) {

        List<SimpleInstance> allCatalystActivities = getCatalystActivities(reactionLikeEvent);

        List<SimpleInstance> validCatalystActivities = new ArrayList<>();
        for (SimpleInstance catalystActivity : allCatalystActivities) {
            catalystActivity = getCuratorToolAPI().inflate(catalystActivity);
            if (catalystActivity.getAttribute(ReactomeJavaConstants.activity) != null) {
                validCatalystActivities.add(catalystActivity);
            } else {
                logger.warn("Catalyst has no GO_MolecularFunction attribute, skipping GO annotation");
            }
        }
        return validCatalystActivities;
    }

    private String getGOAccession(SimpleInstance catalystActivity) {
        SimpleInstance activityInst = (SimpleInstance) catalystActivity.getAttribute(ReactomeJavaConstants.activity);
        activityInst = getCuratorToolAPI().inflate(activityInst);
        return GO_IDENTIFIER_PREFIX + activityInst.getAttribute(ReactomeJavaConstants.identifier).toString();
    }

    /**
     * Checks that the GO accession is not for Protein Binding (Molecular Function - GO:0005515).
     * These don't receive a GO annotation since they require an "IPI" evidence code.
     * @param catalystActivity -- SimpleInstance, CatalystActivity instance for which to check the activity to see if it is
     * the protein binding GO term
     * @return -- true if goAccession matches the protein binding annotation value, false if not.
     */
    boolean isProteinBindingAnnotation(SimpleInstance catalystActivity) {
        return getGOAccession(catalystActivity).equals(PROTEIN_BINDING_ANNOTATION);
    }

    private List<String> getPubMedIdentifiers(SimpleInstance catalystInst, SimpleInstance reactionInst) {

        List<String> pubMedIdentifiers = new ArrayList<>();
        // Literature references are drawn from a CatalystActivityReference instance associated with the incoming
        // reactionInst
        for (SimpleInstance literatureReference : getLiteratureReferences(catalystInst, reactionInst)) {
            literatureReference = getCuratorToolAPI().inflate(literatureReference);
            pubMedIdentifiers.add(
                PUBMED_IDENTIFIER_PREFIX +
                    literatureReference.getAttribute(ReactomeJavaConstants.pubMedIdentifier).toString()
            );
        }

        return pubMedIdentifiers;
    }

    @SuppressWarnings("unchecked")
    // As of v74 (September 2020), CatalystActivity literatureReferences are found in a ReactionlikeEvent's
    // 'catalystActivityReference' attribute, not on the CA instance.
    private List<SimpleInstance> getLiteratureReferences(SimpleInstance catalystActivity, SimpleInstance reaction) {
        List<SimpleInstance> literatureReferences = new ArrayList<>();

        SimpleInstance catalystActivityReference = getCatalystActivityReference(reaction);
        if (catalystActivityReference != null &&
                catalystActivityIsInCatalystActivityReference(catalystActivity, catalystActivityReference)) {
            literatureReferences.addAll(
                (Collection<? extends SimpleInstance>) catalystActivityReference.getAttribute(ReactomeJavaConstants.literatureReference)
            );
        }

        return literatureReferences;
    }

    private SimpleInstance getCatalystActivityReference(SimpleInstance reaction) {
        SimpleInstance catalystActivityReference =
            (SimpleInstance) reaction.getAttribute(ReactomeJavaConstants.catalystActivityReference);
        return catalystActivityReference != null ? getCuratorToolAPI().inflate(catalystActivityReference) : null;
    }

    private boolean catalystActivityIsInCatalystActivityReference(
        SimpleInstance catalystActivity, SimpleInstance catalystActivityReference
    ) {
        SimpleInstance catalystActivityFromCatalystActivityReference =
            (SimpleInstance) catalystActivityReference.getAttribute(ReactomeJavaConstants.catalystActivity);

        return catalystActivityFromCatalystActivityReference.getDbId()
                .equals(catalystActivity.getDbId());
    }

    private Set<SimpleInstance> getGOAnnotatableProteinsFromCatalystActivity(SimpleInstance catalystActivity) {
        return getCatalystProcessor().getGOAnnotatableProteinsFromCatalystActivity(catalystActivity);
    }

    private CatalystProcessor getCatalystProcessor() {
        return this.catalystProcessor;
    }
}
