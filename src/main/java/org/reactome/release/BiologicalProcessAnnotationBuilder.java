package org.reactome.release;

import org.apache.logging.log4j.LogManager;
import org.apache.logging.log4j.Logger;
import org.gk.model.ReactomeJavaConstants;
import org.reactome.curation.model.SimpleInstance;

import java.util.*;

import static org.reactome.release.CatalystProcessor.getCatalystActivities;
import static org.reactome.release.GOAGeneratorConstants.*;

public class BiologicalProcessAnnotationBuilder extends AnnotationBuilder {

    private static final Logger logger = LogManager.getLogger();

    // When attempting to find BiologicalProcess accessions, sometimes referral Event instances need to be checked.
    // We cap this at 2 recursions (the parent and grandparent referrals).
    private static final int MAX_RECURSION_LEVEL = 2;

    private CatalystProcessor catalystProcessor;

    public BiologicalProcessAnnotationBuilder(CuratorToolAPI curatorToolAPI) {
        super(curatorToolAPI);
        this.catalystProcessor = new CatalystProcessor(curatorToolAPI);
    }

    /**
     * Initial Biological Function annotations method that determines how to retrieve proteins for annotation.
     * Protein retrieval methods differ depending on the presence of a catalyst.
     * @param reaction -- SimpleInstance from ReactionlikeEvent class
     * @throws Exception -- MySQLAdaptor exception
     */
    public Set<String> processBiologicalFunctions(SimpleInstance reaction) throws Exception {
        Collection<SimpleInstance> catalystInstances = getCatalystActivities(reaction);
        Set<String> goaLines = new LinkedHashSet<>();
        for (SimpleInstance catalystInst : catalystInstances) {
            catalystInst = getCuratorToolAPI().inflate(catalystInst);

            Set<SimpleInstance> proteinInstances = getGOAnnotatableProteinsFromCatalystActivity(catalystInst);
            goaLines.addAll(processProteins(proteinInstances, reaction));
        }
        return goaLines;
    }

    /**
     * Iterates through all retrieved proteins, filtering out any that are invalid or are from the excluded species.
     * @param proteins -- Set of SimpleInstances, these are all catalyst proteins
     * @param reaction -- SimpleInstance, parent reaction instance.
     * @throws Exception -- MySQLAdaptor exception.
     */
    private List<String> processProteins(Set<SimpleInstance> proteins, SimpleInstance reaction)
        throws Exception {
        List<String> goaLines = new ArrayList<>();
        for (SimpleInstance protein : proteins) {
            protein = getCuratorToolAPI().inflate(protein);

            String issueDisqualifyingProtein = getAnyIssueForAnnotationDisqualification(protein);
            if (issueDisqualifyingProtein.isEmpty()) {
                goaLines.addAll(getGOBiologicalProcessLine(protein, reaction));
            } else {
                logger.warn(issueDisqualifyingProtein);
            }
        }
        return goaLines;
    }

    /**
     * Before creating GOA line for BP annotations, the reaction in question needs to be checked for the existence of
     * a 'goBiologicalProcess' attribute. If there is none than the instance's 'hasEvent' referrals are checked for
     * any.
     * @param protein -- SimpleInstance, Protein instance.
     * @param reaction -- SimpleInstance, parent reaction instance.
     * @return Set of Biological Process annotations
     * @throws Exception -- MySQLAdaptor exception.
     */
    private Set<String> getGOBiologicalProcessLine(SimpleInstance protein, SimpleInstance reaction) throws Exception {
        Set<String> goaLines = new LinkedHashSet<>();
        for (Map<String, String> biologicalProcessAccession : getGOBiologicalProcessAccessions(reaction)) {
            String goaLine = generateGOALine(
                protein,
                BIOLOGICAL_PROCESS_LETTER,
                BIOLOGICAL_PROCESS_QUALIFIER,
                biologicalProcessAccession.get(ACCESSION_STRING),
                biologicalProcessAccession.get(EVENT_STRING),
                TRACEABLE_AUTHOR_STATEMENT_CODE
            );
            assignDateForGOALine(reaction, goaLine);
            goaLines.add(goaLine);
        }
        return goaLines;
    }

    /**
     * This method checks for a populated 'goBiologicalProcess' attribute in the incoming ReactionLikeEvent. If there
     * are none it delegates to #getGOBiologicalProcessAccessions(SimpleInstance, int) to recurse on parent pathway events
     * to the pre-determined maximum depth (see constant at the top of this class).
     *
     * @param reactionLikeEvent -- SimpleInstance, The original ReactionLikeEvent instance
     * @return -- 1 or more Maps containing the GO accession string and event instance it is associated with. These
     * maps contain two fields: {"event":"Reactome:identifier"}, and {"accession":"GO:Accession}"
     * @throws Exception -- MySQLAdaptor exception.
     * @see #getGOBiologicalProcessAccessions(SimpleInstance, int)
     */
    private List<Map<String, String>> getGOBiologicalProcessAccessions(SimpleInstance reactionLikeEvent)
        throws Exception {

        return getGOBiologicalProcessAccessions(reactionLikeEvent, 0);
    }

    /**
     * This method checks for a populated 'goBiologicalProcess' attribute in the incoming instance. If there are none
     * and the max recursion has been reached, its 'hasEvent' referral is checked for it. Once finding it, it returns
     * the 'accession' and 'identifier' for each one, which will be used to generate a GOA line.
     * @param event -- SimpleInstance, Can be the original reaction instance, or, if it had no Biological Process
     * accessions, its Event referrals.
     * @param recursionDepth -- int, Indicates number of times the method has been recursively called.
     * @return -- 1 or more Maps containing the GO accession string and event instance it is associated with. These
     * maps contain two fields: {"event":"Reactome:identifier"}, and {"accession":"GO:Accession}"
     * @throws Exception -- MySQLAdaptor exception.
     */
    private List<Map<String, String>> getGOBiologicalProcessAccessions(SimpleInstance event, int recursionDepth)
        throws Exception {

        List<Map<String, String>> goBiologicalProcessAccessions = new ArrayList<>();
        if (recursionDepth <= MAX_RECURSION_LEVEL) {
            SimpleInstance goBiologicalProcessInstance =
                (SimpleInstance) event.getAttribute(ReactomeJavaConstants.goBiologicalProcess);
            if (goBiologicalProcessInstance != null) {
                goBiologicalProcessInstance = getCuratorToolAPI().inflate(goBiologicalProcessInstance);
                Map<String, String> goBiologicalProcessAccession = new HashMap<>();
                goBiologicalProcessAccession.put(
                    ACCESSION_STRING,
                    getGOAccessionWithPrefix(goBiologicalProcessInstance)
                );
                goBiologicalProcessAccession.put(EVENT_STRING, getReactomeIdentifier(event));
                goBiologicalProcessAccessions.add(goBiologicalProcessAccession);
            } else {
                recursionDepth++;
                Collection<SimpleInstance> hasEventReferralInstances =
                    getCuratorToolAPI().getReferrers(event, ReactomeJavaConstants.hasEvent);
                if (hasEventReferralInstances != null) {
                    for (SimpleInstance hasEventReferralInst : hasEventReferralInstances) {
                        // Referrers arrive as shells, so the parent event must be inflated to read its attributes
                        hasEventReferralInst = getCuratorToolAPI().inflate(hasEventReferralInst);
                        goBiologicalProcessAccessions.addAll(
                            getGOBiologicalProcessAccessions(hasEventReferralInst, recursionDepth)
                        );
                    }
                }
            }
        }
        return goBiologicalProcessAccessions;
    }

    /**
     * Retrieves the accession from a GO Biological Process Instance and prepends the "GO:" prefix
     * @param goBiologicalProcess -- SimpleInstance, a GO Biological Process Instance
     * @return -- The accession of the GO Biological Process Instance with the "GO:" prefix
     */
    private String getGOAccessionWithPrefix(SimpleInstance goBiologicalProcess) {
        return GO_IDENTIFIER_PREFIX +
            goBiologicalProcess.getAttribute(ReactomeJavaConstants.identifier).toString();
    }

    private Set<SimpleInstance> getGOAnnotatableProteinsFromCatalystActivity(SimpleInstance catalystInst) {
        return getCatalystProcessor().getGOAnnotatableProteinsFromCatalystActivity(catalystInst);
    }

    private CatalystProcessor getCatalystProcessor() {
        return this.catalystProcessor;
    }
}
