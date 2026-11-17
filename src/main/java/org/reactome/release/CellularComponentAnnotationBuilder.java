package org.reactome.release;

import org.apache.logging.log4j.LogManager;
import org.apache.logging.log4j.Logger;
import org.gk.model.ReactomeJavaConstants;
import org.reactome.curation.model.SimpleInstance;
import org.reactome.server.graph.domain.model.CatalystActivity;
import org.reactome.server.graph.domain.model.Complex;
import org.reactome.server.graph.domain.model.DatabaseObject;
import org.reactome.server.graph.domain.model.EntitySet;
import org.reactome.server.graph.domain.model.EntityWithAccessionedSequence;
import org.reactome.server.graph.domain.model.Pathway;
import org.reactome.server.graph.domain.model.Polymer;
import org.reactome.server.graph.domain.model.ReactionLikeEvent;

import java.util.*;

import static org.reactome.release.GOAGeneratorConstants.*;

public class CellularComponentAnnotationBuilder extends AnnotationBuilder {
    private static final Logger logger = LogManager.getLogger();

    // CrossReference IDs of species containing an alternative GO compartment, which do not receive a GO annotation:
    // HIV 1, unknown, C. botulinum, B. anthracis.
    private static final List<String> speciesWithAlternateGOCompartment = Arrays.asList(
        HIV_1_CROSS_REFERENCE, C_BOTULINUM_CROSS_REFERENCE, B_ANTHRACIS_CROSS_REFERENCE
    );

    // Graph model classes whose attributes are followed to reach the proteins of a ReactionLikeEvent. Matching is
    // done with isAssignableFrom, so subclasses (e.g. Reaction, DefinedSet, CandidateSet) are covered too.
    private final Map<Class<? extends DatabaseObject>, List<String>> classToClassAttributesMapForObtainingProteins;

    public CellularComponentAnnotationBuilder(CuratorToolAPI curatorToolAPI) {
        super(curatorToolAPI);
        this.classToClassAttributesMapForObtainingProteins = getClassToClassAttributesMapForObtainingProteins();
    }

    /**
     * Initial Cellular Compartment annotations method that first retrieves all proteins associated with the
     * ReactionLikeEvent before moving to GO annotation.
     * Then iterates through each retrieved protein, filtering out any that are invalid or are from the excluded
     * species.
     * @param reactionLikeEvent -- SimpleInstance from ReactionLikeEvent class.
     * @return Set of Cellular Component annotations
     */
    public Set<String> processCellularComponents(SimpleInstance reactionLikeEvent) {
        Set<String> goaLines = new LinkedHashSet<>();
        // First retrieve proteins, then build GO annotation
        for (SimpleInstance protein : retrieveProteins(reactionLikeEvent)) {
            protein = getCuratorToolAPI().inflate(protein);

            // Check if the protein has any disqualifying attributes.
            String issueDisqualifyingProtein = getAnyIssueForCellularComponentDisqualification(protein);
            if (issueDisqualifyingProtein.isEmpty()) {
                String goaLine = generateGOCellularCompartmentLine(protein, reactionLikeEvent);
                if (!goaLine.isEmpty()) {
                    goaLines.add(goaLine);
                }
            } else {
                logger.warn(issueDisqualifyingProtein);
            }
        }
        return goaLines;
    }

    private Map<Class<? extends DatabaseObject>, List<String>> getClassToClassAttributesMapForObtainingProteins() {
        Map<Class<? extends DatabaseObject>, List<String>> classToClassAttributesMapForObtainingProteins =
            new LinkedHashMap<>();

        classToClassAttributesMapForObtainingProteins.put(
            Pathway.class,
            List.of(ReactomeJavaConstants.hasEvent)
        );
        classToClassAttributesMapForObtainingProteins.put(
            ReactionLikeEvent.class,
            Arrays.asList(
                ReactomeJavaConstants.input, ReactomeJavaConstants.output, ReactomeJavaConstants.catalystActivity
            )
        );
        classToClassAttributesMapForObtainingProteins.put(
            CatalystActivity.class,
            List.of(ReactomeJavaConstants.physicalEntity)
        );
        classToClassAttributesMapForObtainingProteins.put(
            Complex.class,
            List.of(ReactomeJavaConstants.hasComponent)
        );
        classToClassAttributesMapForObtainingProteins.put(
            EntitySet.class,
            List.of(ReactomeJavaConstants.hasMember)
        );
        classToClassAttributesMapForObtainingProteins.put(
            Polymer.class,
            List.of(ReactomeJavaConstants.repeatedUnit)
        );

        return classToClassAttributesMapForObtainingProteins;
    }

    /**
     * Walks the attributes of the incoming ReactionLikeEvent (input, output, catalystActivity, and recursively
     * Complex/EntitySet/Polymer/CatalystActivity members) and returns every EntityWithAccessionedSequence reached.
     * Referenced instances arrive from curator-tool-ws as shells (dbId, displayName and schemaClassName only), so
     * each one that is followed or returned is inflated through the CuratorToolAPI.
     * @param reactionLikeEvent -- SimpleInstance from ReactionLikeEvent class.
     * @return -- Set of inflated EntityWithAccessionedSequence SimpleInstances, in traversal order.
     */
    private Set<SimpleInstance> retrieveProteins(SimpleInstance reactionLikeEvent) {
        Map<Long, SimpleInstance> proteinsByDbId = new LinkedHashMap<>();
        Set<Long> visitedDbIds = new HashSet<>();
        Deque<SimpleInstance> instancesToProcess = new ArrayDeque<>();

        instancesToProcess.add(reactionLikeEvent);
        visitedDbIds.add(reactionLikeEvent.getDbId());

        while (!instancesToProcess.isEmpty()) {
            SimpleInstance instance = instancesToProcess.poll();
            Class<? extends DatabaseObject> modelClass = instance.getGraphModelClass();
            if (modelClass == null) {
                continue;
            }

            if (EntityWithAccessionedSequence.class.isAssignableFrom(modelClass)) {
                proteinsByDbId.put(instance.getDbId(), inflateIfShell(instance));
                continue;
            }

            List<String> attributesToFollow = getAttributesToFollow(modelClass);
            if (attributesToFollow.isEmpty()) {
                continue;
            }

            SimpleInstance inflatedInstance = inflateIfShell(instance);
            for (String attributeName : attributesToFollow) {
                for (SimpleInstance referencedInstance : getInstanceValues(inflatedInstance, attributeName)) {
                    if (visitedDbIds.add(referencedInstance.getDbId())) {
                        instancesToProcess.add(referencedInstance);
                    }
                }
            }
        }

        return new LinkedHashSet<>(proteinsByDbId.values());
    }

    private List<String> getAttributesToFollow(Class<? extends DatabaseObject> modelClass) {
        List<String> attributesToFollow = new ArrayList<>();
        for (Map.Entry<Class<? extends DatabaseObject>, List<String>> entry :
            classToClassAttributesMapForObtainingProteins.entrySet()) {

            if (entry.getKey().isAssignableFrom(modelClass)) {
                attributesToFollow.addAll(entry.getValue());
            }
        }
        return attributesToFollow;
    }

    private List<SimpleInstance> getInstanceValues(SimpleInstance instance, String attributeName) {
        Object value = instance.getAttribute(attributeName);
        if (value instanceof SimpleInstance) {
            return Collections.singletonList((SimpleInstance) value);
        }

        List<SimpleInstance> instanceValues = new ArrayList<>();
        if (value instanceof Collection) {
            for (Object element : (Collection<?>) value) {
                if (element instanceof SimpleInstance) {
                    instanceValues.add((SimpleInstance) element);
                }
            }
        }
        return instanceValues;
    }

    // Shells returned by the converter carry no attribute map; the top-level ReactionLikeEvent is already inflated.
    private SimpleInstance inflateIfShell(SimpleInstance instance) {
        return instance.getAttributes() == null ? getCuratorToolAPI().inflate(instance) : instance;
    }

    // Possible issues are any generic issues as defined by "getAnyIssueForAnnotationDisqualification" or
    // the protein having a species that has an alternate GO compartment (specific only to Cellular Component
    // annotations and the species list defined above)
    private String getAnyIssueForCellularComponentDisqualification(SimpleInstance protein) {
        String issueDisqualifyingProtein = getAnyIssueForAnnotationDisqualification(protein);
        if (issueDisqualifyingProtein.isEmpty() && hasSpeciesWithAlternativeGOComponent(protein)) {
            issueDisqualifyingProtein = protein.getDisplayName() + " is from a species with an alternative " +
                "GO compartment, skipping GO annotation";
        }
        return issueDisqualifyingProtein;
    }

    private boolean hasSpeciesWithAlternativeGOComponent(SimpleInstance protein) {
        return speciesWithAlternateGOCompartment.contains(getTaxonIdentifier(protein));
    }

    /**
     * Retrieves the Cellular Compartment accession associated with this protein and then calls the GOA line generator.
     * @param protein -- SimpleInstance, Individual protein instance from the retrieved proteins.
     * @param reactionlikeEvent -- SimpleInstance, Parent ReactionlikeEvent with which the protein is associated.
     */
    private String generateGOCellularCompartmentLine(SimpleInstance protein, SimpleInstance reactionlikeEvent) {

        String goCellularCompartmentAccession = getCellularCompartmentGOAccession(protein);
        if (goCellularCompartmentAccession.isEmpty()) {
            logger.info(protein.getDisplayName() + " has no Cellular Compartment accession, " +
                "skipping GO annotation");
            return "";
        }

        String goaLine = generateGOALine(
            protein,
            CELLULAR_COMPONENT_LETTER,
            CELLULAR_COMPONENT_QUALIFIER,
            goCellularCompartmentAccession,
            getReactomeIdentifier(reactionlikeEvent),
            TRACEABLE_AUTHOR_STATEMENT_CODE
        );

        assignDateForGOALine(protein, goaLine);
        return goaLine;
    }

    /**
     * Checks for and returns valid GO accession specific to Cellular Compartments in the protein of interest.
     * @param protein -- SimpleInstance, Individual protein instance from the retrieved proteins.
     * @return -- String, GO Cellular Compartment accession from protein.
     */
    private String getCellularCompartmentGOAccession(SimpleInstance protein) {
        // TODO Ask curators if multiple compartments should return multiple GO accessions or just the first
        // compartment's GO accession
        SimpleInstance compartment = getFirstCompartment(protein);
        if (compartment == null) {
            return "";
        }

        compartment = getCuratorToolAPI().inflate(compartment);
        return GO_IDENTIFIER_PREFIX + compartment.getAttribute(ReactomeJavaConstants.identifier).toString();
    }

    private SimpleInstance getFirstCompartment(SimpleInstance protein) {
        List<SimpleInstance> compartments =
            (List<SimpleInstance>) protein.getAttribute(ReactomeJavaConstants.compartment);
        return compartments != null && !compartments.isEmpty() ?
            compartments.get(0) : null;
    }
}
