package org.reactome.release;

import org.apache.logging.log4j.LogManager;
import org.apache.logging.log4j.Logger;
import org.gk.model.ReactomeJavaConstants;
import org.reactome.curation.model.SimpleInstance;
import org.reactome.server.graph.domain.model.DatabaseObject;
import org.reactome.server.graph.domain.model.EntitySet;

import java.util.*;

public class CatalystProcessor {
    private static final Logger logger = LogManager.getLogger();

    private CuratorToolAPI curatorToolAPI;

    public static List<SimpleInstance> getCatalystActivities(SimpleInstance reactionLikeEvent) {
        List<SimpleInstance> catalystActivities = (List<SimpleInstance>) reactionLikeEvent.getAttribute(
            ReactomeJavaConstants.catalystActivity
        );
        return catalystActivities != null ? catalystActivities : new ArrayList<>();
    }

    public CatalystProcessor(CuratorToolAPI curatorToolAPI) {
        this.curatorToolAPI = curatorToolAPI;
    }

    /**
     * Retrieves protein instances from a CatalystActivity instance's "activeUnit" attribute (or "physicalEntity"
     * attribute when the "activeUnit" is empty) when the attribute value is either:
     * 1) An EWAS
     * 2) An EntitySet whose members are exclusively EWASs
     * @param catalystActivity -- SimpleInstance, CatalystActivity instance from a ReactionlikeEvent
     * @return Set of SimpleInstances, retrieved protein instances from either ActiveUnit or PhysicalEntity.
     * NOTE: Returns an empty set if the CatalystActivity's ActiveUnit (or PhysicalEntity if ActiveUnit is empty) is
     * not an EWAS or EntitySet with only member EWASs.
     */
    public Set<SimpleInstance> getGOAnnotatableProteinsFromCatalystActivity(SimpleInstance catalystActivity) {

        String warningMessage = validateCatalystActivity(catalystActivity);
        if (!warningMessage.isEmpty()) {
            logger.warn(warningMessage);
            return new HashSet<>();
        }

        Set<SimpleInstance> proteinInstances = new HashSet<>();

        SimpleInstance activeUnitOrPhysicalEntity = getActiveUnitIfFilledOrElsePhysicalEntity(catalystActivity);
        if (isAnEWAS(activeUnitOrPhysicalEntity)) {
            proteinInstances.add(activeUnitOrPhysicalEntity);
        } else if (isAnEntitySet(activeUnitOrPhysicalEntity)) {
            List<SimpleInstance> setMembers = getSetMembers(activeUnitOrPhysicalEntity);

            if (hasOnlyEWASs(setMembers)) {
                proteinInstances.addAll(setMembers);
            }
        }

        return proteinInstances;
    }

    private SimpleInstance getActiveUnitIfFilledOrElsePhysicalEntity(SimpleInstance catalystActivity) {
        // TODO Ask curators if multiple active units should be returned
        SimpleInstance activeUnitInst = getFirstActiveUnit(catalystActivity);

        // Referenced instances arrive as shells, so the entity must be inflated to read attributes such as an
        // EntitySet's hasMember (otherwise the set appears empty and yields no proteins)
        if (activeUnitInst != null) {
            return getCuratorToolAPI().inflate(activeUnitInst);
        } else {
            return getCuratorToolAPI().inflate(
                (SimpleInstance) catalystActivity.getAttribute(ReactomeJavaConstants.physicalEntity)
            );
        }
    }

    private String validateCatalystActivity(SimpleInstance catalystActivity) {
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

    private SimpleInstance getFirstActiveUnit(SimpleInstance catalystActivity) {
        List<SimpleInstance> activeUnits =
            (List<SimpleInstance>) catalystActivity.getAttribute(ReactomeJavaConstants.activeUnit);
        return activeUnits != null && !activeUnits.isEmpty() ? activeUnits.get(0) : null;
    }

    /**
     * Shared catalyst validation method between MolecularFunction and BiologicalProcess classes that checks for
     * existence of compartment attribute.
     * @param catalystPEInst -- PhysicalEntity attribute from a Catalyst instance
     * @return -- true/false indicating PhysicalEntity validity.
     */
    private boolean hasCompartment(SimpleInstance catalystPEInst) {
        SimpleInstance inflatedCatalystPEInst = getCuratorToolAPI().inflate(catalystPEInst);
        if (inflatedCatalystPEInst == null) {
            return false;
        }

        return inflatedCatalystPEInst.getAttribute(ReactomeJavaConstants.compartment) != null;
    }

    private boolean isAnEWAS(SimpleInstance physicalEntity) {
        return physicalEntity.getSchemaClassName().equals(ReactomeJavaConstants.EntityWithAccessionedSequence);
    }

    private boolean isASetWithOnlyEWASMembers(SimpleInstance physicalEntity) {
        return isAnEntitySet(physicalEntity) && hasOnlyEWASs(getSetMembers(physicalEntity));
    }

    // Uses the graph model class hierarchy so EntitySet subclasses (DefinedSet, CandidateSet) are also matched.
    private boolean isAnEntitySet(SimpleInstance physicalEntity) {
        Class<? extends DatabaseObject> modelClass = physicalEntity.getGraphModelClass();
        return modelClass != null && EntitySet.class.isAssignableFrom(modelClass);
    }

    /**
     * Checks that the incoming EntitySet instance only has EWAS members
     * @param physicalEntityInstances -- List<SimpleInstance>,  PhysicalEntity instances of an EntitySet
     * @return -- boolean, true if the instance only contains EWAS' in its hasMember attribute, false if not.
     */
    private boolean hasOnlyEWASs(List<SimpleInstance> physicalEntityInstances) {
        return physicalEntityInstances
            .stream()
            .allMatch(
                member -> member.getSchemaClassName().equals(ReactomeJavaConstants.EntityWithAccessionedSequence)
            );
    }

    private List<SimpleInstance> getSetMembers(SimpleInstance entitySet) {
        List<SimpleInstance> setMembers =
            (List<SimpleInstance>) entitySet.getAttribute(ReactomeJavaConstants.hasMember);
        return setMembers != null && !setMembers.isEmpty() ? setMembers : new ArrayList<>();
    }

    private CuratorToolAPI getCuratorToolAPI() {
        return this.curatorToolAPI;
    }
}
