package edu.sysu.pmglab.kgg.setting;

import edu.sysu.pmglab.container.indexable.IndexableSet;
import edu.sysu.pmglab.container.indexable.LinkedSet;
import edu.sysu.pmglab.container.list.DList;

import java.io.IOException;

/**
 * GWAS group naming with cross-file registration and duplicate detection (kggsum default).
 */
public class RegistryGwasGroupNaming implements GwasGroupNaming {

    @FunctionalInterface
    public interface ExtraNameRegistry {
        boolean isRegistered(String name);
    }

    private IndexableSet<String>[] sumFileGroupNameList;
    private ExtraNameRegistry extraNameRegistry;

    public void setExtraNameRegistry(ExtraNameRegistry extraNameRegistry) {
        this.extraNameRegistry = extraNameRegistry;
    }

    @Override
    public GwasGroupNamingResult resolve(int metaIndex, GwasSumFileSetting setting) throws IOException {
        DList<String> inferred = GwasGroupNameUtils.inferGroupNames(setting);
        DList<String> resolvedNames = DList.init();
        DList<String> duplicateNames = DList.init();
        for (String name : inferred) {
            resolvedNames.add(name);
            if (isNameRegistered(name)) {
                duplicateNames.add(name);
            } else {
                addToSumFileGroupNameList(metaIndex, name);
            }
        }
        return new GwasGroupNamingResult(resolvedNames, duplicateNames);
    }

    @Override
    public boolean isNameRegistered(String name) {
        if (sumFileGroupNameList != null) {
            for (IndexableSet<String> set : sumFileGroupNameList) {
                if (set != null && set.contains(name)) {
                    return true;
                }
            }
        }
        return extraNameRegistry != null && extraNameRegistry.isRegistered(name);
    }

    @Override
    @SuppressWarnings("unchecked")
    public DList<String>[] getRegisteredGroupNames() {
        if (sumFileGroupNameList == null) {
            return null;
        }
        DList<String>[] all = new DList[sumFileGroupNameList.length];
        for (int i = 0; i < all.length; i++) {
            if (sumFileGroupNameList[i] != null) {
                all[i] = DList.copyOf(sumFileGroupNameList[i]);
            } else {
                all[i] = DList.init();
            }
        }
        return all;
    }

    @Override
    public void syncFromContext(DList<String>[] gwasGroupNames) {
        if (gwasGroupNames == null) {
            return;
        }
        for (int i = 0; i < gwasGroupNames.length; i++) {
            DList<String> names = gwasGroupNames[i];
            if (names == null) {
                continue;
            }
            for (String name : names) {
                if (!isNameRegistered(name)) {
                    addToSumFileGroupNameList(i, name);
                }
            }
        }
    }

    public String getGroupName(int metaIndex, int elementIndex) {
        if (sumFileGroupNameList == null || metaIndex >= sumFileGroupNameList.length
                || sumFileGroupNameList[metaIndex] == null) {
            throw new IllegalStateException("GWAS group name list not initialized for meta index " + metaIndex);
        }
        return sumFileGroupNameList[metaIndex].valueOf(elementIndex);
    }

    /** Legacy {@code String[2][]} shape: {@code [0]} canonical/new name or {@code null} if duplicate; {@code [1]} effective name. */
    public String[][] toLegacyPairArray(int metaIndex, GwasGroupNamingResult result) {
        String[][] groupNameArray = new String[2][];
        groupNameArray[0] = new String[result.resolvedNames.size()];
        groupNameArray[1] = new String[result.resolvedNames.size()];
        int i = -1;
        for (String name : result.resolvedNames) {
            i++;
            if (result.duplicateNames.contains(name)) {
                groupNameArray[0][i] = null;
            } else {
                groupNameArray[0][i] = name;
            }
            groupNameArray[1][i] = name;
        }
        return groupNameArray;
    }

    @SuppressWarnings("unchecked")
    private void addToSumFileGroupNameList(int index, String name) {
        if (sumFileGroupNameList == null || index >= sumFileGroupNameList.length) {
            int newSize = index + 1;
            IndexableSet<String>[] newArr = new IndexableSet[newSize];
            if (sumFileGroupNameList != null) {
                System.arraycopy(sumFileGroupNameList, 0, newArr, 0, sumFileGroupNameList.length);
            }
            sumFileGroupNameList = newArr;
        }
        if (sumFileGroupNameList[index] == null) {
            sumFileGroupNameList[index] = new LinkedSet<>();
        }
        sumFileGroupNameList[index].add(name);
    }
}
