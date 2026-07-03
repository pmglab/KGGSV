package edu.sysu.pmglab.kgg.setting;

import edu.sysu.pmglab.container.list.DList;

import java.io.IOException;

/**
 * Strategy for resolving GWAS summary field-group names and optionally tracking them across files.
 * <p>
 * kggcore tasks write resolved names to {@code Context["GWASGroupNames"]}; kggsum registers a
 * {@link RegistryGwasGroupNaming} instance so product modules can expose a shared manager.
 */
public interface GwasGroupNaming {

    /**
     * Resolve group names for the active file in {@code setting.tmpActiveInputFile}.
     *
     * @param metaIndex index of the {@code --sum-file} option group
     */
    GwasGroupNamingResult resolve(int metaIndex, GwasSumFileSetting setting) throws IOException;

    /** Snapshot of registered GWAS group names by meta index; may be {@code null} if unsupported. */
    DList<String>[] getRegisteredGroupNames();

    /** Merge names produced by a prior append pass (e.g. from context). */
    default void syncFromContext(DList<String>[] gwasGroupNames) {
    }

    /** Whether {@code name} is already registered by this naming strategy. */
    default boolean isNameRegistered(String name) {
        return false;
    }
}
