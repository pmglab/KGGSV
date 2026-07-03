package edu.sysu.pmglab.kgg.setting;

import edu.sysu.pmglab.container.list.DList;

import java.io.IOException;

/**
 * File-name based GWAS group naming for modules that do not need cross-file de-duplication (e.g. kggsnv).
 */
public final class DefaultGwasGroupNaming implements GwasGroupNaming {

    public static final DefaultGwasGroupNaming INSTANCE = new DefaultGwasGroupNaming();

    private DefaultGwasGroupNaming() {
    }

    @Override
    public GwasGroupNamingResult resolve(int metaIndex, GwasSumFileSetting setting) throws IOException {
        DList<String> resolvedNames = GwasGroupNameUtils.inferGroupNames(setting);
        return new GwasGroupNamingResult(resolvedNames, DList.init());
    }

    @Override
    public DList<String>[] getRegisteredGroupNames() {
        return null;
    }
}
