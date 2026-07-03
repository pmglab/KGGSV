package edu.sysu.pmglab.io.genomic;

import edu.sysu.pmglab.commandparser.converter.ArgumentBinding;
import edu.sysu.pmglab.commandparser.converter.IDynamicConverter;
import edu.sysu.pmglab.commandparser.converter.collection.GenomicIntervalTreeConverter;
import edu.sysu.pmglab.commandparser.exception.ParameterException;
import edu.sysu.pmglab.container.intervaltree.inttree.IntIntervalTree;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.gecc.genome.coordinate.Chromosome;
import edu.sysu.pmglab.gecc.genome.coordinate.RefGenomeVersion;
import edu.sysu.pmglab.io.FileUtils;
import edu.sysu.pmglab.io.GenomicFileType;
import edu.sysu.pmglab.io.resource.BuiltInResources;
import edu.sysu.pmglab.kgg.KggAppRuntime;

import java.io.IOException;
import java.nio.file.DirectoryStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.util.Locale;
import java.util.Map;
import java.util.NoSuchElementException;

public enum GenomicInputConverter implements IDynamicConverter<GenomicInput<?>> {
    INSTANCE;

    @Override
    public GenomicInput<?> convert(String name, ArgumentBinding options) {
        // --input file=xxx type=xxx
        final GenomicFileType type;
        final RefGenomeVersion refG;
        String filePathString = options.get("file"); // TODO: if input path is starts with sftp://
        String refGStr = options.get("refG").toLowerCase();
        try {
            BuiltInResources.Resolved resolvedResource = BuiltInResources.resolve(filePathString);
            if (resolvedResource != null) {
                if (!"genotype".equals(resolvedResource.category())) {
                    throw new ParameterException(name,
                            "built-in resource " + resolvedResource.alias()
                                    + " is not a genotype input (category=" + resolvedResource.category() + ")");
                }
                filePathString = resolvedResource.localPath();
                if (!options.passed("refG")) {
                    refGStr = resolvedResource.refGenome().toLowerCase(Locale.ROOT);
                } else if (!refGStr.equals(resolvedResource.refGenome().toLowerCase(Locale.ROOT))) {
                    KggAppRuntime.GlobalLogger.warn(
                            "refG={} from CLI differs from built-in alias {} (refG={}); using alias refG.",
                            refGStr, resolvedResource.alias(), resolvedResource.refGenome());
                    refGStr = resolvedResource.refGenome().toLowerCase(Locale.ROOT);
                }
            }
        } catch (IOException e) {
            throw new ParameterException(name, "failed to resolve built-in resource: " + e.getMessage());
        }
        String inputTypeOption = options.get("type").toUpperCase();
        String excludeOption = options.get("exclude");
        String includeOption = options.get("include");

        if ("AUTO".equals(inputTypeOption)) {
            if (FileUtils.withExtension(filePathString, "vcf", "vcf.gz", "vcf.bgz")) {
                type = GenomicFileType.VCF;
            } else if (FileUtils.withExtension(filePathString, "gecc")) {
                type = GenomicFileType.GECC;
            } else if (FileUtils.withExtension(filePathString, "ecc")) {
                type = GenomicFileType.ECC;
            } else if (FileUtils.withExtension(filePathString, "maf", "maf.gz", "maf.bgz")) {
                type = GenomicFileType.MAF;
            } else if (FileUtils.withExtension(filePathString,  "ecc.pack")) {
                type = GenomicFileType.ECC_PACK;
            } else if (FileUtils.withExtension(filePathString, "gecc.pack")) {
                type = GenomicFileType.GECC_PACK;
            }else {
                throw new ParameterException(name, "cannot get file type from " + inputTypeOption);
            }
        } else {
            try {
                type = GenomicFileType.valueOf(inputTypeOption);
            } catch (NoSuchElementException e) {
                throw new ParameterException(name, "cannot get file type from " + inputTypeOption);
            }
        }

        refG = RefGenomeVersion.valueOf(refGStr);

        Map<Chromosome, IntIntervalTree<?>> excludedRegions = null;
        if (excludeOption != null && !excludeOption.trim().isEmpty()) {
            excludedRegions = GenomicIntervalTreeConverter.INSTANCE.convert(name, excludeOption.split(","));

        }

        Map<Chromosome, IntIntervalTree<?>> includedRegions = null;
        if (includeOption != null && !includeOption.trim().isEmpty()) {
            includedRegions = GenomicIntervalTreeConverter.INSTANCE.convert(name, includeOption.split(","));
        }

        String fileName = FileUtils.getName(filePathString);
        if (filePathString.contains("*")) {
            DList<String> paths = DList.init();

//            for (Chromosome chromosome : Chromosome.values()) {
//                String filePath = filePathString.replace("*", chromosome.getName());
//                if (LiveFile.exists(filePath)) {
//                    paths.add(filePath);
//                }
//            }

            String path = FileUtils.getParent(filePathString);
            Path dir = Paths.get(path);

            // 使用 try-with-resources 确保目录流被正确关闭，防止文件句柄泄露
            // 第二个参数 "*.vcf.gz" 是 glob 表达式，直接过滤需要的文件后缀
            try (DirectoryStream<Path> stream = Files.newDirectoryStream(dir, fileName)) {
                for (Path entry : stream) {
                    // 获得具体文件名 (不包含上级路径)
                    String fileName1 = entry.getFileName().toString();
                    paths.add(path + "/" + fileName1);
                }
            } catch (IOException e) {
                e.printStackTrace();
            }


            if (paths.isEmpty()) {
                throw new ParameterException("Invalid parameter \"" + name + "\": cannot access any file matched '" + filePathString + "'");
            }
            fileName = fileName.replace("*", "ANY");
            if (type == GenomicFileType.VCF) {
                return new VCFInput(paths.asUnmodifiable(), refG, includedRegions, excludedRegions, fileName);
            } else if (type == GenomicFileType.GECC) {
                return new GECCInput(paths.asUnmodifiable(), refG, includedRegions, excludedRegions);
            } else if (type == GenomicFileType.VCF_DOSAGE) {
                return null;
            }

        } else {
            if (type == GenomicFileType.VCF) {
                return new VCFInput(DList.singleton(filePathString), refG, includedRegions, excludedRegions, fileName);
            } else if (type == GenomicFileType.GECC) {
                return new GECCInput(DList.singleton(filePathString), refG, includedRegions, excludedRegions);
            } else if (type == GenomicFileType.ECC) {
                return new ECCInput(DList.singleton(filePathString), refG, includedRegions, excludedRegions);
            } else if (type == GenomicFileType.ECC_PACK) {
                return new ECCPackInput(DList.singleton(filePathString), refG, includedRegions, excludedRegions);
            } else if (type == GenomicFileType.GECC_PACK) {
                return new GECCPackInput(DList.singleton(filePathString), refG, includedRegions, excludedRegions);
            } else if (type == GenomicFileType.VCF_DOSAGE) {
                return null;
            }
        }
        return null;
    }
}
