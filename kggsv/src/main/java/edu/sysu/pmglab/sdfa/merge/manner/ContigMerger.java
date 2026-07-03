package edu.sysu.pmglab.sdfa.merge.manner;

import edu.sysu.pmglab.easytools.container.sv.SDFManager;
import edu.sysu.pmglab.easytools.container.sv.SDSVCachedLoserTree;
import edu.sysu.pmglab.easytools.container.sv.SDSVLoserTree;
import edu.sysu.pmglab.easytools.container.sv.SingleSDFManager;
import edu.sysu.pmglab.bytecode.ByteStream;
import edu.sysu.pmglab.container.indexable.LinkedSet;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.sdfa.sdf.reader.SDFReaderMode;
import gnu.trove.map.TIntObjectMap;
import gnu.trove.map.hash.TIntObjectHashMap;
import edu.sysu.pmglab.sdfa.SDFReader;
import edu.sysu.pmglab.sdfa.genome.SVType;
import edu.sysu.pmglab.sdfa.genome.StandardDecompositionSV;
import edu.sysu.pmglab.sdfa.merge.output.GlobalMergeResultWriter;
import edu.sysu.pmglab.sdfa.merge.output.MultiSSVOutputter;

import java.io.IOException;
import java.util.Iterator;

/**
 * @author Wenjie Peng
 * @create 2024-09-10 21:27
 * @description
 */
public class ContigMerger {
    String contigName;
    SDSVLoserTree loserTree;
    ByteStream cache = new ByteStream();
    TIntObjectMap<SSVTypeMerger> typeMapMerger;

    final GlobalMergeResultWriter globalMergeResultWriter;


    public ContigMerger(GlobalMergeResultWriter globalMergeResultWriter) {
        this.typeMapMerger = new TIntObjectHashMap<>();
        this.globalMergeResultWriter = globalMergeResultWriter;
    }

    /**
     * clear existing storage before and initialize current merging contig name
     *
     * @param contigName
     * @param readerMode
     * @return
     * @throws IOException
     */
    public synchronized ContigMerger init(String contigName, SDFReaderMode readerMode) throws IOException {
        this.contigName = contigName;
        SDFManager sdsvManager = SDFManager.getInstance();
        LinkedSet<SingleSDFManager> fileManagers = sdsvManager.getFileManagers();
        typeMapMerger.forEachValue(ssvTypeMerger -> {
            ssvTypeMerger.clear();
            return true;
        });
        loserTree = new SDSVCachedLoserTree(
                DList.wrap(
                        fileManagers.stream()
                                .map(SingleSDFManager::getReader)
                                .toList().toArray(new SDFReader[0])
                ),
                readerMode, contigName
        );
        return this;
    }

    /**
     * merge simple SVs and collect complex SVs
     *
     * @throws IOException
     */
    public void merge() throws IOException {
        while (true) {
            StandardDecompositionSV svWithMinCoordinate = loserTree.getNextMinRecord();
            if (svWithMinCoordinate == null) {
                // no sv can be loaded
                break;
            }
            if (!svWithMinCoordinate.isCSV()) {
                SVType type = svWithMinCoordinate.getType();
                SSVTypeMerger ssvTypeMerger = typeMapMerger.get(type.getIndex());
                if (ssvTypeMerger == null) {
                    ssvTypeMerger = new SSVTypeMerger(type);
                    this.typeMapMerger.put(type.getIndex(), ssvTypeMerger);
                }
                DList<StandardDecompositionSV> mergedSDSV = ssvTypeMerger.merge(svWithMinCoordinate);
                if (mergedSDSV != null && !mergedSDSV.isEmpty()) {
                    MultiSSVOutputter.getByDefault(type.getName()).output(mergedSDSV, cache);
                    globalMergeResultWriter.safeWrite(cache.asBytes(false));
                    cache.clear();
                    mergedSDSV.clear();
                }
            }
        }
        // check remaining ssv
        Iterator<SSVTypeMerger> iterator = typeMapMerger.valueCollection().iterator();
        while (iterator.hasNext()) {
            SSVTypeMerger value = iterator.next();
            DList<StandardDecompositionSV> ssvList = value.getSSVList();
            if (!ssvList.isEmpty()) {
                MultiSSVOutputter.getByDefault(value.nameOfType).output(ssvList, cache);
                globalMergeResultWriter.safeWrite(cache.asBytes(false));
                cache.clear();
                ssvList.clear();
            }
        }
    }
}
