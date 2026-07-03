package edu.sysu.pmglab.analysis;

import cern.colt.list.IntArrayList;
import edu.sysu.pmglab.ecc.record.IRecord;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.gecc.genome.Variant;
import edu.sysu.pmglab.gecc.linkagedisequilibrium.GenotypeLD;

import java.io.IOException;
import java.util.HashMap;
import java.util.List;
import java.util.Map;

public enum LDProcessor {
    INSTANCE;

    public IntArrayList generateLDBlockingBoundaries(List<Variant> varList, float tolerableLDR2Cut,
                                                     float tolerableViolatorPercents, int minBlockSize, int maxBlockLength) throws IOException {
        IntArrayList globeLDBBlockEndpoints = new IntArrayList();
        if (varList.size() == 1) {
            globeLDBBlockEndpoints.add(0);
            globeLDBBlockEndpoints.add(1);
            return globeLDBBlockEndpoints;
        }
        Map<String, Float> sparMatrix = new HashMap<>();
        int screeningLength = 100;
        double checkingR2Inc = 0.015;
        float currentLDR2Cut = 0.01f;
        globeLDBBlockEndpoints.add(0);
        adaptiveBlocking(varList, 0, varList.size(), screeningLength, tolerableLDR2Cut,
                currentLDR2Cut, checkingR2Inc, tolerableViolatorPercents, maxBlockLength,
                sparMatrix, globeLDBBlockEndpoints);
        if (minBlockSize > 1) {
            IntArrayList ldBlockEndpointsTmp = new IntArrayList();
            ldBlockEndpointsTmp.add(0);
            int movedIndex = 0;
            for (int i = 1; i < globeLDBBlockEndpoints.size(); ++i) {
                if (globeLDBBlockEndpoints.get(i) - globeLDBBlockEndpoints.get(movedIndex) >= minBlockSize) {
                    ldBlockEndpointsTmp.add(globeLDBBlockEndpoints.get(i));
                    movedIndex = i;
                }
            }
            if (movedIndex < globeLDBBlockEndpoints.size() - 1) {
                ldBlockEndpointsTmp.add(globeLDBBlockEndpoints.get(globeLDBBlockEndpoints.size() - 1));
            }
            globeLDBBlockEndpoints.clear();
            globeLDBBlockEndpoints.addAllOf(ldBlockEndpointsTmp);
        }
        return globeLDBBlockEndpoints;
    }


    private void adaptiveBlocking(List<Variant> varList, int startIndex, int endIndex, int screeningLength, float tolerableLDR2Cut,
                                  float initialLDR2Cut, double checkingR2Inc, float tolerableViolatorPercents, int maxBlockLength,
                                  Map<String, Float> sparMatrix, IntArrayList globeLDBBlockEndpoints) {
        DList<float[]> toBeBlocked = DList.init();
        toBeBlocked.add(new float[]{startIndex, endIndex, initialLDR2Cut});
        DList<float[]> toBeBlockedTmp = DList.init();
        DList<float[]> hasBlocked = DList.init();
        do {
            for (float[] block : toBeBlocked) {
                IntArrayList ldBlockEndpoints = onceBlocking(varList, (int) block[0], (int) block[1], screeningLength,
                        block[2], tolerableViolatorPercents, sparMatrix);
                for (int i = 1; i < ldBlockEndpoints.size(); i++) {
                    //when the region is too long
                    if (ldBlockEndpoints.get(i) - ldBlockEndpoints.get(i - 1) > maxBlockLength) {
                        if (block[2] > tolerableLDR2Cut) {
                            hasBlocked.add(new float[]{ldBlockEndpoints.get(i - 1), ldBlockEndpoints.get(i), block[2]});
                            continue;
                        }
                        if (!hasBlocked.isEmpty()) {
                            //check last block
//sometimes the new block boundary is near to the last boundary which was poorly defined
                            //FIXME
//                            int boundStart = ldBlockEndpoints.get(i - 1) - screeningLength * 2 / 3;
//                            boundStart = (boundStart < 0 ? 0 : boundStart);
//                            int boundEnd = ldBlockEndpoints.get(i) + screeningLength * 2 / 3;
//                            boundEnd = (boundEnd > varList.size() ? varList.size() : boundEnd);
                        }
                        toBeBlockedTmp.add(new float[]{ldBlockEndpoints.get(i - 1), ldBlockEndpoints.get(i), (float) (block[2] + checkingR2Inc)});
                    } else {
                        hasBlocked.add(new float[]{ldBlockEndpoints.get(i - 1), ldBlockEndpoints.get(i), block[2]});
                    }
                }
            }
            toBeBlocked.clear();
            toBeBlocked.addAll(toBeBlockedTmp);
            toBeBlockedTmp.clear();
        } while (!toBeBlocked.isEmpty());
        hasBlocked.sort((o1, o2) -> Float.compare(o1[1], o2[1]));

        for (float[] floats : hasBlocked) {
            globeLDBBlockEndpoints.add((int) floats[1]);
        }

    }


    private IntArrayList onceBlocking(List<Variant> varList, int startIndex, int endIndex, int screeningLength,
                                      float initialLDR2, float tolerableViolatorPercents, Map<String, Float> sparMatrix) {
        IntArrayList ldBlockEndpoints = new IntArrayList();
        ldBlockEndpoints.add(startIndex);

        boolean isViolated = false;
        int currentViolators = 0;
        int currentScreeningLength;
        for (int rowIndex = startIndex; rowIndex < endIndex; rowIndex++) {
            Variant variant0 = varList.get(rowIndex);
            if (variant0.getGenotypes() == null || variant0.getGenotypes().counter().getAN() == 0)
                continue;

            isViolated = false;
            currentViolators = 0;
            currentScreeningLength = Math.min(screeningLength, endIndex - rowIndex - 1);
            if (currentScreeningLength == 0)
                continue;

            int maxViolators = Math.round(tolerableViolatorPercents * currentScreeningLength);

            for (int j = 1; j <= currentScreeningLength; j++) {
                Variant variant1 = varList.get(j + rowIndex);
                if (variant1.getGenotypes() == null || variant1.getGenotypes().counter().getAN() == 0)
                    continue;

                String id = rowIndex + "-" + (j + rowIndex);
                Float r2 = sparMatrix.computeIfAbsent(id, key -> {
                    IRecord record = GenotypeLD.INSTANCE.map(variant0, variant1);
                    return Math.abs((float) record.get("R^2"));
                });

                if (r2 > initialLDR2) {
                    if (++currentViolators > maxViolators) {
                        isViolated = true;
                        break;
                    }
                }
            }

            if (!isViolated) {
                //check back
                int lastBlockBoundary = ldBlockEndpoints.get(ldBlockEndpoints.size() - 1);
                for (int k = rowIndex - 1; k > lastBlockBoundary; k--) {
                    Variant variant = varList.get(k);
                    if (variant.getGenotypes() == null || variant.getGenotypes().counter().getAN() == 0)
                        continue;

                    currentViolators = 0;
                    for (int j = 1; j <= currentScreeningLength; j++) {
                        Variant variant1 = varList.get(j + rowIndex);
                        if (variant1.getGenotypes() == null || variant1.getGenotypes().counter().getAN() == 0)
                            continue;

                        String id = k + "-" + (j + rowIndex);
                        Float r2 = sparMatrix.computeIfAbsent(id, key -> {
                            IRecord record = GenotypeLD.INSTANCE.map(variant, variant1);
                            return Math.abs((float) record.get("R^2"));
                        });

                        if (r2 > initialLDR2) {
                            if (++currentViolators > maxViolators) {
                                isViolated = true;
                                break;
                            }
                        }
                    }
                    if (isViolated)
                        break;
                }
                if (!isViolated)
                    ldBlockEndpoints.add(rowIndex + 1);
            }
        }
        ldBlockEndpoints.add(endIndex);
        return ldBlockEndpoints;
    }

}
