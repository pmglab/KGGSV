package edu.sysu.pmglab.container;

import gnu.trove.set.TIntSet;

public class LDPairs {
    int initIndex;
    public TIntSet indices;
    int sizeScoreIndex;
    public double[] scores;

    public LDPairs(int initIndex, TIntSet indices, double[] scores, int sizeScoreIndex) {
        this.initIndex = initIndex;
        this.indices = indices;
        this.scores = scores;
        this.sizeScoreIndex = sizeScoreIndex;
        //the variants in LD  with more other variants will be removed with priority after sorting
        this.scores[sizeScoreIndex] = -indices.size();
    }

    public void updateSizeScore() {
        scores[sizeScoreIndex] = -indices.size();
    }
}
