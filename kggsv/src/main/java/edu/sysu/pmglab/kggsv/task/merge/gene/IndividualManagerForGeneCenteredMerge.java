package edu.sysu.pmglab.kggsv.task.merge.gene;

import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.executor.Workflow;
import edu.sysu.pmglab.packer.PackedEntry;
import edu.sysu.pmglab.packer.Packer;

/**
 * @author Wenjie Peng
 * @create 2025-12-24 13:25
 * @description
 */
public class IndividualManagerForGeneCenteredMerge {
    int numOfIndividuals;
    DList<IndividualForGeneCenteredMerge> individualForGeneCenteredMergeList;
    private static final IndividualManagerForGeneCenteredMerge instance = new IndividualManagerForGeneCenteredMerge();

    private IndividualManagerForGeneCenteredMerge() {

    }

    public IndividualForGeneCenteredMerge getByIndex(int index) {
        return individualForGeneCenteredMergeList.get(index);
    }

    public int numOfIndividuals() {
        return numOfIndividuals;
    }

    public void prepareIndividualForGeneCenteredMerge(Workflow workflow, int threads, Packer packedFile) {
        numOfIndividuals = packedFile.size();
        individualForGeneCenteredMergeList = DList.wrap(new IndividualForGeneCenteredMerge[numOfIndividuals]);
        for (int i = 0; i < numOfIndividuals; i++) {
            int finalI = i;
            workflow.addTask(((status, context) -> {
                individualForGeneCenteredMergeList.set(finalI, new IndividualForGeneCenteredMerge(finalI,  packedFile.get(finalI)));
            }));
        }
        workflow.execute();
        workflow.clearTasks();
    }

    public static IndividualManagerForGeneCenteredMerge getInstance() {
        return instance;
    }
}