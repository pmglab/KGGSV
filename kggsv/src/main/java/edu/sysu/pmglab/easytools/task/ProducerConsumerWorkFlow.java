package edu.sysu.pmglab.easytools.task;

import edu.sysu.pmglab.executor.Workflow;

import java.util.concurrent.atomic.AtomicInteger;
import java.util.function.BiConsumer;

/**
 * @author Wenjie Peng
 * @create 2026-01-04 16:02
 * @description 动态分片任务执行器 (修复线程安全问题版)
 */
public class ProducerConsumerWorkFlow {
    private int threads;
    // 任务计数器
    private final AtomicInteger counter = new AtomicInteger(0);
    private int numOfAllTasks;
    private Workflow workflow;
    // 每次领取的任务数量 (批次大小)
    private int packedNumInOneTasks = 10;
    // 任务工厂，接收 start 和 end 索引
    private BiConsumer<Integer, Integer> taskFactory;

    /**
     * 初始化配置
     */
    public ProducerConsumerWorkFlow init(Workflow workflow, int numOfAllTasks, int threads, BiConsumer<Integer, Integer> taskFactory) {
        // 确保每次 init 重置计数器，方便复用
        this.counter.set(0);
        this.threads = threads;
        this.workflow = workflow;
        this.taskFactory = taskFactory;
        this.numOfAllTasks = numOfAllTasks;
        return this;
    }

    public ProducerConsumerWorkFlow init(Workflow workflow, BiConsumer<Integer, Integer> taskFactory) {
        // 确保每次 init 重置计数器，方便复用
        this.counter.set(0);
        this.workflow = workflow;
        this.taskFactory = taskFactory;
        return this;
    }

    public ProducerConsumerWorkFlow setPackedNumInOneTasks(int packedNumInOneTasks) {
        this.packedNumInOneTasks = packedNumInOneTasks;
        return this;
    }

    public ProducerConsumerWorkFlow setThreads(int threads) {
        this.threads = threads;
        return this;
    }

    /**
     * 执行消费者模式
     */
    public void execute() {
        // 提交 worker 线程
        for (int i = 0; i < threads; i++) {
            workflow.addTask((status, context) -> {
                int start;
                // 利用 getAndAdd 原子性操作, 只有当抢到的 start 小于总任务数时，才进入循环
                while ((start = counter.getAndAdd(packedNumInOneTasks)) < numOfAllTasks) {
                    // 计算结束位置，防止越界
                    int end = Math.min(start + packedNumInOneTasks, numOfAllTasks);
                    taskFactory.accept(start, end);
                }
            });
        }
        // 启动工作流
        workflow.execute();
        // 清理任务队列，防止下次复用时出错
        workflow.clearTasks();
    }

    public ProducerConsumerWorkFlow setNumOfAllTasks(int numOfAllTasks) {
        this.numOfAllTasks = numOfAllTasks;
        return this;
    }
}