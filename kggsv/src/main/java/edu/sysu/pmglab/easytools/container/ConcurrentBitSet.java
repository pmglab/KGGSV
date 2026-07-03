package edu.sysu.pmglab.easytools.container;

import java.util.concurrent.atomic.AtomicLongArray;

public class ConcurrentBitSet {
    private final AtomicLongArray array;

    public ConcurrentBitSet(int size) {
        int arraySize = (size + 63) / 64;  // 向上取整
        this.array = new AtomicLongArray(arraySize);
    }

    public void set(int index) {
        int arrayIndex = index / 64;
        int bitIndex = index % 64;
        long mask = 1L << bitIndex;

        // 先检查是否已经设置
        long oldValue = array.get(arrayIndex);
        if ((oldValue & mask) != 0) {
            return; // 已经是1了，直接返回
        }

        // CAS 无锁操作
        long newValue;
        do {
            newValue = oldValue | mask;
            if (array.compareAndSet(arrayIndex, oldValue, newValue)) {
                return;
            }
            oldValue = array.get(arrayIndex);
            // 再次检查，可能其他线程已经设置了
            if ((oldValue & mask) != 0) {
                return;
            }
        } while (true);
    }

    public boolean get(int index) {
        int arrayIndex = index / 64;
        int bitIndex = index % 64;
        long mask = 1L << bitIndex;

        return (array.get(arrayIndex) & mask) != 0;
    }

    public void clear(int index) {
        int arrayIndex = index / 64;
        int bitIndex = index % 64;
        long mask = ~(1L << bitIndex);

        long oldValue, newValue;
        do {
            oldValue = array.get(arrayIndex);
            newValue = oldValue & mask;
        } while (!array.compareAndSet(arrayIndex, oldValue, newValue));
    }

    public void  clearAll(){
        int length = array.length();
        for (int i = 0; i < length; i++) {
            array.set(i, 0l);
        }
    }
}