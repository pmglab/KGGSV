package edu.sysu.pmglab.rcon;

import org.rosuda.REngine.Rserve.RConnection;
import org.rosuda.REngine.Rserve.RserveException;

import java.util.concurrent.LinkedBlockingQueue;

/**
 * @author Wenjie Peng
 * @create 2025-11-17 21:27
 * @description
 */
public class ThresholdTest {
    static LinkedBlockingQueue<RConnection> rConnectionLinkedBlockingQueue = new LinkedBlockingQueue<>();

    public static void main(String[] args) {

    }

    public static void add(String host, int port) {
        try {
            RConnection rConnection = new RConnection(host, port);
            rConnection.eval("library(\"chngpt\")");
            try {
                rConnectionLinkedBlockingQueue.put(rConnection);
            } catch (InterruptedException e) {
                throw new RuntimeException(e);
            }
        } catch (RserveException e) {
            throw new RuntimeException(e);
        }
    }

    public static RConnection offer() {
        return rConnectionLinkedBlockingQueue.poll();
    }

    /**
     * 回收rConnection
     */
    public static void cycle(RConnection connection) throws InterruptedException {
        rConnectionLinkedBlockingQueue.put(connection);
    }

}
