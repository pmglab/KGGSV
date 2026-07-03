package edu.sysu.pmglab.container;

public class Edge {
    String src, dest;
    double weight;

    public Edge(String  src, String dest, double weight) {
        this.src = src;
        this.dest = dest;
        this.weight = weight;
    }

    public Edge(int src, int dest, double weight) {
        this.src =  String.valueOf(src);
        this.dest =String.valueOf(dest);
        this.weight = weight;
    }
}
