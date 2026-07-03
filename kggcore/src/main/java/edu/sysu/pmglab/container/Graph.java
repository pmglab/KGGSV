package edu.sysu.pmglab.container;

import edu.sysu.pmglab.bytecode.Bytes;
import edu.sysu.pmglab.container.indexable.IndexableSet;
import edu.sysu.pmglab.container.indexable.LinkedSet;
import edu.sysu.pmglab.container.list.DList;
import gnu.trove.map.hash.THashMap;

import java.util.List;
import java.util.Map;
import java.util.PriorityQueue;

public class Graph {
    //modified from https://www.softwaretestinghelp.com/java-graph-tutorial/
    Bytes graphName;
    double MIN_WEIGHT = 0.01;
    double MIN_PERTURB = 0.01;


    public Graph(Bytes graphName) {
        this.graphName = graphName;
    }

    // node of adjacency list
    static class Node {
        int id;
        double weight;
        double distance;

        Node(int value, double weight) {
            this.id = value;
            this.weight = weight;
        }
    }

    IndexableSet<String> nodeLabels = new LinkedSet<>();


    List<List<Node>> adjList = DList.init();

    public Bytes getGraphName() {
        return graphName;
    }

    public void clearAll() {
        nodeLabels.clear();
        adjList.clear();
    }

    static class Pair implements Comparable<Pair> {
        int vertexID;
        double dsf; //weight so far

        Pair(int vertexID, double dsf) {
            this.vertexID = vertexID;
            this.dsf = dsf;
        }

        // using CompareTo function so that priority queue arranges the element in terms of weight so far
        public int compareTo(Pair o) {
            return Double.compare(this.dsf, o.dsf);
        }
    }

    public IndexableSet<String> getNodeLabels() {
        return nodeLabels;
    }

    //Graph Constructor
    public void addEdges(List<Edge> edges) {
        // adjacency list memory allocation
        int id;
        for (int i = 0; i < edges.size(); i++) {
            nodeLabels.add(edges.get(i).src);
            nodeLabels.add(edges.get(i).dest);
            adjList.add(DList.init());
        }
        // add edges to the graph
        for (Edge e : edges) {
            // allocate new node in adjacency DList from src to dest
            if (Double.isNaN(e.weight) || e.weight < MIN_WEIGHT) {
                e.weight = MIN_WEIGHT;
            }
            adjList.get(nodeLabels.indexOf(e.src)).add(new Node(nodeLabels.indexOf(e.dest), e.weight));
        }
    }

    public void updateDistance(double alpha) {
        // adjacency list memory allocation
        int id, size = adjList.size();
        List<Node> nodes;
        for (int i = 0; i < size; i++) {
            nodes = adjList.get(i);
            for (Node node : nodes) {
                node.distance = 1 / Math.pow(node.weight, alpha);
                //node.distance = Math.pow(-Math.log(node.weight), alpha);
            }
        }
    }

    public void updateDistance(double alpha, Map<Integer, Double> effectScoreMap) {
        // adjacency list memory allocation
        int id, size = adjList.size();
        List<Node> nodes;
        Double perturb1, perturb2;

        for (int i = 0; i < size; i++) {
            nodes = adjList.get(i);
            perturb1 = effectScoreMap.get(i);
            if (perturb1 == null || perturb1.isNaN()) {
                perturb1 = 1d;
            } else {
                perturb1 = 1 - perturb1;
                if (perturb1 == 0) {
                    perturb1 = MIN_PERTURB;
                }
            }

            for (Node node : nodes) {
                perturb2 = effectScoreMap.get(node.id);
                if (perturb2 == null || perturb2.isNaN()) {
                    perturb2 = 1d;
                } else {
                    perturb2 = 1 - perturb2;
                    if (perturb2 == 0) {
                        perturb2 = MIN_PERTURB;
                    }
                }

                node.distance = 1 / Math.pow(node.weight * perturb1 * perturb2, alpha);

                //node.distance = Math.pow(-Math.log(node.weight)  / perturb1 / perturb2, alpha);

            }
        }
    }

    // print adjacency list for the graph
//    public String toString () {
//        int src_vertex = 0;
//        int list_size = adjList.size();
//
//       // System.out.println("The contents of the graph:");
//        StringBuilder sb=new StringBuilder();
//        while (src_vertex < list_size) {
//            //traverse through the adjacency list and print the edges
//            Array<Node> nodes = adjList.get(src_vertex);
//            if (!nodes.isEmpty()) {
//                for (Node edge : nodes) {
//                    sb.append(nodeLabels.getByIndex(src_vertex)).append(" --> ")
//                            .append(nodeLabels.getByIndex(edge.id)).append(" (")
//                            .append(edge.weight).append("),");
//                }
//                //sb.append(';');
//            }
//            src_vertex++;
//        }
//        sb.deleteCharAt(sb.length()-1);
//        return sb.toString();
//    }

//    public String toString() {
//        int src_vertex = 0;
//        int list_size = adjList.size();
//
//        // System.out.println("The contents of the graph:");
//        StringBuilder sb = new StringBuilder();
//        while (src_vertex < list_size) {
//            Array<Node> nodes = adjList.get(src_vertex);
//            //traverse through the adjacency list and print the edges
//            if (!nodes.isEmpty()) {
//                sb.append(nodeLabels.getByIndex(src_vertex));
//                for (Node edge : nodes) {
//                    sb.append(" -")
//                            .append(nodeLabels.getByIndex(edge.id)).append("(")
//                            .append(edge.weight).append("),");
//                }
//                sb.deleteCharAt(sb.length() - 1);
//                sb.append(';');
//            }
//            src_vertex++;
//        }
//        sb.deleteCharAt(sb.length() - 1);
//        return sb.toString();
//    }

    public String toString() {
        StringBuilder sb = new StringBuilder();
        for (String label : nodeLabels) {
            sb.append(label).append(", ");
        }
        return sb.substring(0, sb.length() - 2);
    }

    public Map<Integer, Double> calcDijkstraDist(int src) {
        //taking 0 as source node
        Map<Integer, Double> nodeDistMap = new THashMap<>();
        //creating a visited boolean array
        boolean[] visited = new boolean[adjList.size()];
        if (visited.length == 1) {
            nodeDistMap.put(1, adjList.get(0).get(0).distance);
            return nodeDistMap;
        }
        //Initialising a priority Queue of object Pair
        PriorityQueue<Pair> prioQue = new PriorityQueue<>();
        prioQue.add(new Pair(src, 0));


        // while queue is not empty following the procedure remove,mark,print,add
        while (prioQue.size() > 0) {
            // removing the topmost element and storing it in topEle
            Pair topEle = prioQue.remove();

            //checking if vertex already visited
            if (visited[topEle.vertexID]) {
                continue;
            }
            // marking true if  vertex not visited
            visited[topEle.vertexID] = true;

            //Printing the vertex and weight to reach that vertex
            // System.out.println("Vertex :" + " " + nodeLabels.getByIndex(topEle.vertex) + " & " + "Weight so far :" + " " + topEle.wsf);
            nodeDistMap.put(topEle.vertexID, topEle.dsf);
            //adding all the unvisited neighbor of vertex in queue
            for (Node edge : adjList.get(topEle.vertexID)) {
                if (!visited[edge.id]) {
                    prioQue.add(new Pair(edge.id, topEle.dsf + edge.distance));
                }
            }
        }
        prioQue = null;
        return nodeDistMap;
    }

    public double[][] calcGraphShortDistanceMatrix() {
        int nodeNum = nodeLabels.size();
        double[][] distanceMatrix = new double[nodeNum][nodeNum];
        Map<Integer, Double> nodeDisMap;
        Double dis;
        // System.out.println(Arrays.toString(nodeLabels.stream().toArray()));
        for (int i = 0; i < nodeNum; i++) {
            nodeDisMap = calcDijkstraDist(i);
            for (int j = i + 1; j < nodeNum; j++) {
                dis = nodeDisMap.get(j);
                if (dis == null) {
                    distanceMatrix[i][j] = 1000;
                } else {
                    distanceMatrix[i][j] = dis;
                }
                distanceMatrix[j][i] = distanceMatrix[i][j];
            }
            //  System.out.println(Arrays.toString(distanceMatrix[i]));
        }
        return distanceMatrix;
    }

    public double calcGraphCloseness() {
        //extended from residual closeness centrality
        int nodeNum = nodeLabels.size();
        double[][] distanceMatrix = calcGraphShortDistanceMatrix();
        double closeness = 0;
        for (int i = 0; i < nodeNum; i++) {
            for (int j = i + 1; j < nodeNum; j++) {
                closeness += 1 / Math.pow(2, distanceMatrix[i][j]);
            }
        }

        return closeness;
    }

    public static void main(String[] args) {
        // define edges of the graph
        DList<Edge> edges = DList.wrap(new Edge[]{new Edge(0, 1, 2), new Edge(0, 2, 4),
                new Edge(1, 2, 4), new Edge(2, 0, 5), new Edge(2, 1, 4),
                new Edge(3, 2, 3), new Edge(4, 5, 1), new Edge(5, 4, 3)});

        DList<Edge> edges1 = DList.init();

        edges1.add(new Edge(0, 1, 14));
        edges1.add(new Edge(0, 3, 5));

        edges1.add(new Edge(1, 0, 14));
        edges1.add(new Edge(1, 4, 2));
        edges1.add(new Edge(1, 2, 6));

        edges1.add(new Edge(2, 1, 6));
        edges1.add(new Edge(2, 5, 1));
        edges1.add(new Edge(2, 6, 7));

        edges1.add(new Edge(3, 0, 5));
        edges1.add(new Edge(3, 4, 3));

        edges1.add(new Edge(4, 3, 3));
        edges1.add(new Edge(4, 1, 2));

        edges1.add(new Edge(5, 2, 1));
        edges1.add(new Edge(5, 6, 8));

        edges1.add(new Edge(6, 2, 7));
        edges1.add(new Edge(6, 5, 8));


        for (Edge ed : edges) {
            //  edges1.add(ed);
        }
        // call graph class Constructor to construct a graph
        Graph graph = new Graph(new Bytes("Test"));
        //网络重要节点排序方法综述 https://linyuanlab.com/media/fileStroge/2014ReviewOfRankingNodesInComplexNetworks.pdf
        graph.addEdges(edges1);
        double alpha = 0.5;
        graph.updateDistance(alpha);

        // print the graph as an adjacency list
        //graph.printGraph();
        //graph.calcDijkstraDist(graph.nodeLabels.indexOf(new Bytes("0")));
        //graph.calcGraphShortDistanceMatrix();
        double closeness = graph.calcGraphCloseness();
        System.out.println(closeness);
        System.out.println(graph.toString());
    }


//    //add an edge to the graph
//    void addEdge(int v, int w) {
//        adj_list[v].add(w);  // Add w to v's list.
//    }
//
//    // helper function for DFS technique
//    void DFS_helper(int v,boolean visited[]) {
//        // current node is visited
//        visited[v] = true;
//        System.out.print(v+" ");
//
//        // process all adjacent vertices
//        Iterator<Integer> i = adj_list[v].listIterator();
//        while (i.hasNext())
//        {
//            int n = i.next();
//            if (!visited[n])
//                DFS_helper(n, visited);
//        }
//    }
//
//
//    void DFS(int v) {
//        //initially none of the vertices are visited
//        boolean visited[] = new boolean[Vertices];
//
//        // call recursive DFS_helper function for DFS technique
//        DFS_helper(v, visited);
//    }
//    // BFS traversal from the root_node
//    void BFS(int root_node)   {
//        // initially all vertices are not visited
//        boolean visited[] = new boolean[Vertices];
//
//        // BFS queue
//        LinkedList<Integer> queue = new LinkedList<Integer>();
//
//        // current node = visited, insert into queue
//        visited[root_node]=true;
//        queue.add(root_node);
//
//        while (queue.size() != 0)  {
//            // deque an entry from queue and process it
//            root_node = queue.poll();
//            System.out.print(root_node+" ");
//
//            // get all adjacent nodes of current node and process
//            Iterator<Integer> i = adj_list[root_node].listIterator();
//            while (i.hasNext()){
//                int n = i.next();
//                if (!visited[n]) {
//                    visited[n] = true;
//                    queue.add(n);
//                }
//            }
//        }
//    }
//
}
