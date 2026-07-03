package edu.sysu.pmglab.stat;

import cern.jet.stat.Probability;

public class CochranArmitage {
    int[][] x;
    double[] weights;
    String alternative = "one-sided";
    double z;
    double pval;

    public CochranArmitage(){

    }
    /**
     * constructor for Cochran Armitage Test table
     *
     * @param x a frequency table or a matrix.
     *              | aa | Aa | aa |
     *      control |    |    |    |
     *        case  |    |    |    |
     * @param weights Genotypes were weighted according to the genetic model. For example, aa,Aa,AA correspond to weights 0,1,2.
     * @param alternative a character string specifying the alternative hypothesis, must be one of "two-sided", "one-sided"(default).
     */
    public CochranArmitage(int[][] x, double[] weights, String alternative){
        this.x = x;
        this.weights = weights;
        this.alternative = alternative;
    }

    public void setX(int[][] x) {
        this.x = x;
    }

    public void setWeights(double[] weights) {
        this.weights = weights;
    }

    public void setAlternative(String alternative) {
        this.alternative = alternative;
    }
    public int[][] transpose(int[][] matrix) {
        int rows = matrix.length;
        int cols = matrix[0].length;
        int[][] transposed = new int[cols][rows];
        for (int i = 0; i < rows; i++) {
            for (int j = 0; j < cols; j++) {
                transposed[j][i] = matrix[i][j];
            }
        }
        return transposed;
    }
//     R Code: "library(DescTools)\n" +
//                    "        M <- matrix(c(20, 20, 20, 10, 20, 30), byrow=TRUE, nrow=2,\n" +
//                    "                dimnames=list(\n" +
//                    "                        resp=c(\"Controls\", \"Cases\"),\n" +
//                    "                        dose=c(\"aa\", \"Aa\", \"AA\")\n" +
//                    "                ))\n" +
//                    "        CochranArmitage(M, \"two.sided\")";
    public void calculate(){

        if(weights == null){
            weights = new double[x[0].length];
            for (int i = 0; i < x[0].length; i++) {
                weights[i] = i;
            }
        }

        if(x[0].length != weights.length){
            System.err.println("The number of columns for x and the length of weighs need to be the same");
        }

        if(!(alternative.equals("one-sided") || alternative.equals("two-sided"))){
            System.err.println("alternative must be one of \"two-sided\", \"one-sided\"(default).");;
        }

        x = transpose(x);

        double[] nidot = new double[x.length];
        double n = 0;
        for (int i = 0; i < x.length; i++) {
            nidot[i] = 0;
            for (int j = 0; j < x[i].length; j++) {
                nidot[i] += x[i][j];
            }
            n += nidot[i];
        }

        double Rbar = 0;
        for (int i = 0; i < weights.length; i++) {
            Rbar += nidot[i] * weights[i];
        }
        Rbar /= n;

        double s2 = 0;
        for (int i = 0; i < weights.length; i++) {
            s2 += nidot[i] * Math.pow(weights[i] - Rbar, 2);
        }

        double pdot1 = 0;
        for (int i = 0; i < x.length; i++) {
            pdot1 += x[i][0];
        }
        pdot1 /= n;

        z = 0;
        for (int i = 0; i < x.length; i++) {
            z += x[i][0] * (weights[i] - Rbar);
        }
        z /= Math.sqrt(pdot1 * (1 - pdot1) * s2);

        if (alternative.equals("one-sided")){
            pval = 1 - Probability.normal(Math.abs(z));
        }
        if(alternative.equals("two-sided")){
            pval = 2 * (1 - Probability.normal(Math.abs(z)));
        }

    }

    public double getZ() {
        return z;
    }
    public double getPval(){
        return pval;
    }

    public static void main(String[] args) {
        CochranArmitage test = new CochranArmitage();
        int[][] x = new int[][]{
                {20, 20, 20},
                {10, 20, 30}
        };
        double[] weights = new double[]{0,1,2};
        test.setX(x);
        test.setWeights(weights);
        test.setAlternative("two-sided");
        test.calculate();
        System.out.println(test.getZ());
        System.out.println(test.getPval());
    }
}
