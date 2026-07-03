package edu.sysu.pmglab.sdfa.genome;

import edu.sysu.pmglab.container.interval.IntInterval;
import edu.sysu.pmglab.container.list.IntDList;
import edu.sysu.pmglab.ecc.record.IRecord;
import edu.sysu.pmglab.gecc.genome.coordinate.Chromosome;

import java.util.Comparator;

/**
 * @author Wenjie Peng
 * @create 2024-08-25 20:23
 * @description
 */
public class SVCoordinate implements Comparable<SVCoordinate> {
    int pos;
    int end;
    Chromosome chromosome;
    private IntInterval range;
    public static final Comparator<IRecord> encoderSDSVComparator = (o1, o2) -> {
        SVCoordinate var1 = SVCoordinate.decode((IntDList) o1.get(0));
        SVCoordinate var2 = SVCoordinate.decode((IntDList) o2.get(0));
        return var1.compareTo(var2);
    };

    public SVCoordinate(Chromosome chromosome, int pos, int end) {
        this.pos = pos;
        this.end = end;
        this.chromosome = chromosome;
    }


    @Override
    public int compareTo(SVCoordinate o) {
        int status = Integer.compare(chromosome.getIndex(), o.chromosome.getIndex());
        if (status == 0) {
            status = Integer.compare(pos, o.pos);
            return status == 0 ? Integer.compare(end, o.end) : status;
        }
        return status;
    }

    public SVCoordinate setChr(Chromosome chr) {
        this.chromosome = chr;
        return this;
    }

    public SVCoordinate setPos(int pos) {
        this.pos = pos;
        return this;
    }

    public SVCoordinate setEnd(int end) {
        this.end = end;
        return this;
    }

    public String getChromosomeName() {
        return chromosome.getName();
    }

    public int getIndexOfChr() {
        return chromosome.getIndex();
    }

    public int getPos() {
        return pos;
    }

    public IntDList encode() {
        return IntDList.wrap(new int[]{chromosome.getIndex(), pos, end});
    }


    public static SVCoordinate decode(IntDList coordinate) {
        return new SVCoordinate(
                Chromosome.get(coordinate.get(0)), coordinate.get(1), coordinate.get(2)
        );
    }

    public static SVCoordinate decode(int[] coordinate) {
        return new SVCoordinate(Chromosome.get(coordinate[0]), coordinate[1], coordinate[2]);
    }

    public int getEnd() {
        return end;
    }

    public IntInterval getCoordinateInterval() {
        if (range == null) {
            range = new IntInterval(pos, end == -1 ? pos + 1 : end);
        }
        return range;
    }

    @Override
    public String toString() {
        if (end == -1) {
            return chromosome + ":" + pos;
        }
        return chromosome + ":" + pos + "~" + end;
    }

    public Chromosome getChromosome() {
        return chromosome;
    }
}
