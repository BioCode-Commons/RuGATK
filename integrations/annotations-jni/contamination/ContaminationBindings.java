package org.rugatk.bindings;

import htsjdk.samtools.util.Interval;
import htsjdk.samtools.util.Locatable;
import htsjdk.samtools.util.OverlapDetector;
import org.apache.commons.math3.analysis.UnivariateFunction;
import org.apache.commons.math3.distribution.BinomialDistribution;
import org.apache.commons.math3.linear.Array2DRowRealMatrix;
import org.apache.commons.math3.linear.RealMatrix;
import org.apache.commons.math3.linear.SingularValueDecomposition;
import org.apache.commons.math3.util.FastMath;

import java.util.Arrays;
import java.util.List;
import java.util.Map;
import java.util.Random;
import java.util.function.Function;
import java.util.stream.Collectors;

/** Typed calls to the pinned numerical and interval libraries for native Rust code. */
public final class ContaminationBindings {
    private ContaminationBindings() {}
    public static final class Objective implements UnivariateFunction {
        @Override public double value(double x) { return evaluate(x); }
    }
    private static native double evaluate(double x);
    public static double[] binomial(int[] n, int[] k, double[] p) {
        double[] values = new double[p.length];
        for (int i = 0; i < values.length; i++) {
            values[i] = new BinomialDistribution(null, n[i], p[i]).probability(k[i]);
        }
        return values;
    }
    public static double[] logarithms(double[] x) {
        for (int i = 0; i < x.length; i++) x[i] = Math.log(x[i]);
        return x;
    }
    public static double[] exponentials(double[] x) {
        for (int i = 0; i < x.length; i++) x[i] = FastMath.exp(x[i]);
        return x;
    }

    public static final class Position implements Locatable {
        final String contig;
        final int position;
        final int index;
        Position(String contig, int position, int index) {
            this.contig = contig;
            this.position = position;
            this.index = index;
        }
        public String getContig() { return contig; }
        public int getStart() { return position; }
        public int getEnd() { return position; }
    }

    public static OverlapDetector<Position> detector(String[] contigs, int[] positions, int[] indices) {
        Position[] values = new Position[indices.length];
        for (int i = 0; i < indices.length; i++) values[i] = new Position(contigs[i], positions[i], indices[i]);
        return OverlapDetector.create(Arrays.asList(values));
    }

    public static int[] overlaps(OverlapDetector<Position> detector, String contig, int start, int end) {
        return detector.getOverlaps(new Interval(contig, start, end)).stream().mapToInt(p -> p.index).toArray();
    }

    public static boolean[] overlapsAny(OverlapDetector<Position> detector, String[] contigs, int[] positions) {
        boolean[] found = new boolean[positions.length];
        for (int i = 0; i < positions.length; i++) {
            found[i] = detector.overlapsAny(new Interval(contigs[i], positions[i], positions[i]));
        }
        return found;
    }

    /** Preserve the original groupingBy implementation's map enumeration, including hash collisions. */
    public static String[] keyOrder(String[] keys) {
        Map<String,List<String>> groups = Arrays.stream(keys).collect(Collectors.groupingBy(Function.identity()));
        return groups.keySet().toArray(String[]::new);
    }

    /** Materialize the source frames supplied by a Rust error, preserving the JVM caller tail. */
    public static void prependFrames(Throwable thrown, String frames) {
        String[] lines = frames.split("\n\tat ");
        StackTraceElement[] old = thrown.getStackTrace();
        StackTraceElement[] result = new StackTraceElement[lines.length + old.length];
        for (int i = 0; i < lines.length; i++) {
            String line = lines[i];
            int open = line.lastIndexOf('(');
            int methodSep = line.lastIndexOf('.', open);
            int moduleSep = line.lastIndexOf('/', methodSep);
            int numberSep = line.lastIndexOf(':');
            String module = moduleSep < 0 ? null : line.substring(0, moduleSep);
            String owner = line.substring(moduleSep + 1, methodSep);
            String method = line.substring(methodSep + 1, open);
            String location = line.substring(open + 1, line.length() - 1);
            String file = numberSep > open ? line.substring(open + 1, numberSep) : null;
            int number = numberSep > open ? Integer.parseInt(line.substring(numberSep + 1, line.length() - 1))
                                          : location.equals("Native Method") ? -2 : -1;
            result[i] = new StackTraceElement(null, module, null, owner, method, file, number);
        }
        System.arraycopy(old, 0, result, lines.length, old.length);
        thrown.setStackTrace(result);
    }

    public static int[] randomIndices(int bound, int count, long seed) {
        Random random = new Random(seed);
        int[] values = new int[count];
        for (int i = 0; i < count; i++) values[i] = random.nextInt(bound);
        return values;
    }

    private static Array2DRowRealMatrix matrix(double[] flat, int width) {
        double[][] rows = new double[flat.length / width][width];
        for (int i = 0; i < rows.length; i++) System.arraycopy(flat, i * width, rows[i], 0, width);
        return new Array2DRowRealMatrix(rows, false);
    }

    private static double[] flatten(RealMatrix matrix) {
        int height = matrix.getRowDimension(), width = matrix.getColumnDimension();
        double[] output = new double[height * width];
        for (int i = 0; i < height; i++) System.arraycopy(matrix.getRow(i), 0, output, i * width, width);
        return output;
    }

    public static double[][] decompose(double[] flat, int width) {
        SingularValueDecomposition svd = new SingularValueDecomposition(matrix(flat, width));
        return new double[][] {svd.getSingularValues(), flatten(svd.getU())};
    }

    public static double[] multiply(double[] left, double[] right, int width) {
        RealMatrix lhs = matrix(left, width);
        RealMatrix rhs = matrix(right, width);
        return flatten(lhs.multiply(rhs));
    }
}
