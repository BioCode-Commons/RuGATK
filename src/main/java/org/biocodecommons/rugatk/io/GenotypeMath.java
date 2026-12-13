package org.biocodecommons.rugatk.io;

import java.io.BufferedReader;
import java.io.BufferedWriter;
import java.io.InputStreamReader;
import java.io.OutputStreamWriter;
import java.nio.charset.StandardCharsets;
import org.apache.commons.math3.util.CombinatoricsUtils;

/** Transitional subprocess transport for original Commons Math and JDK operations. */
public final class GenotypeMath {
    private static String evaluate(String line) {
        String[] fields = line.split(" ");
        int[] args = new int[fields.length - 1];
        for (int i = 0; i < args.length; i++) args[i] = Integer.parseInt(fields[i + 1]);
        return switch (fields[0]) {
            case "binomial" -> Long.toString(CombinatoricsUtils.binomialCoefficient(args[0], args[1]));
            case "approx" -> String.format("%.0f", CombinatoricsUtils.binomialCoefficientDouble(args[0], args[1]));
            case "factorialLog" -> Long.toString(Double.doubleToRawLongBits(CombinatoricsUtils.factorialLog(args[0])));
            case "log10E" -> Long.toString(Double.doubleToRawLongBits(Math.log10(Math.E)));
            default -> throw new IllegalArgumentException("unknown genotype math operation");
        };
    }

    public static void main(String[] args) throws Exception {
        try (BufferedReader in = new BufferedReader(new InputStreamReader(System.in, StandardCharsets.UTF_8));
             BufferedWriter out = new BufferedWriter(new OutputStreamWriter(System.out, StandardCharsets.UTF_8))) {
            String line;
            while ((line = in.readLine()) != null) {
                String response;
                try {
                    response = "OK " + evaluate(line);
                } catch (RuntimeException e) {
                    response = "ERR " + e.toString().replace('\n', ' ').replace('\r', ' ');
                }
                out.write(response);
                out.newLine();
                out.flush();
            }
        }
    }
}
