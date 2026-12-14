import java.util.ArrayList;
import java.util.Collections;
import java.util.List;
import org.apache.commons.lang3.mutable.MutableDouble;

/** Transport sorted posteriors and operate on the release's boxed numerical counters. */
public final class ThresholdBindings {
    private ThresholdBindings() {}

    public static double[] rugatkPosteriorValues(List<?> values, int size) {
        if (values.getClass() != ArrayList.class) return null;
        double[] raw = new double[size];
        for (int i = 0; i < size; i++) {
            Object value = values.get(i);
            if (!(value instanceof Double d)) return null;
            raw[i] = d;
        }
        return raw;
    }

    public static double rugatkGetPosterior(List<Double> values, int i) {
        Object value = values.get(i);
        return value instanceof Double d ? d : rugatkUnboxInvalid(value);
    }

    @SuppressWarnings("unchecked")
    private static double rugatkUnboxInvalid(Object value) {
        // Isolate the release's checkcast and unboxing instructions from the
        // frequently compiled valid getter. Preserve its List.get NPE detail.
        List<Double> boxed = (List<Double>) (List<?>) Collections.singletonList(value);
        return boxed.get(0);
    }

    public static double rugatkAdd(MutableDouble counter, double value) {
        counter.add(value);
        return counter.getValue();
    }

    public static double rugatkSubtract(MutableDouble counter, double value) {
        counter.subtract(value);
        return counter.getValue();
    }

    public static double[] rugatkCumulative(MutableDouble counter, double[] values, boolean subtract) {
        for (int i = 0; i < values.length; i++) {
            values[i] = subtract ? rugatkSubtract(counter, values[i]) : rugatkAdd(counter, values[i]);
        }
        return values;
    }
}
