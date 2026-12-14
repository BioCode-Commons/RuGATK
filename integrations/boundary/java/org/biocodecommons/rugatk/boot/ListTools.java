package org.biocodecommons.rugatk.boot;

import java.util.Map;
import java.util.TreeMap;
import org.broadinstitute.barclay.argparser.ClassFinder;
import org.broadinstitute.barclay.argparser.CommandLineProgramProperties;
import org.broadinstitute.hellbender.cmdline.CommandLineArgumentValidator;
import org.broadinstitute.hellbender.cmdline.PicardCommandLineProgramExecutor;
import org.broadinstitute.hellbender.utils.ClassUtils;

/**
 * Build-time helper (run by build.py, never by the native route): lists the commands of the
 * pinned jar exactly as stock {@code Main.extractCommandLineProgram} finds them, one line per
 * command, {@code gatk|picard <TAB> name <TAB> class}, sorted by name. The launcher reads
 * the list to send GATK commands to the native route and Picard and unknown commands to
 * stock.
 */
public final class ListTools {
    private ListTools() {
    }

    public static void main(final String[] args) {
        final ClassFinder finder = new ClassFinder();
        for (final String pkg : new String[] {"org.broadinstitute.hellbender", "picard"}) {
            finder.find(pkg, picard.cmdline.CommandLineProgram.class);
            finder.find(pkg, org.broadinstitute.hellbender.cmdline.CommandLineProgram.class);
        }
        final Map<String, String> lines = new TreeMap<>();
        for (final Class<?> c : finder.getClasses()) {
            if (c.equals(PicardCommandLineProgramExecutor.class) || c.equals(CommandLineArgumentValidator.class)) {
                continue;
            }
            if (!ClassUtils.canMakeInstances(c) || c.getAnnotation(CommandLineProgramProperties.class) == null) {
                continue;
            }
            final String kind = picard.cmdline.CommandLineProgram.class.isAssignableFrom(c) ? "picard" : "gatk";
            if (lines.put(c.getSimpleName(), kind + "\t" + c.getSimpleName() + "\t" + c.getName()) != null) {
                throw new IllegalStateException("Simple class name collision: " + c.getName());
            }
        }
        final StringBuilder sb = new StringBuilder();
        for (final String line : lines.values()) {
            sb.append(line).append('\n');
        }
        System.out.print(sb);
    }
}
