package org.biocodecommons.rugatk.boot;

/**
 * Entry point of the native route: {@code java <stock options> @add-opens.args
 * -Drugatk.core=<librugatk_boundary_jni.so> -cp <pinned jar>:<boot jar>
 * org.biocodecommons.rugatk.boot.Boot <tool> <args>}.
 *
 * <p>Loads the core library and makes a single native call on the main thread, which runs
 * the command in Rust (Rust ports GATK's {@code Main} and its exit-status mapping). Boot
 * itself touches no GATK, HTSJDK or log4j class, so JVM-global state is initialised by Rust
 * in stock order. The native call returns what to do:
 * <ul>
 * <li>{@code 0}: return normally from main, as stock does on success (exit status 0);</li>
 * <li>{@code 1..255}: {@code System.exit} with that status (stock's error statuses, and
 *     RuGATK's own: 69 unsupported, 70 internal error);</li>
 * <li>{@code 1L << 32 | handle}: rethrow that throwable from main, as stock lets an
 *     {@code Error} other than {@code OutOfMemoryError} escape (the JVM prints it, exit 1).</li>
 * </ul>
 */
public final class Boot {
    /** Exit status of a RuGATK internal error (a boundary or RuGATK bug, a Rust panic). */
    public static final int INTERNAL_ERROR = 70;

    private Boot() {
    }

    public static void main(final String[] args) throws Throwable {
        final long next;
        try {
            final String core = System.getProperty("rugatk.core");
            if (core == null || core.isEmpty()) {
                System.err.println("RuGATK internal error: the system property rugatk.core (the native library) is not set");
                System.exit(INTERNAL_ERROR);
                return;
            }
            System.load(core);
            Boundary.init(args);
            next = Boundary.run();
        } catch (final Throwable t) {
            System.err.println("RuGATK internal error: the native boundary failed");
            t.printStackTrace();
            System.exit(INTERNAL_ERROR);
            return;
        }
        final int kind = (int) (next >>> 32);
        if (kind == 1) {
            throw (Throwable) Handles.get((int) next);
        }
        final int status = (int) next;
        if (kind != 0 || status < 0 || status > 255) {
            System.err.println("RuGATK internal error: bad native result " + next);
            System.exit(INTERNAL_ERROR);
        }
        if (status != 0) {
            System.exit(status);
        }
    }
}
