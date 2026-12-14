package org.biocodecommons.rugatk.boot;

/**
 * Entry point of a native RuGATK command.
 *
 * <p>The launcher runs {@code java <stock options> <user options> @add-opens.args
 * -Drugatk.core=<library> -cp <pinned jar>:<boot jar> org.biocodecommons.rugatk.boot.Boot
 * <tool> <args>}. The pinned jar is unmodified and first on the class path.
 *
 * <p>S0a implements this class: load the library named by the {@code rugatk.core} system
 * property, call it once on this thread and pass a nonzero result to {@code System.exit}.
 * A Rust panic becomes {@link #INTERNAL_ERROR}. Nothing ever falls back to stock.
 *
 * <p>Placeholder: it runs no command and exits with {@link #INTERNAL_ERROR}.
 */
public final class Boot {
    /** Exit status of an internal RuGATK failure, distinct from GATK's 1, 2, 3 and 137. Provisional. */
    public static final int INTERNAL_ERROR = 70;

    private Boot() {
    }

    /**
     * Runs a native command.
     *
     * @param args the command name followed by its arguments
     */
    public static void main(final String[] args) {
        System.err.println("RuGATK: the native boundary is not implemented yet");
        System.exit(INTERNAL_ERROR);
    }
}
