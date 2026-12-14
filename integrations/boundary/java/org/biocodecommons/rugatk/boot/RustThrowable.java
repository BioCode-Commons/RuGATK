package org.biocodecommons.rugatk.boot;

/**
 * Stands in for an exception thrown by ported Rust code when no object of its real class can
 * be made with the exact message. {@code toString()} returns the text Rust composed, so
 * {@code printStackTrace} prints the same lines (and "Caused by:" lines) as stock.
 */
public final class RustThrowable extends RuntimeException {
    private static final long serialVersionUID = 1L;

    private final String className;
    private final String text;

    public RustThrowable(final String className, final String message, final String text, final Throwable cause) {
        super(message, cause);
        this.className = className;
        this.text = text;
    }

    /** The binary name of the class it stands for. */
    public String className() {
        return className;
    }

    @Override
    public String toString() {
        return text;
    }
}
