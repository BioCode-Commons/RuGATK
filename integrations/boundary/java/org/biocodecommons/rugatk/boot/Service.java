package org.biocodecommons.rugatk.boot;

/**
 * One service family. Family N is the class {@code org.biocodecommons.rugatk.boot.svc.Service<N><Name>}
 * listed in {@link Boundary#SERVICE_CLASSES}, made with its public no-argument constructor.
 */
public interface Service {
    /**
     * Runs one op. The response is the sections written to {@code out} (the header is the
     * caller's; the op may set the tag). An exception becomes an EXCEPTION response.
     */
    void call(int op, long handle, Msg req, Out out) throws Throwable;

    /** Applies one effect of this family, reading its operands from the cursor. */
    void effect(int code, Effects.Cursor c) throws Throwable;
}
