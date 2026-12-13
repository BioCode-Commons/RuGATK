package org.biocodecommons.rugatk.bridge;

import java.lang.reflect.InvocationHandler;
import java.lang.reflect.Method;

/** JVM interface dispatch for the Rust indexing codec. */
public final class NativeIndexCodec implements InvocationHandler {
    private final Object delegate;
    public NativeIndexCodec(final Object delegate) {
        this.delegate = delegate;
    }
    @Override public native Object invoke(Object proxy, Method method, Object[] args) throws Throwable;
}
