package org.biocodecommons.rugatk.boot;

import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.util.Arrays;

/**
 * The Java side of the boundary: the single entry point {@link #call} that Rust invokes over
 * direct little-endian buffers wrapping Rust-owned memory, and the native {@link #run}.
 *
 * <p>{@code call} returns {@code status << 48 | length}. Status 0 OK, 1 EXCEPTION (the
 * response is a token table; for an effect replay the tag is the index of the failing
 * effect), 2 TOO_SMALL (the response needs {@code length} bytes: Rust grows its buffer and
 * calls service 0 op 0, RESUME, which returns the kept response without running the op
 * again), 3 PROTOCOL (a boundary bug; the response is a token table).
 */
public final class Boundary {
    public static final int OK = 0;
    public static final int EXCEPTION = 1;
    public static final int TOO_SMALL = 2;
    public static final int PROTOCOL = 3;

    /** Service family N is the class at index N, when the boot jar (or a test jar) has it. */
    public static final String[] SERVICE_CLASSES = {
        "org.biocodecommons.rugatk.boot.svc.Service0Runtime",
        "org.biocodecommons.rugatk.boot.svc.Service1Arguments",
        "org.biocodecommons.rugatk.boot.svc.Service2Reads",
        "org.biocodecommons.rugatk.boot.svc.Service3Features",
        "org.biocodecommons.rugatk.boot.svc.Service4Functions",
        "org.biocodecommons.rugatk.boot.svc.Service5Reference",
        null, null, null, null, null, null, null, null, null,
        "org.biocodecommons.rugatk.boot.svc.Service15Test",
    };

    private static String[] argv = new String[0];
    private static Service[] services = new Service[SERVICE_CLASSES.length];
    private static final Out OUT = new Out();
    private static byte[] pending;
    private static int pendingLength;
    private static int pendingStatus;
    private static long calls;

    private Boundary() {
    }

    /** Runs the native command; returns what Boot does next (see Boot). */
    static native long run();

    /** Keeps the command line and makes the service objects. Touches no GATK class. */
    public static void init(final String[] args) throws ReflectiveOperationException {
        argv = args.clone();
        for (int i = 0; i < SERVICE_CLASSES.length; i++) {
            if (SERVICE_CLASSES[i] == null) {
                continue;
            }
            final Class<?> k;
            try {
                k = Class.forName(SERVICE_CLASSES[i], true, Boundary.class.getClassLoader());
            } catch (final ClassNotFoundException e) {
                continue;
            }
            services[i] = (Service) k.getDeclaredConstructor().newInstance();
        }
    }

    public static String[] argv() {
        return argv.clone();
    }

    public static Service[] services() {
        return services;
    }

    /** Number of calls received, RESUME included. */
    public static long calls() {
        return calls;
    }

    private static long encode(final int status, final int length) {
        return ((long) status << 48) | length;
    }

    /** The single entry point. Never throws. */
    public static long call(final int service, final int op, final long handle, final ByteBuffer req, final ByteBuffer resp) {
        calls++;
        req.order(ByteOrder.LITTLE_ENDIAN);
        resp.order(ByteOrder.LITTLE_ENDIAN);
        if (service == 0 && op == 0) {
            return resume(resp);
        }
        final Out out = OUT;
        out.reset();
        int status;
        try {
            final Msg m = new Msg(req, 0, req.limit());
            final Service s = service >= 0 && service < services.length ? services[service] : null;
            if (s == null) {
                throw new Msg.Malformed("no service family " + service);
            }
            s.call(op, handle, m, out);
            status = OK;
        } catch (final Effects.Failed f) {
            status = exception(out, f.getCause(), f.index);
        } catch (final Msg.Malformed e) {
            exception(out, e, 0);
            status = PROTOCOL;
        } catch (final Throwable t) {
            status = exception(out, t, 0);
        }
        final int len = out.finish();
        if (len > resp.capacity()) {
            pending = Arrays.copyOf(out.array(), len);
            pendingLength = len;
            pendingStatus = status;
            return encode(TOO_SMALL, len);
        }
        resp.put(0, out.array(), 0, len);
        return encode(status, len);
    }

    private static int exception(final Out out, final Throwable t, final int tag) {
        out.reset();
        out.tag(tag);
        final Tokens tokens = new Tokens();
        tokens.add(t);
        tokens.write(out);
        return EXCEPTION;
    }

    private static long resume(final ByteBuffer resp) {
        if (pending == null) {
            final Out out = OUT;
            exception(out, new Msg.Malformed("RESUME without a kept response"), 0);
            final int len = out.finish();
            if (len > resp.capacity()) {
                return encode(TOO_SMALL, len);
            }
            resp.put(0, out.array(), 0, len);
            return encode(PROTOCOL, len);
        }
        if (pendingLength > resp.capacity()) {
            return encode(TOO_SMALL, pendingLength);
        }
        resp.put(0, pending, 0, pendingLength);
        final long r = encode(pendingStatus, pendingLength);
        pending = null;
        return r;
    }
}
