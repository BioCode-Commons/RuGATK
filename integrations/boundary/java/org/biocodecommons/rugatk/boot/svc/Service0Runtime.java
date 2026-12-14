package org.biocodecommons.rugatk.boot.svc;

import java.io.InputStream;
import java.io.PrintStream;
import java.net.InetAddress;
import java.net.URL;
import java.nio.file.Files;
import java.nio.file.Paths;
import java.security.MessageDigest;
import java.util.HashMap;
import java.util.Locale;
import java.util.Map;
import java.util.jar.Attributes;
import java.util.jar.Manifest;
import org.apache.logging.log4j.Level;
import org.apache.logging.log4j.LogManager;
import org.apache.logging.log4j.Logger;
import org.apache.logging.log4j.core.LoggerContext;
import org.apache.logging.log4j.core.config.Configuration;
import org.apache.logging.log4j.core.config.LoggerConfig;
import org.biocodecommons.rugatk.boot.Boundary;
import org.biocodecommons.rugatk.boot.Capture;
import org.biocodecommons.rugatk.boot.Effects;
import org.biocodecommons.rugatk.boot.Handles;
import org.biocodecommons.rugatk.boot.Msg;
import org.biocodecommons.rugatk.boot.Out;
import org.biocodecommons.rugatk.boot.Service;
import org.biocodecommons.rugatk.boot.Tokens;
import org.biocodecommons.rugatk.boot.Values;

/**
 * Service family 0, runtime: handshake, queries, reflective calls, effect replay, output
 * capture, echo, and the family-0 effects (prints, logging, exceptions, JVM-global state).
 * Op and effect numbers are listed in rugatk-core's {@code rugatk/spi/runtime.rs}.
 */
public final class Service0Runtime implements Service {
    /** Boundary protocol version, checked at HELLO. */
    public static final int PROTOCOL = 1;

    private final Map<Integer, Logger> loggers = new HashMap<>();

    @Override
    public void call(final int op, final long handle, final Msg req, final Out out) throws Throwable {
        switch (op) {
            case 1:
                hello(out);
                return;
            case 2:
                query(req, out);
                return;
            case 3:
                Effects.replay(req, Boundary.services());
                return;
            case 4:
                invoke(req, out);
                return;
            case 5:
                Capture.begin();
                return;
            case 6:
                Capture.end(out);
                return;
            case 7:
                echo(req, out);
                return;
            case 8: {
                final Effects.Cursor c = new Effects.Cursor(req);
                c.i();
                final Throwable t = Values.chain(c);
                out.handles(new int[] {Handles.put(t)}, 1);
                return;
            }
            default:
                throw new Msg.Malformed("runtime op " + op);
        }
    }

    private static void hello(final Out out) {
        out.tag(PROTOCOL);
        final String[] argv = Boundary.argv();
        out.strs(argv, argv.length);
        final Out.Ints families = new Out.Ints();
        final Service[] services = Boundary.services();
        for (int i = 0; i < services.length; i++) {
            if (services[i] != null) {
                families.add(i);
            }
        }
        out.i32s(families);
    }

    // ---------------------------------------------------------------------------------------
    // Queries
    // ---------------------------------------------------------------------------------------

    private static final int Q_NULL = 0;
    private static final int Q_STR = 1;
    private static final int Q_LONG = 2;
    private static final int Q_BOOL = 3;
    private static final int Q_DOUBLE = 4;
    private static final int Q_LIST = 5;
    private static final int Q_OBJ = 6;
    private static final int Q_THROWN = 7;

    private static void query(final Msg req, final Out out) {
        final int n = req.count(0);
        final Out.Bytes tags = new Out.Bytes();
        final Out.Longs longs = new Out.Longs();
        final Out.Strs strs = new Out.Strs();
        final Out.Ints listOffsets = new Out.Ints();
        final Out.Strs list = new Out.Strs();
        final Out.Ints tokenRows = new Out.Ints();
        final Tokens tokens = new Tokens();
        listOffsets.add(0);
        for (int i = 0; i < n; i++) {
            int tag;
            long payload = 0;
            String s = null;
            int row = -1;
            try {
                final Object v = query(req.i32(0, i), req.str(1, i), req.str(2, i), list);
                if (v == null) {
                    tag = Q_NULL;
                } else if (v instanceof String) {
                    tag = Q_STR;
                    s = (String) v;
                } else if (v instanceof Long || v instanceof Integer) {
                    tag = Q_LONG;
                    payload = ((Number) v).longValue();
                } else if (v instanceof Boolean) {
                    tag = Q_BOOL;
                    payload = (Boolean) v ? 1 : 0;
                } else if (v instanceof Double) {
                    tag = Q_DOUBLE;
                    payload = Double.doubleToRawLongBits((Double) v);
                } else if (v == LIST) {
                    tag = Q_LIST;
                } else {
                    tag = Q_OBJ;
                    payload = Handles.put(v);
                }
            } catch (final Throwable t) {
                list.n = listOffsets.a[listOffsets.n - 1];
                tag = Q_THROWN;
                row = tokens.add(t);
            }
            tags.add(tag);
            longs.add(payload);
            strs.add(s);
            listOffsets.add(list.n);
            tokenRows.add(row);
        }
        out.i8s(tags);
        out.i64s(longs);
        out.strs(strs);
        out.i32s(listOffsets);
        out.strs(list);
        out.i32s(tokenRows);
        out.msg(tokens.nested());
    }

    /** Marker result: the value is the items appended to the list column. */
    private static final Object LIST = new Object();

    private static Object query(final int kind, final String a1, final String a2, final Out.Strs list) throws Throwable {
        switch (kind) {
            case 1:
                return System.getProperty(a1);
            case 2:
                return System.getenv(a1);
            case 3:
                return InetAddress.getLocalHost().getHostName();
            case 4:
                return Values.type(a1).getPackage().getImplementationTitle();
            case 5:
                return Values.type(a1).getPackage().getImplementationVersion();
            case 6:
                return Values.type(a1).getPackage().getName();
            case 7: {
                final URL u = Values.type(a1).getResource(a2);
                return u == null ? null : u.toString();
            }
            case 8: {
                @SuppressWarnings("deprecation")
                final URL u = new URL(a1);
                try (InputStream in = u.openStream()) {
                    final Attributes attributes = new Manifest(in).getMainAttributes();
                    for (final Map.Entry<Object, Object> e : attributes.entrySet()) {
                        list.add(String.valueOf(e.getKey()));
                        list.add(e.getValue() == null ? null : String.valueOf(e.getValue()));
                    }
                }
                return LIST;
            }
            case 9:
                return Values.field(Values.type(a1), a2).get(null);
            case 10:
                for (final Map.Entry<String, Object> e : htsjdk.samtools.Defaults.allDefaults().entrySet()) {
                    list.add(e.getKey());
                    list.add(String.valueOf(e.getValue()));
                }
                return LIST;
            case 11: {
                final Object f = htsjdk.samtools.util.BlockCompressedOutputStream.getDefaultDeflaterFactory();
                return f instanceof com.intel.gkl.compression.IntelDeflaterFactory
                        && ((com.intel.gkl.compression.IntelDeflaterFactory) f).usingIntelDeflater();
            }
            case 12: {
                final Object f = htsjdk.samtools.util.BlockGunzipper.getDefaultInflaterFactory();
                return f instanceof com.intel.gkl.compression.IntelInflaterFactory
                        && ((com.intel.gkl.compression.IntelInflaterFactory) f).usingIntelInflater();
            }
            case 13: {
                final MessageDigest md = MessageDigest.getInstance("SHA-256");
                try (InputStream in = Files.newInputStream(Paths.get(a1))) {
                    final byte[] buf = new byte[1 << 20];
                    int r;
                    while ((r = in.read(buf)) > 0) {
                        md.update(buf, 0, r);
                    }
                }
                final StringBuilder sb = new StringBuilder();
                for (final byte b : md.digest()) {
                    sb.append(Character.forDigit((b >> 4) & 0xf, 16)).append(Character.forDigit(b & 0xf, 16));
                }
                return sb.toString();
            }
            case 14:
                return Runtime.getRuntime().totalMemory();
            case 15:
                return Runtime.getRuntime().maxMemory();
            case 16:
                return (long) Handles.live();
            case 17: {
                final java.security.CodeSource cs = Values.type(a1).getProtectionDomain().getCodeSource();
                return cs == null ? null : Paths.get(cs.getLocation().toURI()).toString();
            }
            case 18:
                return Boundary.calls();
            default:
                throw new Msg.Malformed("query kind " + kind);
        }
    }

    // ---------------------------------------------------------------------------------------
    // Reflective calls
    // ---------------------------------------------------------------------------------------

    private static final int R_NOT_RUN = 98;
    private static final int R_THROWN = 99;

    private static void invoke(final Msg req, final Out out) {
        final Effects.Cursor c = new Effects.Cursor(req);
        if (req.count(0) != 1 || req.i32(0, 0) != 14) {
            throw new Msg.Malformed("INVOKE takes one INVOKE effect");
        }
        final int n = c.i();
        final Object[] results = new Object[n];
        final Values.Results col = new Values.Results();
        final Out.Ints tokenRows = new Out.Ints();
        final Tokens tokens = new Tokens();
        boolean failed = false;
        for (int k = 0; k < n; k++) {
            if (failed) {
                col.raw(R_NOT_RUN, 0, null, null);
                tokenRows.add(-1);
                continue;
            }
            try {
                results[k] = Values.invoke(c, results);
                col.add(results[k]);
                tokenRows.add(-1);
            } catch (final Msg.Malformed e) {
                throw e;
            } catch (final Throwable t) {
                failed = true;
                col.raw(R_THROWN, 0, null, null);
                tokenRows.add(tokens.add(t));
            }
        }
        out.i8s(col.tags);
        out.i64s(col.longs);
        out.strs(col.strs);
        out.strs(col.classes);
        out.i32s(tokenRows);
        out.msg(tokens.nested());
    }

    // ---------------------------------------------------------------------------------------
    // Echo: decode every section and encode it again (round-trip tests)
    // ---------------------------------------------------------------------------------------

    private static void echo(final Msg req, final Out out) {
        out.tag(req.tag());
        for (int s = 0; s < req.sections(); s++) {
            final int n = req.count(s);
            switch (req.kind(s)) {
                case Msg.BOOL: {
                    final boolean[] v = new boolean[n];
                    for (int i = 0; i < n; i++) {
                        v[i] = req.bool(s, i);
                    }
                    out.bools(v, n);
                    break;
                }
                case Msg.I8: {
                    final byte[] v = new byte[n];
                    for (int i = 0; i < n; i++) {
                        v[i] = req.i8(s, i);
                    }
                    out.i8s(v, n);
                    break;
                }
                case Msg.I16: {
                    final short[] v = new short[n];
                    for (int i = 0; i < n; i++) {
                        v[i] = req.i16(s, i);
                    }
                    out.i16s(v, n);
                    break;
                }
                case Msg.CHAR: {
                    final char[] v = new char[n];
                    for (int i = 0; i < n; i++) {
                        v[i] = req.ch(s, i);
                    }
                    out.chars(v, n);
                    break;
                }
                case Msg.I32:
                case Msg.HANDLE:
                case Msg.F32: {
                    final int kind = req.kind(s);
                    final int[] v = new int[n];
                    for (int i = 0; i < n; i++) {
                        v[i] = kind == Msg.I32 ? req.i32(s, i) : kind == Msg.HANDLE ? req.handle(s, i) : req.f32Bits(s, i);
                    }
                    if (kind == Msg.I32) {
                        out.i32s(v, n);
                    } else if (kind == Msg.HANDLE) {
                        out.handles(v, n);
                    } else {
                        out.f32Bits(v, n);
                    }
                    break;
                }
                case Msg.I64:
                case Msg.F64: {
                    final boolean i64 = req.kind(s) == Msg.I64;
                    final long[] v = new long[n];
                    for (int i = 0; i < n; i++) {
                        v[i] = i64 ? req.i64(s, i) : req.f64Bits(s, i);
                    }
                    if (i64) {
                        out.i64s(v, n);
                    } else {
                        out.f64Bits(v, n);
                    }
                    break;
                }
                case Msg.BYTES: {
                    final byte[][] v = new byte[n][];
                    for (int i = 0; i < n; i++) {
                        v[i] = req.bytes(s, i);
                    }
                    out.bytesCol(v, n);
                    break;
                }
                case Msg.STR:
                    out.strs(req.strs(s), n);
                    break;
                case Msg.MSG: {
                    final Out nested = new Out();
                    echo(req.nested(s), nested);
                    out.msg(nested);
                    break;
                }
                default:
                    throw new Msg.Malformed("section kind " + req.kind(s));
            }
        }
    }

    // ---------------------------------------------------------------------------------------
    // Effects
    // ---------------------------------------------------------------------------------------

    @Override
    public void effect(final int code, final Effects.Cursor c) throws Throwable {
        switch (code) {
            case 1: {
                final PrintStream ps = Values.stream(c.i());
                ps.print(Values.text(c));
                return;
            }
            case 2: {
                final PrintStream ps = Values.stream(c.i());
                ps.println(Values.text(c));
                return;
            }
            case 3:
                Values.stream(c.i()).println();
                return;
            case 4: {
                final PrintStream ps = Values.stream(c.i());
                final byte[] b = c.b();
                ps.write(b, 0, b.length);
                return;
            }
            case 5:
                Values.stream(c.i()).flush();
                return;
            case 6:
                log(c);
                return;
            case 7: {
                final int id = c.i();
                loggers.put(id, LogManager.getLogger(c.s()));
                return;
            }
            case 8: {
                final PrintStream ps = Values.stream(c.i());
                Values.chain(c).printStackTrace(ps);
                return;
            }
            case 9: {
                final int n = c.i();
                for (int i = 0; i < n; i++) {
                    Handles.release(c.h());
                }
                return;
            }
            case 10: {
                final String key = c.s();
                final String value = c.s();
                if (value == null) {
                    System.clearProperty(key);
                } else {
                    System.setProperty(key, value);
                }
                return;
            }
            case 11:
                Locale.setDefault(new Locale(c.s(), c.s(), c.s()));
                return;
            case 12:
                Class.forName(c.s(), true, Service0Runtime.class.getClassLoader());
                return;
            case 13:
                setLogLevels(c.s(), c.s(), c.s(), c.s(), c.s());
                return;
            case 14: {
                final int n = c.i();
                final Object[] results = new Object[n];
                for (int k = 0; k < n; k++) {
                    results[k] = Values.invoke(c, results);
                }
                return;
            }
            case 15:
                // What the java launcher does with a main class before calling main: load it
                // (not initialise it) and look up main(String[]), which links it.
                Class.forName(c.s(), false, ClassLoader.getSystemClassLoader()).getMethod("main", String[].class);
                return;
            default:
                throw new Msg.Malformed("runtime effect " + code);
        }
    }

    private static Level level(final int code) {
        switch (code) {
            case 1:
                return Level.FATAL;
            case 2:
                return Level.ERROR;
            case 3:
                return Level.WARN;
            case 4:
                return Level.INFO;
            case 5:
                return Level.DEBUG;
            case 6:
                return Level.TRACE;
            default:
                throw new Msg.Malformed("log level " + code);
        }
    }

    private void log(final Effects.Cursor c) throws ReflectiveOperationException {
        final int id = c.i();
        final Logger logger = loggers.get(id);
        if (logger == null) {
            throw new Msg.Malformed("undefined logger " + id);
        }
        final Level level = level(c.i());
        final int mode = c.i();
        switch (mode) {
            case 0:
                logger.log(level, Values.text(c));
                return;
            case 1: {
                final String text = Values.text(c);
                logger.log(level, text, Values.chain(c));
                return;
            }
            case 2:
                logger.log(level, (Object) Values.chain(c));
                return;
            default:
                throw new Msg.Malformed("log mode " + mode);
        }
    }

    private static void setLogLevels(final String htsjdkLevel, final String log4j, final String jul, final String minlog, final String loggerConfigName) {
        htsjdk.samtools.util.Log.setGlobalLogLevel(htsjdk.samtools.util.Log.LogLevel.valueOf(htsjdkLevel));
        final LoggerContext loggerContext = (LoggerContext) LogManager.getContext(false);
        final Configuration config = loggerContext.getConfiguration();
        final LoggerConfig loggerConfig = config.getLoggerConfig(loggerConfigName);
        loggerConfig.setLevel(Level.valueOf(log4j));
        loggerContext.updateLoggers();
        final java.util.logging.Logger topLogger = java.util.logging.Logger.getLogger("");
        java.util.logging.Handler consoleHandler = null;
        for (final java.util.logging.Handler handler : topLogger.getHandlers()) {
            if (handler instanceof java.util.logging.ConsoleHandler) {
                consoleHandler = handler;
                break;
            }
        }
        if (consoleHandler == null) {
            consoleHandler = new java.util.logging.ConsoleHandler();
            topLogger.addHandler(consoleHandler);
        }
        consoleHandler.setLevel(java.util.logging.Level.parse(jul));
        switch (minlog) {
            case "DEBUG":
                com.esotericsoftware.minlog.Log.DEBUG();
                break;
            case "INFO":
                com.esotericsoftware.minlog.Log.INFO();
                break;
            case "WARN":
                com.esotericsoftware.minlog.Log.WARN();
                break;
            case "ERROR":
                com.esotericsoftware.minlog.Log.ERROR();
                break;
            default:
                throw new Msg.Malformed("minlog level " + minlog);
        }
    }
}
