package org.biocodecommons.rugatk.boot;

import java.io.OutputStream;
import java.io.PrintStream;
import java.io.Serializable;
import java.nio.charset.Charset;
import java.util.ArrayList;
import java.util.List;
import java.util.Map;
import org.apache.logging.log4j.Level;
import org.apache.logging.log4j.LogManager;
import org.apache.logging.log4j.core.Appender;
import org.apache.logging.log4j.core.Filter;
import org.apache.logging.log4j.core.Layout;
import org.apache.logging.log4j.core.LoggerContext;
import org.apache.logging.log4j.core.appender.ConsoleAppender;
import org.apache.logging.log4j.core.appender.OutputStreamAppender;
import org.apache.logging.log4j.core.config.AppenderRef;
import org.apache.logging.log4j.core.config.Configuration;
import org.apache.logging.log4j.core.config.LoggerConfig;

/**
 * Captures output that third-party code writes while Java reads ahead of Rust: System.out,
 * System.err, the HTSJDK {@code Log} print stream and log4j console appenders. Each chunk
 * keeps the record ordinal that was current when it was written ({@link #mark}), so Rust can
 * replay it (WRITE effects) when it reaches that record, where stock would have printed it.
 */
public final class Capture {
    private static boolean active;
    private static long ordinal = -1;
    private static final Out.Longs ORDINALS = new Out.Longs();
    private static final Out.Ints STREAMS = new Out.Ints();
    private static final Out.Blobs CHUNKS = new Out.Blobs();
    private static PrintStream savedOut;
    private static PrintStream savedErr;
    private static PrintStream savedHtsjdk;
    private static PrintStream captureOut;
    private static PrintStream captureErr;
    private static final List<Runnable> RESTORE = new ArrayList<>();

    private Capture() {
    }

    /** Sets the record ordinal that output written from now on belongs to. */
    public static synchronized void mark(final long o) {
        ordinal = o;
    }

    public static synchronized boolean active() {
        return active;
    }

    static synchronized void write(final int stream, final byte[] b, final int off, final int len) {
        if (len <= 0) {
            return;
        }
        final int last = STREAMS.n - 1;
        if (last >= 0 && STREAMS.a[last] == stream && ORDINALS.a[last] == ordinal) {
            final byte[] old = CHUNKS.a[last];
            final byte[] merged = java.util.Arrays.copyOf(old, old.length + len);
            System.arraycopy(b, off, merged, old.length, len);
            CHUNKS.a[last] = merged;
            return;
        }
        ORDINALS.add(ordinal);
        STREAMS.add(stream);
        CHUNKS.add(java.util.Arrays.copyOfRange(b, off, off + len));
    }

    private static final class Sink extends OutputStream {
        private final int stream;

        Sink(final int stream) {
            this.stream = stream;
        }

        @Override
        public void write(final int b) {
            Capture.write(stream, new byte[] {(byte) b}, 0, 1);
        }

        @Override
        public void write(final byte[] b, final int off, final int len) {
            Capture.write(stream, b, off, len);
        }
    }

    private static Charset charset(final String property) {
        final String enc = System.getProperty(property);
        if (enc != null) {
            try {
                return Charset.forName(enc);
            } catch (final RuntimeException e) {
                // fall through to the default, as the JVM does
            }
        }
        return Charset.defaultCharset();
    }

    public static synchronized void begin() {
        if (active) {
            throw new IllegalStateException("output capture is already active");
        }
        active = true;
        savedOut = System.out;
        savedErr = System.err;
        captureOut = new PrintStream(new Sink(1), true, charset("sun.stdout.encoding"));
        captureErr = new PrintStream(new Sink(2), true, charset("sun.stderr.encoding"));
        // HTSJDK's Log and log4j bind to System.err when they initialise: touch both while the
        // real streams are still installed, so neither keeps a capture stream after end().
        savedHtsjdk = htsjdk.samtools.util.Log.getGlobalPrintStream();
        swapConsoleAppenders();
        htsjdk.samtools.util.Log.setGlobalPrintStream(captureErr);
        System.setOut(captureOut);
        System.setErr(captureErr);
    }

    private static void swapConsoleAppenders() {
        final LoggerContext ctx = (LoggerContext) LogManager.getContext(false);
        final Configuration config = ctx.getConfiguration();
        final List<LoggerConfig> loggerConfigs = new ArrayList<>(config.getLoggers().values());
        if (!loggerConfigs.contains(config.getRootLogger())) {
            loggerConfigs.add(config.getRootLogger());
        }
        for (final Map.Entry<String, Appender> e : config.getAppenders().entrySet()) {
            if (!(e.getValue() instanceof ConsoleAppender)) {
                continue;
            }
            final ConsoleAppender console = (ConsoleAppender) e.getValue();
            final Layout<? extends Serializable> layout = console.getLayout();
            final int stream = console.getTarget() == ConsoleAppender.Target.SYSTEM_OUT ? 1 : 2;
            final Appender capture = OutputStreamAppender.newBuilder()
                    .setName("rugatk-capture-" + e.getKey())
                    .setLayout(layout)
                    .setTarget(new Sink(stream))
                    .build();
            capture.start();
            for (final LoggerConfig lc : loggerConfigs) {
                for (final AppenderRef ref : lc.getAppenderRefs()) {
                    if (!ref.getRef().equals(e.getKey()) || !lc.getAppenders().containsKey(e.getKey())) {
                        continue;
                    }
                    final Level level = ref.getLevel();
                    final Filter filter = ref.getFilter();
                    lc.removeAppender(e.getKey());
                    lc.addAppender(capture, level, filter);
                    RESTORE.add(() -> {
                        lc.removeAppender(capture.getName());
                        lc.addAppender(console, level, filter);
                    });
                }
            }
            RESTORE.add(capture::stop);
        }
        ctx.updateLoggers();
    }

    /** Ends the capture, restores every stream and writes I64 ordinals, I32 streams, BYTES chunks. */
    public static synchronized void end(final Out out) {
        if (!active) {
            throw new IllegalStateException("output capture is not active");
        }
        captureOut.flush();
        captureErr.flush();
        for (final Runnable r : RESTORE) {
            r.run();
        }
        RESTORE.clear();
        ((LoggerContext) LogManager.getContext(false)).updateLoggers();
        htsjdk.samtools.util.Log.setGlobalPrintStream(savedHtsjdk);
        System.setOut(savedOut);
        System.setErr(savedErr);
        active = false;
        out.i64s(ORDINALS);
        out.i32s(STREAMS);
        out.bytesCol(CHUNKS);
        ORDINALS.n = 0;
        STREAMS.n = 0;
        CHUNKS.n = 0;
        ordinal = -1;
    }
}
