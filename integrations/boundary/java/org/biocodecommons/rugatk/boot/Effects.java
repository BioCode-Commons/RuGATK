package org.biocodecommons.rugatk.boot;

/**
 * Replays an effect log. Sections: 0 I32 kinds ({@code family << 16 | code}), then the
 * operand pools 1 I32, 2 I64, 3 F64, 4 STR, 5 HANDLE, 6 BYTES, each read in order.
 * Replay stops at the first effect that throws and reports its index.
 */
public final class Effects {
    private Effects() {
    }

    /** Reads effect operands in order from the pools. */
    public static final class Cursor {
        private final Msg m;
        private int ints;
        private int longs;
        private int doubles;
        private int strs;
        private int handles;
        private int blobs;

        public Cursor(final Msg m) {
            this.m = m;
        }

        public int i() {
            return m.i32(1, ints++);
        }

        public boolean z() {
            return i() != 0;
        }

        public long l() {
            return m.i64(2, longs++);
        }

        public double d() {
            return m.f64(3, doubles++);
        }

        public String s() {
            return m.str(4, strs++);
        }

        public int h() {
            return m.handle(5, handles++);
        }

        public Object obj() {
            return Handles.get(h());
        }

        public byte[] b() {
            return m.bytes(6, blobs++);
        }
    }

    /** An effect threw: its index in the log and the exception. */
    public static final class Failed extends Exception {
        private static final long serialVersionUID = 1L;
        public final int index;

        public Failed(final int index, final Throwable cause) {
            super(cause);
            this.index = index;
        }
    }

    public static void replay(final Msg m, final Service[] services) throws Failed {
        final Cursor c = new Cursor(m);
        final int n = m.count(0);
        for (int i = 0; i < n; i++) {
            final int kind = m.i32(0, i);
            final int family = kind >>> 16;
            final Service s = family < services.length ? services[family] : null;
            if (s == null) {
                throw new Msg.Malformed("effect " + i + " names absent service family " + family);
            }
            try {
                s.effect(kind & 0xffff, c);
            } catch (final Msg.Malformed e) {
                throw e;
            } catch (final Throwable t) {
                throw new Failed(i, t);
            }
        }
    }
}
