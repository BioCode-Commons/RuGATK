package org.biocodecommons.rugatk.boot;

import java.nio.ByteBuffer;
import java.nio.charset.StandardCharsets;

/**
 * A received boundary message: a header and sections (columns). The format is described in
 * docs/BOUNDARY.md and in rugatk-core's {@code rugatk/boundary/wire.rs}. The framing is
 * validated on construction; every accessor checks the section kind and the row.
 *
 * <p>The buffer must be in little-endian order; all reads are absolute.
 */
public final class Msg {
    /** {@code "RGK1"} as a little-endian int. */
    public static final int MAGIC = 0x314B4752;

    public static final int BOOL = 1;
    public static final int I8 = 2;
    public static final int I16 = 3;
    public static final int I32 = 4;
    public static final int I64 = 5;
    public static final int F32 = 6;
    public static final int F64 = 7;
    public static final int CHAR = 8;
    public static final int HANDLE = 9;
    public static final int BYTES = 16;
    public static final int STR = 17;
    public static final int MSG = 18;

    public static final int LATIN1 = 0;
    public static final int UTF16 = 1;
    public static final int NULL = 2;

    /** A malformed message or an unknown service, op or effect: a boundary bug. */
    public static final class Malformed extends RuntimeException {
        private static final long serialVersionUID = 1L;

        public Malformed(final String message) {
            super(message);
        }
    }

    private final ByteBuffer b;
    private final int tag;
    private final int[] kinds;
    private final int[] counts;
    private final int[] starts;
    private final int[] lens;

    /** Parses the message at {@code base}, of which at most {@code avail} bytes are available. */
    public Msg(final ByteBuffer buf, final int base, final int avail) {
        b = buf;
        if (avail < 16) {
            throw new Malformed("a message of " + avail + " bytes");
        }
        if (b.getInt(base) != MAGIC) {
            throw new Malformed("bad magic " + Integer.toHexString(b.getInt(base)));
        }
        final int total = b.getInt(base + 4);
        if (total < 16 || total > avail) {
            throw new Malformed("length " + total + " outside the " + avail + " available bytes");
        }
        final int n = b.getInt(base + 8);
        if (n < 0 || n > (total - 16) / 16) {
            throw new Malformed("section count " + n);
        }
        tag = b.getInt(base + 12);
        kinds = new int[n];
        counts = new int[n];
        starts = new int[n];
        lens = new int[n];
        int at = 16;
        for (int i = 0; i < n; i++) {
            if (at + 16 > total) {
                throw new Malformed("section " + i + " header past the end");
            }
            final int kind = b.get(base + at) & 0xff;
            final int count = b.getInt(base + at + 4);
            final long len = b.getLong(base + at + 8);
            final int start = at + 16;
            if (count < 0 || len < 0 || start + len > total) {
                throw new Malformed("section " + i + " payload past the end");
            }
            final int w = width(kind);
            if (w > 0 ? (long) w * count != len : kind != BYTES && kind != STR && kind != MSG) {
                throw new Malformed("section " + i + ": kind " + kind + ", " + count + " values, " + len + " bytes");
            }
            kinds[i] = kind;
            counts[i] = count;
            starts[i] = base + start;
            lens[i] = (int) len;
            at = pad8(start + (int) len);
        }
        if (at < total) {
            throw new Malformed((total - at) + " trailing bytes");
        }
    }

    public static int width(final int kind) {
        switch (kind) {
            case BOOL:
            case I8:
                return 1;
            case I16:
            case CHAR:
                return 2;
            case I32:
            case F32:
            case HANDLE:
                return 4;
            case I64:
            case F64:
                return 8;
            default:
                return 0;
        }
    }

    public static int pad8(final int n) {
        return (n + 7) & ~7;
    }

    public int tag() {
        return tag;
    }

    public int sections() {
        return kinds.length;
    }

    public int kind(final int s) {
        return kinds[sec(s)];
    }

    public int count(final int s) {
        return counts[sec(s)];
    }

    private int sec(final int s) {
        if (s < 0 || s >= kinds.length) {
            throw new Malformed("no section " + s + " (the message has " + kinds.length + ")");
        }
        return s;
    }

    private int at(final int s, final int kind, final int row) {
        sec(s);
        if (kinds[s] != kind) {
            throw new Malformed("section " + s + " has kind " + kinds[s] + ", expected " + kind);
        }
        if (row < 0 || row >= counts[s]) {
            throw new Malformed("row " + row + " of section " + s + " with " + counts[s] + " rows");
        }
        return starts[s];
    }

    public boolean bool(final int s, final int r) {
        return b.get(at(s, BOOL, r) + r) != 0;
    }

    public byte i8(final int s, final int r) {
        return b.get(at(s, I8, r) + r);
    }

    public short i16(final int s, final int r) {
        return b.getShort(at(s, I16, r) + 2 * r);
    }

    public char ch(final int s, final int r) {
        return b.getChar(at(s, CHAR, r) + 2 * r);
    }

    public int i32(final int s, final int r) {
        return b.getInt(at(s, I32, r) + 4 * r);
    }

    public int handle(final int s, final int r) {
        return b.getInt(at(s, HANDLE, r) + 4 * r);
    }

    public long i64(final int s, final int r) {
        return b.getLong(at(s, I64, r) + 8 * r);
    }

    /** Raw IEEE bits of a float cell. */
    public int f32Bits(final int s, final int r) {
        return b.getInt(at(s, F32, r) + 4 * r);
    }

    /** Raw IEEE bits of a double cell. */
    public long f64Bits(final int s, final int r) {
        return b.getLong(at(s, F64, r) + 8 * r);
    }

    public double f64(final int s, final int r) {
        return Double.longBitsToDouble(f64Bits(s, r));
    }

    /** A string cell; null when the cell is null. Lone surrogates cross unchanged. */
    public String str(final int s, final int r) {
        final int st = at(s, STR, r);
        final int n = counts[s];
        final int a = b.getInt(st + 4 * r);
        final int e = b.getInt(st + 4 * r + 4);
        final int coder = b.get(st + 4 * (n + 1) + r);
        final int data = st + pad8(4 * (n + 1) + n);
        if (a < 0 || e < a || data + e > st + lens[s]) {
            throw new Malformed("string cell " + r + " of section " + s + " out of range");
        }
        switch (coder) {
            case LATIN1: {
                final byte[] x = new byte[e - a];
                b.get(data + a, x);
                return new String(x, StandardCharsets.ISO_8859_1);
            }
            case UTF16: {
                if (((e - a) & 1) != 0) {
                    throw new Malformed("UTF-16 cell of odd length");
                }
                final char[] c = new char[(e - a) >> 1];
                for (int k = 0; k < c.length; k++) {
                    c[k] = b.getChar(data + a + 2 * k);
                }
                return new String(c);
            }
            case NULL:
                return null;
            default:
                throw new Malformed("string coder " + coder);
        }
    }

    public String[] strs(final int s) {
        final String[] v = new String[count(s)];
        for (int i = 0; i < v.length; i++) {
            v[i] = str(s, i);
        }
        return v;
    }

    public int[] i32s(final int s) {
        final int[] v = new int[count(s)];
        for (int i = 0; i < v.length; i++) {
            v[i] = i32(s, i);
        }
        return v;
    }

    public byte[] bytes(final int s, final int r) {
        final int st = at(s, BYTES, r);
        final int n = counts[s];
        final int a = b.getInt(st + 4 * r);
        final int e = b.getInt(st + 4 * r + 4);
        final int data = st + pad8(4 * (n + 1));
        if (a < 0 || e < a || data + e > st + lens[s]) {
            throw new Malformed("bytes cell " + r + " of section " + s + " out of range");
        }
        final byte[] x = new byte[e - a];
        b.get(data + a, x);
        return x;
    }

    public Msg nested(final int s) {
        final int st = at(s, MSG, 0);
        return new Msg(b, st, lens[s]);
    }
}
