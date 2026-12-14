package org.biocodecommons.rugatk.boot;

import java.util.Arrays;

/**
 * Writes one boundary message into a growable array: the header, then one section per
 * column. A nested message ({@code MSG} section) is written by its own {@code Out}.
 */
public final class Out {
    private byte[] a = new byte[1 << 12];
    private int pos;
    private int sections;

    public Out() {
        reset();
    }

    /** Starts a new message, discarding what was written. */
    public void reset() {
        pos = 0;
        sections = 0;
        putInt(0, Msg.MAGIC);
        putInt(4, 0);
        putInt(8, 0);
        putInt(12, 0);
        pos = 16;
    }

    public void tag(final int t) {
        putInt(12, t);
    }

    /** Patches the header; returns the message length. */
    public int finish() {
        putInt(4, pos);
        putInt(8, sections);
        return pos;
    }

    public byte[] array() {
        return a;
    }

    public int length() {
        return pos;
    }

    private void ensure(final int more) {
        if (more > a.length - pos) {
            a = Arrays.copyOf(a, Math.max(a.length * 2, pos + more));
        }
    }

    private void putInt(final int at, final int v) {
        a[at] = (byte) v;
        a[at + 1] = (byte) (v >>> 8);
        a[at + 2] = (byte) (v >>> 16);
        a[at + 3] = (byte) (v >>> 24);
    }

    private void putLong(final int at, final long v) {
        putInt(at, (int) v);
        putInt(at + 4, (int) (v >>> 32));
    }

    private void header(final int kind, final int count, final long len) {
        ensure(16);
        a[pos] = (byte) kind;
        a[pos + 1] = 0;
        a[pos + 2] = 0;
        a[pos + 3] = 0;
        putInt(pos + 4, count);
        putLong(pos + 8, len);
        pos += 16;
        sections++;
    }

    private void pad() {
        final int p = Msg.pad8(pos);
        ensure(p - pos);
        while (pos < p) {
            a[pos++] = 0;
        }
    }

    public void bools(final boolean[] v, final int n) {
        header(Msg.BOOL, n, n);
        ensure(n);
        for (int i = 0; i < n; i++) {
            a[pos++] = (byte) (v[i] ? 1 : 0);
        }
        pad();
    }

    public void i8s(final byte[] v, final int n) {
        header(Msg.I8, n, n);
        ensure(n);
        System.arraycopy(v, 0, a, pos, n);
        pos += n;
        pad();
    }

    public void i16s(final short[] v, final int n) {
        header(Msg.I16, n, 2L * n);
        ensure(2 * n);
        for (int i = 0; i < n; i++) {
            a[pos++] = (byte) v[i];
            a[pos++] = (byte) (v[i] >>> 8);
        }
        pad();
    }

    public void chars(final char[] v, final int n) {
        header(Msg.CHAR, n, 2L * n);
        ensure(2 * n);
        for (int i = 0; i < n; i++) {
            a[pos++] = (byte) v[i];
            a[pos++] = (byte) (v[i] >>> 8);
        }
        pad();
    }

    private void fixed32(final int kind, final int[] v, final int n) {
        header(kind, n, 4L * n);
        ensure(4 * n);
        for (int i = 0; i < n; i++) {
            putInt(pos, v[i]);
            pos += 4;
        }
        pad();
    }

    private void fixed64(final int kind, final long[] v, final int n) {
        header(kind, n, 8L * n);
        ensure(8 * n);
        for (int i = 0; i < n; i++) {
            putLong(pos, v[i]);
            pos += 8;
        }
        pad();
    }

    public void i32s(final int[] v, final int n) {
        fixed32(Msg.I32, v, n);
    }

    public void handles(final int[] v, final int n) {
        fixed32(Msg.HANDLE, v, n);
    }

    public void f32Bits(final int[] v, final int n) {
        fixed32(Msg.F32, v, n);
    }

    public void i64s(final long[] v, final int n) {
        fixed64(Msg.I64, v, n);
    }

    public void f64Bits(final long[] v, final int n) {
        fixed64(Msg.F64, v, n);
    }

    private static boolean latin1(final String s) {
        for (int i = 0; i < s.length(); i++) {
            if (s.charAt(i) > 0xff) {
                return false;
            }
        }
        return true;
    }

    /** A string column: Latin-1 cells where every char fits, UTF-16LE otherwise. */
    public void strs(final String[] v, final int n) {
        final byte[] coders = new byte[n];
        long data = 0;
        for (int i = 0; i < n; i++) {
            final String s = v[i];
            if (s == null) {
                coders[i] = Msg.NULL;
            } else if (latin1(s)) {
                coders[i] = Msg.LATIN1;
                data += s.length();
            } else {
                coders[i] = Msg.UTF16;
                data += 2L * s.length();
            }
        }
        final int head = Msg.pad8(4 * (n + 1) + n);
        header(Msg.STR, n, head + data);
        ensure(head + (int) data + 8);
        int off = 0;
        putInt(pos, 0);
        pos += 4;
        for (int i = 0; i < n; i++) {
            final String s = v[i];
            off += s == null ? 0 : coders[i] == Msg.LATIN1 ? s.length() : 2 * s.length();
            putInt(pos, off);
            pos += 4;
        }
        System.arraycopy(coders, 0, a, pos, n);
        pos += n;
        pad();
        for (int i = 0; i < n; i++) {
            final String s = v[i];
            if (s == null) {
                continue;
            }
            if (coders[i] == Msg.LATIN1) {
                for (int k = 0; k < s.length(); k++) {
                    a[pos++] = (byte) s.charAt(k);
                }
            } else {
                for (int k = 0; k < s.length(); k++) {
                    final char c = s.charAt(k);
                    a[pos++] = (byte) c;
                    a[pos++] = (byte) (c >>> 8);
                }
            }
        }
        pad();
    }

    public void bytesCol(final byte[][] v, final int n) {
        long data = 0;
        for (int i = 0; i < n; i++) {
            data += v[i].length;
        }
        final int head = Msg.pad8(4 * (n + 1));
        header(Msg.BYTES, n, head + data);
        ensure(head + (int) data + 8);
        int off = 0;
        putInt(pos, 0);
        pos += 4;
        for (int i = 0; i < n; i++) {
            off += v[i].length;
            putInt(pos, off);
            pos += 4;
        }
        pad();
        for (int i = 0; i < n; i++) {
            System.arraycopy(v[i], 0, a, pos, v[i].length);
            pos += v[i].length;
        }
        pad();
    }

    /** A nested message, finished by this call. */
    public void msg(final Out nested) {
        final int len = nested.finish();
        header(Msg.MSG, 1, len);
        ensure(len);
        System.arraycopy(nested.a, 0, a, pos, len);
        pos += len;
        pad();
    }

    public void i8s(final Bytes v) {
        i8s(v.a, v.n);
    }

    public void bools(final Bools v) {
        bools(v.a, v.n);
    }

    public void i32s(final Ints v) {
        i32s(v.a, v.n);
    }

    public void handles(final Ints v) {
        handles(v.a, v.n);
    }

    public void i64s(final Longs v) {
        i64s(v.a, v.n);
    }

    public void strs(final Strs v) {
        strs(v.a, v.n);
    }

    public void bytesCol(final Blobs v) {
        bytesCol(v.a, v.n);
    }

    /** Growable column of ints. */
    public static final class Ints {
        public int[] a = new int[16];
        public int n;

        public void add(final int v) {
            if (n == a.length) {
                a = Arrays.copyOf(a, 2 * n);
            }
            a[n++] = v;
        }
    }

    /** Growable column of longs. */
    public static final class Longs {
        public long[] a = new long[16];
        public int n;

        public void add(final long v) {
            if (n == a.length) {
                a = Arrays.copyOf(a, 2 * n);
            }
            a[n++] = v;
        }
    }

    /** Growable column of bytes. */
    public static final class Bytes {
        public byte[] a = new byte[16];
        public int n;

        public void add(final int v) {
            if (n == a.length) {
                a = Arrays.copyOf(a, 2 * n);
            }
            a[n++] = (byte) v;
        }
    }

    /** Growable column of booleans. */
    public static final class Bools {
        public boolean[] a = new boolean[16];
        public int n;

        public void add(final boolean v) {
            if (n == a.length) {
                a = Arrays.copyOf(a, 2 * n);
            }
            a[n++] = v;
        }
    }

    /** Growable column of strings (null allowed). */
    public static final class Strs {
        public String[] a = new String[16];
        public int n;

        public void add(final String v) {
            if (n == a.length) {
                a = Arrays.copyOf(a, 2 * n);
            }
            a[n++] = v;
        }
    }

    /** Growable column of byte arrays. */
    public static final class Blobs {
        public byte[][] a = new byte[16][];
        public int n;

        public void add(final byte[] v) {
            if (n == a.length) {
                a = Arrays.copyOf(a, 2 * n);
            }
            a[n++] = v;
        }
    }
}
