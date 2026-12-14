package org.biocodecommons.rugatk.boot;

import java.io.PrintStream;
import java.lang.reflect.Array;
import java.lang.reflect.Constructor;
import java.lang.reflect.Field;
import java.lang.reflect.InvocationTargetException;
import java.lang.reflect.Method;
import java.lang.reflect.Modifier;
import java.text.DecimalFormat;
import java.time.format.DateTimeFormatter;
import java.time.temporal.TemporalAccessor;
import java.util.Arrays;
import java.util.Collections;
import java.util.IdentityHashMap;
import java.util.Objects;
import java.util.Set;

/** Typed operands, reflective calls, Java-rendered text and exception chains. */
public final class Values {
    private static final ClassLoader LOADER = Values.class.getClassLoader();

    private Values() {
    }

    /** A class by Java type name: primitives, {@code T[]} arrays, or binary class names. */
    public static Class<?> type(final String name) throws ClassNotFoundException {
        switch (name) {
            case "boolean":
                return boolean.class;
            case "byte":
                return byte.class;
            case "short":
                return short.class;
            case "char":
                return char.class;
            case "int":
                return int.class;
            case "long":
                return long.class;
            case "float":
                return float.class;
            case "double":
                return double.class;
            case "void":
                return void.class;
            default:
                if (name.endsWith("[]")) {
                    return Array.newInstance(type(name.substring(0, name.length() - 2)), 0).getClass();
                }
                return Class.forName(name, false, LOADER);
        }
    }

    /** {@code System.out} for 1, {@code System.err} for 2, else a retained PrintStream. */
    public static PrintStream stream(final int id) {
        switch (id) {
            case 1:
                return System.out;
            case 2:
                return System.err;
            default:
                return (PrintStream) Handles.get(id);
        }
    }

    /** Reads one typed value (see {@code JValue} in rugatk-core). */
    public static Object read(final Effects.Cursor c, final Object[] results) throws ReflectiveOperationException {
        final int tag = c.i();
        switch (tag) {
            case 0:
                return null;
            case 1:
                return c.i() != 0;
            case 2:
                return (byte) c.i();
            case 3:
                return (short) c.i();
            case 4:
                return (char) c.i();
            case 5:
                return c.i();
            case 6:
                return c.l();
            case 7:
                return Float.intBitsToFloat(c.i());
            case 8:
                return c.d();
            case 9:
                return c.s();
            case 10:
                return c.obj();
            case 11: {
                final Class<?> e = type(c.s());
                return enumConstant(e, c.s());
            }
            case 12: {
                final Class<?> k = type(c.s());
                final Field f = field(k, c.s());
                return f.get(null);
            }
            case 13: {
                final int i = c.i();
                if (results == null || i < 0 || i >= results.length) {
                    throw new Msg.Malformed("result operand " + i + " outside an invocation vector");
                }
                return results[i];
            }
            case 14: {
                final Class<?> component = type(c.s());
                final int n = c.i();
                final Object array = Array.newInstance(component, n);
                for (int k = 0; k < n; k++) {
                    Array.set(array, k, read(c, results));
                }
                return array;
            }
            default:
                throw new Msg.Malformed("value tag " + tag);
        }
    }

    public static Object enumConstant(final Class<?> e, final String name) {
        final Object[] constants = e.getEnumConstants();
        if (constants == null) {
            throw new IllegalArgumentException(e.getName() + " is not an enum");
        }
        for (final Object o : constants) {
            if (((Enum<?>) o).name().equals(name)) {
                return o;
            }
        }
        throw new IllegalArgumentException("No enum constant " + e.getCanonicalName() + "." + name);
    }

    public static Field field(final Class<?> k, final String name) throws NoSuchFieldException {
        try {
            return k.getField(name);
        } catch (final NoSuchFieldException e) {
            for (Class<?> c = k; c != null; c = c.getSuperclass()) {
                try {
                    final Field f = c.getDeclaredField(name);
                    f.setAccessible(true);
                    return f;
                } catch (final NoSuchFieldException ignored) {
                    // try the superclass
                }
            }
            throw e;
        }
    }

    public static Method method(final Class<?> k, final String name, final Class<?>[] params) throws NoSuchMethodException {
        try {
            final Method m = k.getMethod(name, params);
            m.trySetAccessible();
            return m;
        } catch (final NoSuchMethodException e) {
            for (Class<?> c = k; c != null; c = c.getSuperclass()) {
                try {
                    final Method m = c.getDeclaredMethod(name, params);
                    m.setAccessible(true);
                    return m;
                } catch (final NoSuchMethodException ignored) {
                    // try the superclass
                }
            }
            throw e;
        }
    }

    /**
     * Runs one call of an invocation vector: class, method ({@code <init>} for a
     * constructor), parameter types, receiver handle (0 static, -1 the first argument),
     * arguments. The target's own exception is thrown unwrapped.
     */
    public static Object invoke(final Effects.Cursor c, final Object[] results) throws Throwable {
        final String className = c.s();
        final String name = c.s();
        final int np = c.i();
        final Class<?>[] params = new Class<?>[np];
        for (int i = 0; i < np; i++) {
            params[i] = type(c.s());
        }
        final int receiver = c.h();
        final int na = c.i();
        Object[] args = new Object[na];
        for (int i = 0; i < na; i++) {
            args[i] = read(c, results);
        }
        final Class<?> k = type(className);
        try {
            if (name.equals("<init>")) {
                final Constructor<?> ctor = k.getDeclaredConstructor(params);
                ctor.trySetAccessible();
                return ctor.newInstance(args);
            }
            final Method m = method(k, name, params);
            Object target = null;
            if (receiver == -1) {
                if (na == 0) {
                    throw new Msg.Malformed("call on a result without a receiver argument");
                }
                target = args[0];
                args = Arrays.copyOfRange(args, 1, na);
            } else if (receiver != 0) {
                target = Handles.get(receiver);
            }
            if (Modifier.isStatic(m.getModifiers())) {
                target = null;
            } else if (target == null) {
                // As a Java call site would: the JVM throws NullPointerException.
                Objects.requireNonNull(target);
            }
            return m.invoke(target, args);
        } catch (final InvocationTargetException e) {
            final Throwable cause = e.getCause();
            throw cause != null ? cause : e;
        }
    }

    /** Renders a {@code Text} operand: literals plus values the JVM formats. */
    public static String text(final Effects.Cursor c) throws ReflectiveOperationException {
        final int n = c.i();
        if (n == 1) {
            return part(c);
        }
        final StringBuilder sb = new StringBuilder();
        for (int i = 0; i < n; i++) {
            sb.append(part(c));
        }
        return sb.toString();
    }

    private static String part(final Effects.Cursor c) throws ReflectiveOperationException {
        final int tag = c.i();
        switch (tag) {
            case 0:
                return c.s();
            case 1: {
                final String pattern = c.s();
                return new DecimalFormat(pattern).format(c.d());
            }
            case 2: {
                final String format = c.s();
                final int n = c.i();
                final Object[] args = new Object[n];
                for (int i = 0; i < n; i++) {
                    args[i] = read(c, null);
                }
                return String.format(format, args);
            }
            case 3:
                return String.valueOf(c.d());
            case 4:
                return String.valueOf(Float.intBitsToFloat(c.i()));
            case 5: {
                final TemporalAccessor t = (TemporalAccessor) c.obj();
                final DateTimeFormatter f = (DateTimeFormatter) c.obj();
                return f.format(t);
            }
            case 6:
                return String.valueOf(c.obj());
            default:
                throw new Msg.Malformed("text part tag " + tag);
        }
    }

    /**
     * Reads an exception chain operand: n links, each either 1 and a handle (a Java
     * throwable, always the last link) or 0 and class, message, toString (a Rust-thrown
     * exception), and returns its first throwable.
     */
    public static Throwable chain(final Effects.Cursor c) {
        final int n = c.i();
        final boolean[] java = new boolean[n];
        final int[] handles = new int[n];
        final String[][] rust = new String[n][];
        for (int k = 0; k < n; k++) {
            java[k] = c.i() == 1;
            if (java[k]) {
                handles[k] = c.h();
            } else {
                rust[k] = new String[] {c.s(), c.s(), c.s()};
            }
        }
        Throwable t = null;
        for (int k = n - 1; k >= 0; k--) {
            t = java[k] ? (Throwable) Handles.get(handles[k]) : standIn(rust[k][0], rust[k][1], rust[k][2], t);
        }
        return t;
    }

    /**
     * An object for a Rust-thrown exception: an instance of its real class when one can be
     * made whose getMessage() and toString() are exactly the given ones, else a
     * {@link RustThrowable}.
     */
    public static Throwable standIn(final String className, final String message, final String text, final Throwable cause) {
        final Throwable t = makeStandIn(className, message, text, cause);
        STAND_INS.add(t);
        return t;
    }

    /** Objects made by {@link #standIn}: their Java stack frames are not stock's. */
    private static final Set<Throwable> STAND_INS = Collections.synchronizedSet(Collections.newSetFromMap(new IdentityHashMap<>()));

    /** Whether the throwable was made for an exception thrown by ported Rust code. */
    public static boolean isStandIn(final Throwable t) {
        return t instanceof RustThrowable || STAND_INS.contains(t);
    }

    private static Throwable makeStandIn(final String className, final String message, final String text, final Throwable cause) {
        try {
            final Class<?> k = Class.forName(className, false, LOADER);
            if (Throwable.class.isAssignableFrom(k)) {
                final Throwable t = instantiate(k, message);
                if (t != null) {
                    final Field detail = Throwable.class.getDeclaredField("detailMessage");
                    detail.setAccessible(true);
                    detail.set(t, message);
                    final Field causeField = Throwable.class.getDeclaredField("cause");
                    causeField.setAccessible(true);
                    causeField.set(t, cause);
                    if (text.equals(t.toString()) && Objects.equals(message, t.getMessage()) && t.getCause() == cause) {
                        return t;
                    }
                }
            }
        } catch (final ReflectiveOperationException | RuntimeException | LinkageError e) {
            // fall back to the stand-in
        }
        return new RustThrowable(className, message, text, cause);
    }

    private static Throwable instantiate(final Class<?> k, final String message) {
        try {
            final Constructor<?> c = k.getDeclaredConstructor(String.class);
            c.setAccessible(true);
            return (Throwable) c.newInstance(message);
        } catch (final ReflectiveOperationException | RuntimeException e) {
            // try the no-argument constructor
        }
        try {
            final Constructor<?> c = k.getDeclaredConstructor();
            c.setAccessible(true);
            return (Throwable) c.newInstance();
        } catch (final ReflectiveOperationException | RuntimeException e) {
            return null;
        }
    }

    /** Column builder for typed results: tag, 64-bit payload, string, class, handle. */
    public static final class Results {
        public final Out.Bytes tags = new Out.Bytes();
        public final Out.Longs longs = new Out.Longs();
        public final Out.Strs strs = new Out.Strs();
        public final Out.Strs classes = new Out.Strs();

        /** Tags: 0 null, 1 boolean, 2 byte, 3 short, 4 char, 5 int, 6 long, 7 float, 8 double, 9 String, 10 object. */
        public void add(final Object v) {
            int tag = 10;
            long payload = 0;
            String s = null;
            String cls = null;
            if (v == null) {
                tag = 0;
            } else if (v instanceof Boolean) {
                tag = 1;
                payload = (Boolean) v ? 1 : 0;
            } else if (v instanceof Byte) {
                tag = 2;
                payload = (Byte) v;
            } else if (v instanceof Short) {
                tag = 3;
                payload = (Short) v;
            } else if (v instanceof Character) {
                tag = 4;
                payload = (Character) v;
            } else if (v instanceof Integer) {
                tag = 5;
                payload = (Integer) v;
            } else if (v instanceof Long) {
                tag = 6;
                payload = (Long) v;
            } else if (v instanceof Float) {
                tag = 7;
                payload = Float.floatToRawIntBits((Float) v);
            } else if (v instanceof Double) {
                tag = 8;
                payload = Double.doubleToRawLongBits((Double) v);
            } else if (v instanceof String) {
                tag = 9;
                s = (String) v;
            } else {
                payload = Handles.put(v);
                cls = v.getClass().getName();
            }
            raw(tag, payload, s, cls);
        }

        public void raw(final int tag, final long payload, final String s, final String cls) {
            tags.add(tag);
            longs.add(payload);
            strs.add(s);
            classes.add(cls);
        }
    }
}
