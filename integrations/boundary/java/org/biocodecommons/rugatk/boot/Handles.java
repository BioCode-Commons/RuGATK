package org.biocodecommons.rugatk.boot;

import java.util.Arrays;

/**
 * The table of Java objects that Rust refers to by integer handle.
 *
 * <p>A handle is {@code generation << 24 | index} with a generation from 1 to 127, so every
 * handle is at least {@code 1 << 24}; 0 is null. Smaller values are reserved ids (1 is
 * {@code System.out} and 2 is {@code System.err} in print effects). A released slot is
 * reused with the next generation, so a stale handle is detected rather than misread.
 */
public final class Handles {
    private static Object[] objects = new Object[1024];
    private static byte[] generations = new byte[1024];
    private static int[] free = new int[256];
    private static int freeCount;
    private static int next;
    private static int live;

    private Handles() {
    }

    /** Retains an object; null gives handle 0. */
    public static synchronized int put(final Object o) {
        if (o == null) {
            return 0;
        }
        final int i;
        if (freeCount > 0) {
            i = free[--freeCount];
        } else {
            if (next == objects.length) {
                if (next >= (1 << 24)) {
                    throw new IllegalStateException("the handle table is full");
                }
                objects = Arrays.copyOf(objects, 2 * next);
                generations = Arrays.copyOf(generations, 2 * next);
            }
            i = next++;
        }
        if (generations[i] == 0) {
            generations[i] = 1;
        }
        objects[i] = o;
        live++;
        return (generations[i] << 24) | i;
    }

    /** The object of a handle (null for 0); a stale or unknown handle is a boundary bug. */
    public static synchronized Object get(final int h) {
        if (h == 0) {
            return null;
        }
        final int i = h & 0xffffff;
        final int g = h >>> 24;
        if (g < 1 || i >= next || objects[i] == null || generations[i] != g) {
            throw new Msg.Malformed("stale or unknown handle " + h);
        }
        return objects[i];
    }

    public static synchronized void release(final int h) {
        if (h == 0) {
            return;
        }
        get(h);
        final int i = h & 0xffffff;
        objects[i] = null;
        generations[i] = (byte) (generations[i] % 127 + 1);
        if (freeCount == free.length) {
            free = Arrays.copyOf(free, 2 * freeCount);
        }
        free[freeCount++] = i;
        live--;
    }

    /** Number of retained objects. */
    public static synchronized int live() {
        return live;
    }
}
