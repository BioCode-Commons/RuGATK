package org.biocodecommons.rugatk.boot;

import java.util.Collections;
import java.util.IdentityHashMap;
import java.util.Set;

/**
 * An exception token table: one row per throwable, each root followed by its cause chain.
 * Columns: class, getMessage(), toString(), cause row (-1 for none), retained handle,
 * superclass offsets and superclass names (nearest first, ending with java.lang.Throwable),
 * and whether the object is a stand-in for an exception thrown by ported Rust code.
 * Every throwable of a chain is retained, so Rust can raise or print any link.
 */
public final class Tokens {
    private final Out.Strs classes = new Out.Strs();
    private final Out.Strs messages = new Out.Strs();
    private final Out.Strs texts = new Out.Strs();
    private final Out.Ints causes = new Out.Ints();
    private final Out.Ints handles = new Out.Ints();
    private final Out.Ints superOffsets = new Out.Ints();
    private final Out.Strs supers = new Out.Strs();
    private final Out.Bools standIns = new Out.Bools();

    public Tokens() {
        superOffsets.add(0);
    }

    /** Adds a throwable and its cause chain; returns the row of the throwable. */
    public int add(final Throwable t) {
        final int root = causes.n;
        final Set<Throwable> seen = Collections.newSetFromMap(new IdentityHashMap<>());
        Throwable cur = t;
        while (cur != null && seen.add(cur)) {
            final int row = causes.n;
            classes.add(cur.getClass().getName());
            messages.add(cur.getMessage());
            texts.add(cur.toString());
            handles.add(Handles.put(cur));
            standIns.add(Values.isStandIn(cur));
            for (Class<?> c = cur.getClass().getSuperclass(); c != null; c = c.getSuperclass()) {
                supers.add(c.getName());
                if (c == Throwable.class) {
                    break;
                }
            }
            superOffsets.add(supers.n);
            final Throwable next = cur.getCause();
            causes.add(next != null && !seen.contains(next) ? row + 1 : -1);
            cur = next;
        }
        return root;
    }

    public int rows() {
        return causes.n;
    }

    /** Writes the eight columns. */
    public void write(final Out o) {
        o.strs(classes);
        o.strs(messages);
        o.strs(texts);
        o.i32s(causes);
        o.handles(handles);
        o.i32s(superOffsets);
        o.strs(supers);
        o.bools(standIns);
    }

    /** The table as a nested message. */
    public Out nested() {
        final Out o = new Out();
        write(o);
        return o;
    }
}
