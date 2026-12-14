package org.rugatk.bindings;

import htsjdk.samtools.SAMReadGroupRecord;
import java.util.Iterator;

/** Typed transport for the release HTSJDK read-group accessor. */
public final class ReadGroupAccess {
    private ReadGroupAccess() {}

    public static String nextSample(final Iterator<?> readGroups) {
        final SAMReadGroupRecord readGroup = (SAMReadGroupRecord) readGroups.next();
        return readGroup.getSample();
    }
}
