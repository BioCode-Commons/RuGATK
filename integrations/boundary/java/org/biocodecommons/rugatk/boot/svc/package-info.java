/**
 * Java service shims, loaded by naming convention so that adding one needs no shared edit.
 *
 * <p>Service family {@code N} is served by the class {@code Service<N>} in this package, for
 * example {@code Service2} for read sources and sinks. A family's helper classes start with the
 * same prefix, such as {@code Service2Sink}. The boundary loads {@code Service<N>} by name at the
 * handshake; build.py compiles every source file here. Family numbers are listed in
 * docs/BOUNDARY.md.
 *
 * <p>Shims call the pinned jar's classes; they never replace, patch or shadow them.
 */
package org.biocodecommons.rugatk.boot.svc;
