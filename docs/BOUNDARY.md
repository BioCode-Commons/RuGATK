# The boundary to third-party code

GATK-owned logic runs in Rust. HTSJDK, Picard, Barclay, Commons Math, opencsv, log4j, GKL and the JDK stay in the pinned Java. They are reached through coarse, batched calls inside one JVM process, never through per-field JNI.

## Process

- The stock `java` launcher owns the process:
  ```
  java <stock options> <user java options> @add-opens.args -Drugatk.core=<library> \
    -cp <pinned jar>:<boot jar> org.biocodecommons.rugatk.boot.Boot <tool> <args>
  ```
- The pinned jar is unmodified and first on the class path. `-cp` ignores the manifest's Add-Opens, so `add-opens.args` passes the same opens as flags. The class path does honour Multi-Release.
- `Boot.main` loads the Rust library and calls it once on the Java main thread. A nonzero result becomes `System.exit`.
- A Rust panic is caught at the entry point and becomes a distinct internal-error exit. Nothing falls back to stock.
- Rust issues GATK's changes to JVM-global state as explicit operations, in stock order.

## JVM options

- The user's Java options reach the JVM unchanged, as with stock.
- Options that change the module graph are unsupported in native mode: `--limit-modules`, `--add-modules`, `--module-path` (`-p`), `--upgrade-module-path` and `--patch-module`, from any source the JVM reads (`--java-options`, `JDK_JAVA_OPTIONS`, argument files). Under `-jar`, stock silently skips manifest Add-Opens entries for missing modules. Passed as flags under `-cp`, the same entries print `WARNING: Unknown module: …` on standard error: 10 lines on the pinned JVM with `--limit-modules java.base,java.logging`. build.py checks the flags only against the default module graph.
- Strict mode (`RUGATK_BACKEND=rust`) must reject these options with an explicit error before it starts the JVM, and `auto` runs such invocations stock. S0a implements both.

## Files

| File | Built by | Default location |
|---|---|---|
| Boot jar | `python3 integrations/boundary/build.py --gatk-jar "$GATK_LOCAL_JAR"` (`--out` defaults to `target/boundary`) | `target/boundary/rugatk-boot.jar` |
| JVM flags (`@` argument file) | the same command | `target/boundary/add-opens.args` |
| Native library | `cargo build --release --locked` | `target/release/librugatk_boundary_jni.so` |

The JVM loads the `crates/boundary-jni` library, which contains rugatk-core. `-Drugatk.core` gives its absolute path. `target/release/librugatk_core.so` has no JNI entry point and is not loaded.

The boot jar holds only classes under `org/biocodecommons/rugatk/` and a minimal manifest. It never replaces, patches or shadows a class or resource of the pinned jar.

## Code

| Side | Location | Convention |
|---|---|---|
| Traits | `src/main/rust/rugatk/spi/<family>.rs` | One file per service family |
| JNI implementation | `crates/boundary-jni/src/svc/<family>.rs` | Same family name; build.rs adds the module |
| Transport | `crates/boundary-jni/src/transport.rs`, `Boot.java`, `Boundary.java` | Lead-owned |
| Java shims | `integrations/boundary/java/org/biocodecommons/rugatk/boot/svc/Service<N>*.java` | `Service<N>` serves family N and is loaded by name; build.py compiles every file |

Family numbers, to be confirmed by S0a at gate G1: 2 reads (B2), 3 features and variants (B3), 4 functions (B4), 5 reference and byte streams (B5). Numbers 0 and 1 are reserved for S0a: handshake, arguments, streams and logging.

## Transport

- One static method: `long call(int service, int op, long handle, ByteBuffer req, ByteBuffer resp)`. The buffers are direct, little-endian and owned by Rust.
- A message is a header followed by columnar sections. Variable-width data is an offsets array plus bytes.
- Java strings cross losslessly as Latin-1 or UTF-16, with a flag. Rust holds them as `JStr`.
- Java objects are named by integer handles kept in arrays, never in hash maps.
- Each call returns one status: OK, an exception token, or "response buffer too small" with the size needed.

## Granularity

| Service | One call covers |
|---|---|
| Arguments | The whole command line: stock Barclay parses the stock tool class |
| Record sources | Up to 65,536 records or 32 MiB of columns |
| Sinks, prints and logs | One effect log per batch |
| Reference | One window per cache miss, as GATK's 1,000,000-base cache |
| Feature and read queries | One query per GATK cache miss |
| Functions | One vector of calls; tables are filled once at startup |
| Handshake | Once |

A batch window is capped at 64 MiB or one sixteenth of the maximum heap, whichever is smaller.

## Records, effects and exceptions

- Sources: Java decodes with HTSJDK and keeps each object in a window slot. Rust receives the columns it declared. An undeclared access is a slow single-slot call and is logged in the provenance file.
- Sinks: Rust sends an ordered effect log that Java replays: add, edit, build and touch a slot, print and format on real Java streams, log, edit headers, close. Replay stops at the first exception. The log is flushed before any call with side effects, before an error is raised, and at exit.
- Touch: output bytes depend on whether HTSJDK objects are still lazy. `VCFEncoder` writes raw genotype text while genotypes are lazy. `BAMRecordCodec` writes the raw block unless `mBinaryDataStale` is set, which every setter does. Rust issues a touch wherever stock would force a decode.
- Exceptions: a token holds the class, `getMessage()`, `toString()`, the cause chain and the Throwable. It is raised only where stock would throw: a source batch ends at the last good record, a column cell can hold a token, and a replay reports the index of the failing effect. Java prints stack traces.
- Third-party output written during read-ahead is captured with its record number and replayed when Rust reaches that record.
- Values that HTSJDK derives from a record (alignment end, unclipped start and the like) are computed in Java and shipped as columns. Rust does not recompute them, except in the accessor kernel below.
- Which JDK behaviour runs in Rust and which in the JVM is listed in [PORTING.md](PORTING.md).

## Accessor kernel

Approved by the user on 2026-12-14. A small Rust kernel computes three kinds of keys from shipped columns instead of asking Java:

- flag-bit tests on the SAM flag;
- interval predicates, such as overlap and containment, on coordinates that HTSJDK computed and shipped, never on coordinates Rust derives;
- allele equality.

Safeguards:

- The kernel stays under 300 lines, in `src/main/rust/rugatk/model/` with the record views.
- Before any command relies on it, it is verified against the Java accessors on every record in the corpus.
- If it is rejected or fails that check, Java supplies these keys as columns instead.

Every other value derived from a record comes from Java.

## Consequences

- I/O-bound commands run at about stock speed, because Java still decodes and encodes every record.
- Barclay still runs GATK tool constructors and plugin descriptors in Java while it parses arguments.
- Java holds a whole batch, so behaviour on a small heap differs. The contract allows this.
