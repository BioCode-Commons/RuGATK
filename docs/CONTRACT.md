# Equivalence contract

A native command is accepted only when it behaves exactly like stock GATK under this contract. The differential harness in the rugatk-verify repository (`difftest/vt`) enforces it; `vt masks` prints the exact mask rules that this page summarizes.

## Stock

Stock means the official 4.7.0.0 release launcher with its local jar (SHA-256 `882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365`), run with Temurin 17.0.21.1+2 on the reference platform, x86_64 Linux host w0, in a pinned environment. It never means this repository's `gatk` launcher.

## Must be identical

- Exit status.
- Standard output, byte for byte. No mask applies to it.
- The set of files written, and every byte of every file, including compressed files and indexes (BGZF, BAM, `.bai`, `.tbi`, `.idx`, `.md5`) and dates written into files, such as the `Date=` field of `##GATKCommandLine`. The only file mask is the Tribble index time below.
- Standard error, line for line, after the masks below. Extra or missing lines, exception classes and messages, and every number the masks do not name must match.

## Clock

Both sides run with the real-time clock frozen at one instant by an `LD_PRELOAD` shim, which also covers the Rust library inside the JVM. Monotonic and CPU clocks run normally. So dates are equal on both sides and are compared, not masked.

A port therefore reads the clock where stock does and from the same kind of clock. Example: `ProgressMeter` decides when to print a row from `System.currentTimeMillis()`, which is frozen, so stock prints no periodic rows and the port must print none either.

## Masks

Standard error only, in this order:

1. The launcher prelude at the very start: `Using GATK jar …`, then `Running:` and the command line.
2. Paths: the exact roots of the run directory, the pinned jar, the release directory, the JDK, the candidate's repositories and the home directory become placeholders. No other path is rewritten.
3. The time of day at the start of a log4j line and in the second field of an HTSJDK `Log` line.
4. The date in GATK's `Start Date/Time:` line.
5. The date and the minutes in the final `[<date>] <Class> done. Elapsed time: X minutes.` line.
6. ProgressMeter rows: the elapsed-minutes and rate columns, and the padding between columns. The locus and the record count stay exact.
7. The minutes in `Traversal complete. Processed N total <unit> in X minutes.`
8. Elapsed seconds in four fixed messages: PairHMM compute time, the PDHMM JNI timings, Smith-Waterman compute time and the NIO download time.
9. `user@host` in the `Executing as` line.
10. The number in the final `Runtime.totalMemory()=N` line, which differs even between two stock runs.
11. Each run of consecutive Java stack frames (`\tat …`, `… N more`, `… N common frames omitted`) becomes one line. Exception class, message and `Caused by:` lines stay exact.

One file mask: in a file that starts with the Tribble `TIDX` magic, the 8-byte `indexedFileTS` field, the indexed file's modification time stamped by the kernel, is zeroed on both sides. Every other byte, including the indexed path, size and MD5 fields, stays exact.

Nothing else is masked: no other time, number, path or whitespace, and no version string. RuGATK never writes its own version into an output. A difference between two stock runs that no mask covers is investigated, not masked.

## May differ

- Behaviour when memory runs out, in cases marked as low-heap. Such a divergence is recorded as exempt, never as a pass.
- The heap size in `Runtime.totalMemory()` and the frames of a stack trace, as masked above.
- Known edge: in long stock runs, HotSpot's OmitStackTraceInFastThrow can drop the message of a frequently thrown exception. Ports always carry the message. This is handled in an error-path case only if one shows up.

## Routes and provenance

Target behaviour of `gatk`, implemented by S0a:

- `RUGATK_BACKEND` unset, `stock` or `upstream`: stock, with the release launcher's exact command line.
- `RUGATK_BACKEND=rust` (strict): a registered command runs natively; anything unsupported fails with an error and never falls back to stock. Unsupported includes the module-restricting JVM options listed in [BOUNDARY.md](BOUNDARY.md#jvm-options).
- `RUGATK_BACKEND=auto`: natively inside a verified envelope ([routing/README.md](../routing/README.md)), otherwise stock. Off until the user enables it.
- In every mode, `--help`, `--list`, no arguments, unknown tools and Picard tools run stock.

When `RUGATK_PROVENANCE_OUT` is set, `gatk` and the native code write one JSON object to that path, even when the command fails, so a silent fallback to stock cannot pass the gate. Fields:

| Field | Value |
|---|---|
| `route` | `native` if the command ran in Rust through the boundary, `stock` if stock GATK ran it |
| `tool` | The command name, as on the command line |
| `core_sha256` | SHA-256 of the native library the JVM loaded (`-Drugatk.core`); `null` on the stock route |
| `boot_jar_sha256` | SHA-256 of the boot jar on the class path; `null` on the stock route |
| `pinned_jar_sha256` | SHA-256 of the GATK jar that ran |
| `jni_calls` | Number of boundary calls made; `0` on the stock route |
| `undeclared_accesses` | Record columns read through the slow single-slot call (see [BOUNDARY.md](BOUNDARY.md)), each with its service, column and count; empty if none |

Current behaviour, until S0a changes `gatk`: `RUGATK_BACKEND=rust` runs the frozen legacy hybrid. That means the `gatk-rs` binary, overlay jars for some commands and, for FilterMutectCalls, stock Java from the release jar. `annotations` and `bqsr` run legacy overlays, and `auto` is rejected. No route writes a provenance record and none reads routing files, so no current route can pass a gate that requires provenance.

## How it is checked

- Each case runs stock twice and the candidate once, from the same working directory and environment, with the frozen clock. The two stock runs show what varies.
- The candidate runs with `RUGATK_BACKEND=rust` and `RUGATK_PROVENANCE_OUT` set. A run without a provenance record, or with one that is not a JSON object, fails.
- Batch sizes 1, 7, 4,096 and the default must give identical output.
- Identity-hash probe: stock is rerun with `-XX:+UnlockExperimentalVMOptions -XX:hashCode=2` and with `-XX:hashCode=3`. If stock output changes, the command stays stock.
- Upstream bugs are part of stock behaviour and are reproduced.
