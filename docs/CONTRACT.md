# Equivalence contract

A native command is accepted only when it behaves exactly like stock GATK under this contract.

## Stock

Stock means the official 4.7.0.0 release launcher with its local jar (SHA-256 `882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365`), run with Temurin 17.0.21.1+2 on the reference platform, x86_64 Linux host w0, in a pinned environment. It never means this repository's `gatk` launcher.

## Must be identical

- Exit status.
- Standard output, byte for byte.
- The set of files written, and every file's bytes. This includes compressed files and indexes: BGZF, BAM, `.bai`, `.tbi`, `.idx` and `.md5`.
- Standard error: message text and order.

## Masked

Only timestamps and paths are masked:

- clock readings: log timestamps, the start date, elapsed times, the `Date=` field of `##GATKCommandLine`, the modification time in a Tribble `.idx` header, and the periodic progress lines, whose number and rates depend on the clock;
- file-system paths.

Nothing else is masked. There is no version mask: RuGATK never writes its own version into an output. A difference between two stock runs that is neither a timestamp nor a path is investigated, not masked.

## May differ

- Behaviour when memory runs out, including results under a small heap.
- The frames of a Java stack trace. The exception class and message must still match.

## How it is checked

- Each case runs stock twice and the candidate once, from the same working directory and environment. The two stock runs show what varies.
- The candidate runs with `RUGATK_BACKEND=rust`, which never falls back to stock, and must leave a provenance record of the native code it ran.
- Batch sizes 1, 7, 4,096 and the default must give identical output.
- Identity-hash probe: stock is rerun with `-XX:+UnlockExperimentalVMOptions -XX:hashCode=2` and with `-XX:hashCode=3`. If stock output changes, the command stays stock.
- Upstream bugs are part of stock behaviour and are reproduced.
