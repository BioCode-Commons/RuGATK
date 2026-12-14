# Porting conventions

RuGATK ports GATK-owned logic, one whole command at a time, into the `rugatk-core` crate. Output must be identical to stock GATK under [CONTRACT.md](CONTRACT.md). Third-party code stays in the pinned Java and is reached through the boundary in [BOUNDARY.md](BOUNDARY.md).

## What to port

- Port only code under `org.broadinstitute.hellbender`. HTSJDK, Picard, Barclay, Commons Math, opencsv, log4j, GKL and the JDK stay Java. Call them through the service traits in `rugatk/spi`, never one field at a time.
- Use values that HTSJDK derives, such as the alignment end or unclipped start, from the record columns. Do not recompute them.
- Upstream bugs are preserved bug for bug. Example: `tools/DumpTabixIndex.java` prints `chunkStart & 0xffff` where `chunkEnd` was meant.
- Commands whose output depends on identity hashes (FilterMutectCalls, the assembly graph) stay stock. Picard tools stay Java and are not counted.

## Files and names

- Replace `src/main/java` with `src/main/rust` and `.java` with `.rs`. Keep the package path, file stem and capitalization. Nested classes stay in their outer class's file.
- Keep upstream method names, including acronyms such as `BaseUtils.basesToIUPAC`. Constructors are `new`. Give each overload its own name and state the Java parameter types in its doc comment. CLI options and file formats keep their upstream spelling.
- Start every port file with this header:
  ```
  //! upstream: src/main/java/org/broadinstitute/hellbender/tools/DumpTabixIndex.java @ 0cde69e
  //! status: complete
  //! omitted: (none)
  ```
  `status` is `complete` or `partial`. `omitted` lists each non-private upstream method that is not ported, with the reason.
- JDK semantics go under `src/main/rust/java/` at the JDK package path (packages J1 and J2). Service traits go in `rugatk/spi/<family>.rs`, record views in `rugatk/model/<type>.rs`.

## Modules, tools and tests

- build.rs generates the module tree, so a new file needs no edit elsewhere. Every `.rs` file becomes a module at its path, and every directory an inline module. Do not write `mod` declarations for other files. A `package-info.rs` file may hold `//!` lines that document its directory.
- To register a command, put the line `crate::register_tool!(entry_fn);` at the start of a line in the port of the command's class. The command name is the file stem. Registration makes the command available to strict mode (`RUGATK_BACKEND=rust`). `auto` mode also needs a verified `routing/<Tool>.toml` (see [routing/README.md](../routing/README.md)).
- Unit tests go in `src/test/rust/<mirrored path>UnitTest.rs`, translated from the upstream `*UnitTest` class. `src/test` is git-ignored: make it a symlink to `rust-tests` in the package's verify worktree (`rugatk-work/vwt/<slug>/rust-tests`). build.rs merges the tests into the same module tree under `#[cfg(test)]`, so `super::` reaches the class under test.
- `rugatk-core` must never depend on `jni`. All JNI code lives in `crates/boundary-jni`.
- Do not edit shared files: `Cargo.toml`, `Cargo.lock`, `build.rs`, `src/main/rust/lib.rs`, `gatk`, `docs/**`, `Boot.java`, `Boundary.java`, `crates/boundary-jni/src/transport.rs` and the build scripts in `integrations/boundary/`. Ask the lead to change them.

## Numbers

- `+ - * / %` and `sqrt` on `f64` and `f32` are bit-identical to Java 17. So are casts from floating point to `int` and `long`, but Java narrows to `byte`, `short` and `char` through `int`: `(byte) 300.0` is 44, while Rust's `300.0 as i8` is 127. Do not use `mul_add` or Rust's transcendental functions (`powi`, `powf`, `ln`, `exp`, `log10` and the like). `Math.log`, `log10`, `exp`, `pow`, `log1p`, `expm1`, the other transcendental `Math` functions and all Commons Math functions are JVM calls through the function service, batched per vector.
- `Math.min` and `Math.max` return NaN if either argument is NaN and order `-0.0` below `0.0`. Rust's `f64::min` and `f64::max` do neither.
- Integers: wrapping arithmetic, shift counts masked as in Java, `>>>` through unsigned casts, `Math.round` semantics, and division by zero as `ArithmeticException`.
- Compare doubles as `Double.compare` does, not with `total_cmp`. Use stable sorts where Java's sort is stable.

## Text and collections

- Integer, character and string text, `%d`, `%s` and `%x`, integer parsing, `Double.parseDouble`, and `String` `hashCode`, `compareTo` and `split` use the clean-room Rust in `java/` (J1). Lengths and order are in UTF-16 units; use `JStr`.
- Double and float text written to output is formatted by the JVM at the sink. The same formatting used as a value inside logic is a JVM vector call.
- Regex and non-ASCII case mapping run in the JVM.
- `HashMap` and `HashSet` iteration order with string or boxed keys, `java.util.Random` and `Collections.shuffle` use the clean-room Rust (J2). Example: `tools/walkers/validation/Concordance.java` keeps filter records in a `HashMap<String, …>`. With enum or identity-hash keys the command stays stock.
- Clean-room rule: OpenJDK is GPL and RuGATK is Apache-2.0. Implement from the Javadoc and specifications only and verify by black-box tests. Never copy OpenJDK source.

## Effects and errors

- Rust never encodes a record or writes a file itself. Output, prints and logs go to the sink as an ordered effect log, which Java replays on real Java objects and streams, so buffering and partial output on failure are Java's own. Example: `tools/DumpTabixIndex.java` never closes its `PrintStream`, so after an exception the file holds only what its buffer had flushed.
- Issue effects in stock order. Where stock code would force a lazy decode (for example through `equals` or `hashCode` on a record), issue a touch, because output bytes depend on it.
- Changes to JVM-global state (`Locale.setDefault`, the Intel deflater and inflater factories, log levels, the temp directory, config-file properties) are explicit operations from Rust, in stock order.
- Errors are values that carry the Java exception class and message. Third-party exceptions arrive as tokens and are raised only where stock would throw them. Compose GATK's wrapper messages from the exact strings in the token. No `unwrap` or `expect` on a path that input can reach: a panic is an internal error, never a fallback.
