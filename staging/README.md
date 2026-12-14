# Clean-room JDK crates awaiting integration

These two standalone crates reproduce Java SE 17 behaviour that GATK-owned Rust code depends on. They were written only from the Java SE 17 specification, the JLS and black-box probes of Temurin 17.0.21.1+2. No OpenJDK source was read. The test suites that compare them against the JVM are kept off GitHub with the rest of the project's tests.

They are not part of the workspace yet (the root Cargo.toml has `exclude = ["staging"]`). Integration means:
1. Move `src/java/**` into `src/main/rust/java/` of rugatk-core. The core build generates modules from files, so drop the `mod.rs` files and the `lib.rs` re-exports.
2. Rerun their JVM suites through the project gate.
3. Get an independent review.

## j1: `java.lang` values

Contents:
- JStr: a Java String as UTF-16 code units.
- Integer, Long, Short, Byte and Character, with character tables generated from public API calls by `tools/GenCharacterData.java`.
- Double/Float parsing.
- The exact Math subset.
- `String.format` for integer, string, char and boolean conversions.
- JLS operator semantics.

Verified against the JVM with 0 mismatches:
- all 65,536 chars;
- about 3.8G integer toString/parse checks;
- 10^9 parseDouble/parseFloat strings, including the exact exception messages;
- 10^7 random format strings and the full flag grid;
- 442M string-operation checks.

NaN payloads are compared as "both NaN", because HotSpot itself varies them between interpreter and compiled code.

Routed to the JVM by design: regex split, non-ASCII case mapping, and `%e %f %g %a %t`. Not yet implemented: `Integer.decode`, the unsigned parse functions, `Character.getType` and `getNumericValue`.

## j2: `java.util` order and `Random`

Contents:
- HashMap and HashSet iteration order, from a black-box model (`docs/HashMap-model.md`, rules R1–R19).
- LinkedHashMap/Set and TreeMap.
- `java.util.Random` and `Collections.shuffle` (`docs/Random-model.md`).
- JavaHash/JavaEq.
- StrictMath sqrt and log (an fdlibm port).

Treeified bins are not modelled. When a bin would treeify, `needsJvmFallback()` is raised and the operation log must be replayed on a real `java.util.HashMap`.

Verified against the JVM:
- 1.08G HashMap operations, with 0 unflagged mismatches and 0 differences in 650k fallback replays;
- 2×10^7 outputs per Random method, bit-identical;
- shuffle and StrictMath.log, bit-identical.

Not yet tested: sequences longer than 10^5 operations on maps above 16,384 keys. See `j2/STATUS.md`.

Open decision: whether to keep the Rust `StrictMath.log`. The recommendation is to keep it only for upstream StrictMath call sites; `Math.log` stays a JVM call.
