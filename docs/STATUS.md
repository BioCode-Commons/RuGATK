# Project status and contributor handoff (14 December 2026)

All current work is on the branch `handoff/2026-12-14`; see [HANDOFF.md](HANDOFF.md) for which parts are already reviewed. `main` stays at the earlier hybrid snapshot (4bd13cc) until the maintainers promote the trunk. Start new work from a trunk recreated from this branch (see HANDOFF.md §4), on a feature branch named `port/<package>`, `infra/<topic>` or `verify/<topic>`.

## Direction

RuGATK ports whole GATK commands to Rust. GATK-owned logic runs in Rust. HTSJDK, Picard, Barclay, Commons Math and the other third-party libraries keep running in the pinned GATK 4.7.0.0 JVM. Rust reaches them through a few batched in-process services, not per-field JNI calls. [BOUNDARY.md](BOUNDARY.md) describes the boundary. [CONTRACT.md](CONTRACT.md) defines what counts as equivalent to stock GATK. [PORTING.md](PORTING.md) gives the conventions and known traps.

The earlier per-method JNI ports and bytecode overlays are frozen under `legacy/`. They run only on explicit opt-in. A command runs natively only when a `routing/<Tool>.toml` marks it `verified`. Verification requires byte-identical outputs, stdout and exit status against the stock release, independent review, and a recorded commit and report hash.

## Current state

- **Launcher.** With `RUGATK_BACKEND` unset, `stock` or `upstream`, the launcher produces exactly the command of the official release launcher. The earlier launcher silently routed several tools to experimental code.
- **Repository layout.** The layout is in place: the `rugatk-core` crate (no JNI), the `crates/boundary-jni` skeleton, the boot jar build and generated `--add-opens` flags. The module tree and tool registry are generated, so a new port file needs no shared edits.
- **Commands verified natively:** none yet. Legacy files with any Rust counterpart: 239 of 1,588 upstream production files. Most of those are partial, JNI-bound hybrids.
- **Boundary core:** in progress (commit 1e59197). It is built and 16 unit tests pass; the gate run, interface freeze and review are still to do.
- **Clean-room JDK crates** (java.lang values; java.util HashMap order and Random) are verified against the JVM and wait in `staging/` for integration.

The detailed handoff for the next contributors is [HANDOFF.md](HANDOFF.md).

## Next work packages

1. **Boundary core.** Boot entry, transport, exception tokens, ordered effect log, argument parsing through stock Barclay, strict `rust` mode with a provenance record. The interface is then frozen.
2. **First whole command:** `tools/DumpTabixIndex`.
3. **Services** for reads (B2), features and variants (B3), vectorised functions such as Commons Math and JDK math (B4), and reference and byte streams (B5).
4. **Clean-room Java value semantics:** number and string handling, HashMap iteration order and `java.util.Random`. They are written from the Java SE specification and black-box tests only, never from OpenJDK source.
5. **Utilities and engine,** then the first tools: read and variant counting, Concordance, reference tools, interval tools, read and VCF rewriting, SelectVariants.

## Rules for contributors

- **Correctness before speed.** Optimization starts only after a command is verified.
- **Keep upstream package paths and file names.** Preserve upstream behaviour, including its bugs.
- **Don't reuse legacy code without checking it.** It must first pass bit-exact checks against the original Java method. Don't copy its invented error messages.
- **Keep test data, verification harnesses and run reports out of this repository.**
