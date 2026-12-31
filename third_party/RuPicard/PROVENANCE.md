# Native RuPicard source snapshot

Upstream: https://github.com/BioCode-Commons/RuPicard
Base revision: d25f29fd82c492f09a0d154c47cb438384d418b7

This source snapshot contains the Cargo workspace and its Rust libraries. The old Java launcher, JVM/JAR pins, Java process verification, and legacy route executable were removed for the native RuGATK distribution. Shared repository path discovery remains in `crates/rupicard/src/paths.rs`. The Rust JDK-compatible library is retained. It does not require a JDK or JVM.

The upstream build/bootstrap scripts and oracle configurations are not part of this snapshot. Official Java GATK is used only by external differential tests. Third-party notices and source licenses remain with their libraries.


## Current upstream source integration

This C19-based candidate adopts the native production Rust sources from RuPicard
`8dccd9b704d9469a63f36fe22609107725d3767b` and pins all active RuHTSJDK manifests and locks to
`d503df096ea1d17891faf7327d144603645556a0`. The baseline snapshot matched all 710 vendored Rust files at that revision.
The current snapshot also exposes the shared native GATK argument validator in
`crates/rupicard/src/cli.rs` so callers can validate options without running a tool. The historical foundation above describes deliberate
Java launcher and distribution removals; upstream repository assets are not
mirrored wholesale.

The integrated RuPicard revision fixes Issues 5 (CleanSam null-log lifecycle),
6 (SortSam failure output), and 7 (ReorderSam integer diagnostics). Fresh
BuildBamIndex GATK null-verbosity and ReplaceSamHeader asynchronous failure-output
differences remain separate follow-up issues. This source integration does not
claim complete functionality or eight-node acceptance. Prior C19 and HC v13
results remain bound to their original source and dependency pins.
