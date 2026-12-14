# RuGATK handoff for the next agents (14 December 2026)

RuGATK is an incremental Rust rewrite of Broad GATK 4.7.0.0 (upstream commit 0cde69e). The GitHub repo is BioCode-Commons/RuGATK. This copy lives on the `handoff/2026-12-14` branch. The maintainer's verification repo (`~/rugatk-verify` on the build host) holds the full copy, together with the tests, harness, oracle, data manifest and reports. Following the project's policy, that repo is never pushed to GitHub, so paths under `~/rugatk-verify` and `~/rugatk-work` refer to that host.

**Read this first, then in order:**
1. `plan/PLAN-v2-revisions.md`. This is authoritative: it holds the user's decisions, the boundary design, the package table and the lead decisions at the end.
2. `plan/PLAN-v1.md`. Its §1 assessment, §2.1 contract and §4 package details still apply wherever v2 doesn't override them.
3. In the code repo on `handoff/2026-12-14`: `docs/CONTRACT.md`, `docs/BOUNDARY.md`, `docs/PORTING.md`, `routing/README.md`.
4. `audit/summary.md` (R3) and `triage/summary.md` (R1).

## 1. Ground rules (user decisions, 2026-12-14)

- **Correctness first.** Observable behaviour must be identical to stock GATK 4.7.0.0 on Temurin 17.0.21.1+2 on w0:
  - output bytes, including BGZF and indexes;
  - stdout;
  - exit status;
  - stderr after the harness masks.

  Optimization starts only after commands are verified.
- **Whole-command ports.** The old per-method JNI hybrids and bytecode overlays are frozen under `legacy/`. They run only on explicit opt-in.
- **All third-party code stays in the pinned Java:** HTSJDK, Picard, Barclay, Commons Math, opencsv, log4j and GKL. Only GATK-owned logic moves to Rust, and it reaches the Java through batched in-process services, never per-field JNI.
- **Accessor kernel (approved).** Rust may re-express HTSJDK flag-bit tests, interval overlap on shipped coordinates and allele equality. Keep it under 300 lines and verify it against Java on every corpus record.
- **Clean-room JDK behaviour.** OpenJDK is GPL and RuGATK is Apache-2.0. Implement from the Javadoc, the JLS and black-box tests only. Never open OpenJDK source or `src.zip`. HTSJDK, Barclay and GATK source may be read.
- **Upstream bugs are preserved bug for bug.**
- **Commands that stay stock:** those whose output depends on identity hashes (FilterMutectCalls, the assembly graph), and the specific inputs listed in `audit/summary.md`.
- **GitHub:**
  - Push feature branches only. No PRs, and never push `main`.
  - The trunk was `integration/next`, which is now folded into `handoff/2026-12-14` (see §4). Only the lead merges into the trunk, after the gate and an Astra review, and then pushes.
- **Tests stay off GitHub.** Tests, the harness, the oracle, data, reports and reviews live in `~/rugatk-verify`, which has a pre-push hook that refuses. The `.gitignore` policy is unchanged.
- **Compute:**
  - w0 only (168 cores; use `-j 64` at most).
  - Another node may be used only after asking the user; the other nodes belong to other projects.
  - Never write into other projects' directories. The GRCh38 reference is borrowed read-only through a symlink.

## 2. Team roles (set by the user)

| Role | Model |
|---|---|
| Planning | Fable at max effort |
| Hardest porting (boundary, engine, reads/features services, SelectVariants, A1) | Opus 5.5 xhigh |
| Simpler porting | Opus 5.5 high |
| Command running, data, basic tasks | Sonnet |
| Code review after each major step | Codex GPT-6.3 Astra xhigh, run through the CLI (command below) |

Astra review command:
`codex exec -m gpt-6.3-astra -c model_reasoning_effort=xhigh -s read-only -C <worktree> -o ~/rugatk-verify/reviews/<pkg>-astra.md "<prompt>"`

The prompt names the diff (trunk..HEAD, e.g. `d6138a0..HEAD` until a trunk is recreated), the plan sections and what to check. Ask for findings ranked blocker, major, minor or nit, each with file:line and a failure scenario. Fix the findings before merging. See `reviews/p0.2-repo-layout-astra.md` for an example.

## 3. Environment

- `source ~/opt/rugatk-env.sh` sets:
  - Rust 1.100.1;
  - JAVA_HOME pointing at Temurin 17 in `~/opt/jdk-17`;
  - `GATK_LOCAL_JAR`, the pinned jar, sha256 `882e1807…1365`.
- PATH `java` is JDK 25, so always source the env file.
- There is no `python` binary; use `python3`.
- Official launcher: `~/opt/gatk-4.7.0.0/gatk`.
- Upstream source: `~/gatk-upstream` (shallow checkout at 0cde69e; tests and small resources are in `src/test`).
- Code repo: `~/RuGATK` (main clone).
  - Git identity is set in the repo config: wxEdward with the GitHub noreply address.
  - HTTPS push works through `gh auth setup-git`.
  - Local excludes are in `.git/info/exclude`: `/src/test` and `/tests`.
- Worktrees:
  - code: `~/rugatk-work/wt/<slug>`;
  - verify: `~/rugatk-work/vwt/<slug>`, a worktree of `~/rugatk-verify`;
  - test symlink: `wt/<slug>/src/test -> vwt/<slug>/rust-tests`.
- Run artifacts: `~/rugatk-work/runs`.
- Commit trailer:
  ```
  Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
  Claude-Session: https://claude.ai/code/session_01JQR6DXGCBWrtw6BYJsWaPh
  ```

## 4. Status

### Remote branches

Only two branches exist on GitHub. Everything from this session is on one of them.

| Branch | Head | State |
|---|---|---|
| `main` | 4bd13cc | The previous maintainer's baseline. Untouched |
| `handoff/2026-12-14` | this branch | **All of this session's work.** It contains the history of every branch the work used (since deleted): `infra/launcher-stock-default` (e695c21), `infra/repo-layout` (d6138a0), `integration/next` (122c1c9) and `port/s0a-boundary-core` (1e59197). It builds, S0a's 16 tests pass, and the stock-default launcher check passes. It has not been reviewed as a whole |

What is reviewed and what isn't:
- Up to d6138a0 (launcher fix plus repo layout), the work passed its gates and the Astra review.
- Later commits have no review yet: S0a, the `staging/` crates and the docs.

To continue:
- Recreate a trunk from the reviewed point: `git branch integration/next d6138a0`, plus 122c1c9 for docs/STATUS.md.
- Bring S0a, J1 and J2 in package by package, each after its gate and an Astra review.
- Or adopt this branch as the trunk once it has been reviewed.

The local tag `hybrid-final` (e695c21) marks the tree before the freeze. It was not pushed.

### Verify repo (`~/rugatk-verify`)

| Path | What it holds | State |
|---|---|---|
| `launcher/` | `check_stock_default.sh` | 28 commands pass |
| `layout/` | `check_layout.sh`, `check_core_generator.sh`, `check_add_opens.sh` | PASS |
| `difftest/` | Harness and the `vt` CLI (`vt doc`, `vt masks`, `vt run`, `vt aa`, `vt gate <slug>`) | Self-test: 15 stock-vs-stock cases pass; 23 of 23 negative controls fail as intended |
| `cases/<Tool>/*.toml` | Differential cases | 15 so far |
| `oracle/` | Java oracle for bit-exact method vectors, record dumps, harvest agent; `hooks/gate_vectors` plus a `<vwt>/oracle.toml` convention | Pilot: MannWhitneyU.calculateZ, 0 mismatches in 201,849 cases |
| `inventory/` | `inventory.py` (coverage), `boundary_manifest.py` (third-party methods, fields and indy sites per class), `scope.tsv` | 239/1,588 reproduced; native-verified count is 0 |
| `triage/` | R1 legacy triage (`triage.tsv`, `summary.md`, `vectors-rs`) | 69 a / 101 b / 42 c / 27 d. Vectors: 4.68M cases, 0 mismatches apart from NaN payloads |
| `audit/` | R3 static order and JVM-sensitivity audit (`audit.tsv`, `summary.md`) | No Phase 1 command blocked; 3 inputs stay stock |
| `reviews/` | Astra reviews | |
| `data/` | `manifest.tsv` and `STATUS.md` for `~/rugatk-data` | See §4.4 |
| `plan/` | v1, v2 revisions and the previous handoff | |

Not done:
- P0.7 and R2, the baselines of legacy routes. They are deprioritized; a spot check failed all 15 cases.
- The dynamic part of R3: a `-verbose:class` trace per command.

### 4.3 Work in progress

**S0a boundary core** (Opus xhigh). Wrapped up but NOT finished.
- Code: commit 1e59197 on `handoff/2026-12-14` (formerly branch `port/s0a-boundary-core`), on top of d6138a0.
- Verify worktree: `~/rugatk-work/vwt/s0a-boundary-core`, local head 0ac4b8b. **Read its STATUS.md first.** It holds the tests, 22 differential cases, gate.toml, oracle.toml (`none`), the updated launcher check, and the exact commands.

Built:
- Boot and Boundary in Java, and the JNI transport.
- Exception tokens (8 columns, including a stand-in flag).
- The effect log with replay.
- Handshake.
- Argument parsing through stock Barclay, plus a command scan.
- Stream and log capture.
- Record and replay of real runs without a JVM.
- Main and CommandLineProgram ports.
- The `RUGATK_BACKEND=rust` strict route with a provenance record.
- Stock Main is loaded first, so ConfigFactory's DEBUG output matches stock.
- Strict mode exits 69 when a stack trace would show frames stock never prints.
- Demo tool: FuncotatorDataSourceDownloader.

Results:
- Build and `clippy -D warnings` are clean.
- `cargo test`: 16/16, including an argument dump equal to an independent Java dump for 34 tools (2,913 fields).
- The stock-default launcher check passes.
- `vt run --require-provenance`: 22/22 cases, but that run predates the last commit, so rerun it.

Measured:
- 45 JNI round trips for a small run, about 0.77 s inside Java calls.
- Wall time about 1.7 s native vs 2.5 s stock.
- Hashing jars for provenance adds about 0.45 s.

Remaining:
1. Run `vt gate s0a-boundary-core` and commit its report. `cargo fmt --check` fails only on the frozen legacy crate (256 diffs that predate the move), so make the gate's rustfmt step skip `legacy/`.
2. Write FREEZE.md and update docs/BOUNDARY.md. Draft numbering:
   - service 0 runtime, 1 arguments, 2 reads, 3 features, 4 functions, 5 reference/bytes, 15 tests only;
   - family 0 ops 0–8 and effects 1–15;
   - family 1 ops 1–5 (op 5 = scan); parse reply section 26 = the active flag.
3. Measure the JNI calls again now that scan exists.
4. Optionally add `routing/FuncotatorDataSourceDownloader.toml`.
5. Astra review, then merge into the trunk.

Open questions for the lead:
- The route value for strict rejections (now "native" with exit kind "rejected").
- Whether registered but unverified tools should run under `rust` (they do today).
- Exit 69 for Rust-thrown stack traces.
- The RustThrowable class name showing in log4j output.
- Whether to cache jar hashes for provenance.

**J1 java.lang values.** Standalone crate `~/rugatk-work/staging/j1`, with sources copied to `staging/j1` on this branch, done (commit fd803b9).
- Covers JStr, Integer, Long, Short, Byte, Character, Double and Float parsing, the exact Math subset, `String.format` integer and string conversions, and JLS operators.
- Gate: 0 mismatches (about 3.8G integer checks, 10^9 parseDouble/parseFloat, 10^7 format strings, 442M string checks).
- Remaining:
  - copy it into `src/main/rust/java/lang/` on branch `port/j1-jre-values` from the trunk;
  - move `tests/` to the verify worktree;
  - run `vt gate`;
  - Astra review, then merge.
- Deferred: `Integer.decode`, the unsigned parse functions, `Character.getType` and `getNumericValue`.

**J2 java.util order and Random.** Standalone crate `~/rugatk-work/staging/j2`, with sources copied to `staging/j2` on this branch, done (commit a2e545c). Read its STATUS.md, `docs/HashMap-model.md` (rules R1–R19) and `docs/Random-model.md`.

Built:
- `java/lang/Object.rs`: JavaHash and JavaEq, plus WithHash<T> for GATK classes.
- `StrictMath.rs`: sqrt, and log as an fdlibm port.
- HashMap, HashSet, LinkedHashMap, LinkedHashSet, TreeMap.
- Random and Collections.shuffle.

Verified:
- HashMap gate: 1.08G ops, 0 unflagged mismatches. The treeify flag fires correctly, and replaying the OpLog on java.util.HashMap gave 0 differences in 650k replays.
- Random: 2×10^7 outputs per method, bit-identical.
- shuffle and StrictMath.log: bit-identical.

Untested: sequences longer than 10^5 ops on maps above 16,384 keys (the rerun command is in STATUS.md).

To do when integrating:
- Integrate the same way as J1, on `port/j2-jre-collections`.
- Implement JavaHash, JavaEq and JavaKeyEncode for J1's JStr.
- Add a clean-room PriorityQueue (R3: SelectVariants depends on its tie order).

**Lead decision pending:** StrictMath.log is a Rust port of fdlibm, the algorithm StrictMath specifies, and it is bit-exact. Recommendation: keep it, but only for upstream StrictMath call sites. Math.log stays a JVM vector call (B4), per v2.

**Data** in `~/rugatk-data` (about 48 GB). See `data/STATUS.md` and `data/manifest.tsv`.
- Done and verified:
  - d2: upstream LFS objects, sha256 equal to the pointers;
  - d3: 1000 Genomes low-coverage NA12878 with chr20 slices, and hs37d5;
  - d4: GIAB HG001 GRCh37 and GRCh38, and HG002 GRCh38 (HG002 has no published md5);
  - d6: Broad hg38 and somatic resources (dbsnp138 has only crc32c);
  - ref/grch38: a read-only symlink to a shared GRCh38 no-alt analysis set, with .fai and .dict;
  - third-party sources: htsjdk 5.0.0, barclay 5.0.0, picard 3.5.0, commons-math3 3.5, gkl 0.9.1.
- Partial: **D5**, the NA12878 30x CRAM from ENA (15.8 GB, md5 7b60651143aa1b18e807ced767886fd2).
  - A remote slice failed on an htsjdk .crai CRAMException, so it is a ranged download in 4 parts.
  - Stopped at about 10 of 15.8 GB; nothing from D5 is in the manifest yet. The resume commands are in `data/STATUS.md`. ENA runs at about 1–2 MB/s.
- The manifest (114 rows) is committed as f941d47. Finished dataset directories are read-only.

## 5. Next steps, in order

1. Finish S0a: interface freeze, gate, Astra review, merge into the recreated trunk.
2. In parallel, after the freeze:

   | Package | Tier | Scope |
   |---|---|---|
   | S0b DumpTabixIndex | Opus xhigh | First whole command; it uses only java.* (see `inventory/samples/DumpTabixIndex.boundary.txt`) |
   | B2 reads service | Opus xhigh | |
   | B3 features service | Opus xhigh | |
   | B4 function service | Opus high | |
   | B5 reference and bytes service | Opus high | |
   | J1 and J2 integration | Opus high | |

3. Then: U1–U4 (utils), E0–E3 (engine), A1 (handoff C, library only), and T1–T8 (31 commands). Package details are in v1 §4.3 and v2 §4.
   - Phase 1 minimum: 12 verified commands; the target is 31.
   - Reuse legacy class a/b code only after oracle vectors pass. Never reuse class c/d code or its invented error messages (`triage/summary.md`).
4. Each package is done when:
   - `vt gate <slug>` passes, including oracle vectors, the differential cases, batch sizes 1, 7, 4,096 and the default, and the identity-hash probe;
   - every third-party method in its boundary manifest is mapped;
   - the Astra review is clean;
   - the lead has merged it;
   - a `routing/<Tool>.toml` is marked `verified`, naming the commit and the report sha256.
5. Only after Phase 1 is signed off: optimization. Candidates are batch and column efficiency, parallel Rust compute between a Java decode thread and a Java write thread, and a JDK math twin behind a zero-mismatch gate.

## 6. Known traps (short list; details are in the audits and docs)

- **Start-up order:**
  - Utils' date formatter captures the locale before Locale.US is set.
  - ConfigFactory must inject `samjdk.*` before htsjdk Defaults is touched, or BAMs come out at compression level 5 instead of 2.
- **Order of collections:**
  - htsjdk FILTER is a HashSet, so ship its Java iteration order.
  - Concordance `--filter-analysis` is written in HashMap order.
  - PriorityQueue is not stable.
- **Lazy decoding:**
  - VCFEncoder writes raw genotype text while genotypes are lazy.
  - BAM writes the raw record block unless a setter, `equals` or `hashCode` forced a decode. Issue a touch wherever stock does this.
- **Exceptions:**
  - JDK helpful-NPE and AIOOBE messages can't be synthesized; raise them in Java or exclude them from the envelope.
  - After many throws, HotSpot omits the messages of hot exceptions in long stock runs.
- **Numbers:**
  - NaN payloads are unstable in the JVM itself; the oracle compares any NaN as equal unless the raw bits reach output.
  - Java's `(byte) 300.0` is 44; Rust's `as i8` gives 127.
- **Text:** Double/Float `toString` and `%f %e %g` are always formatted by the JVM, at the sink.
