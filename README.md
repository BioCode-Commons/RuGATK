# RuGATK

RuGATK is an incremental Rust port of [GATK 4.7.0.0](https://github.com/broadinstitute/gatk/tree/0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8). It ports GATK-owned logic one whole command at a time. A command runs natively only after its output is verified identical to stock GATK under the [equivalence contract](docs/CONTRACT.md). HTSJDK, Picard, Barclay, Commons Math and the JDK stay in the pinned Java release, and Rust reaches them through an [in-process boundary](docs/BOUNDARY.md). No command is native yet.

## Layout

| Path | Content |
|---|---|
| `src/main/rust` | Crate `rugatk-core`: ports at their upstream paths, without JNI ([porting conventions](docs/PORTING.md)) |
| `crates/boundary-jni` | The JNI side of the boundary; the native library the JVM loads |
| `integrations/boundary` | `Boot.java`, the Java service shims and the boot-jar build |
| `routing` | One file per verified command ([format](routing/README.md)) |
| `gatk` | The launcher |
| `legacy` | The earlier per-method JNI hybrid, frozen |

## Build

Use a Rust toolchain and JDK 17. Set `GATK_LOCAL_JAR` to the absolute path of the official local jar from the [GATK 4.7.0.0 release](https://github.com/broadinstitute/gatk/releases/tag/4.7.0.0).

```sh
cargo build --release --locked
python3 integrations/boundary/build.py --gatk-jar "$GATK_LOCAL_JAR"   # writes target/boundary
```

`python3 gatk` runs stock GATK when `RUGATK_BACKEND` is unset, `stock` or `upstream`. The launcher is run through `python3` because its first line names `python`, which the reference environment does not provide.

## Legacy hybrid (frozen, opt-in)

`legacy/` holds the earlier hybrid: Rust commands that call HTSJDK through JNI, and bytecode overlays that run Rust methods inside stock GATK. It is frozen and unverified. It runs only when selected with `RUGATK_BACKEND=rust`, `annotations` or `bqsr`; until the native boundary is wired into the launcher, `rust` runs the legacy `gatk-rs`. See [legacy/README.md](legacy/README.md).

```sh
cargo build --release --locked -p gatk-rs
legacy/scripts/build_htsjdk_bridge.sh "$GATK_LOCAL_JAR"
RUGATK_BACKEND=rust python3 gatk CountReads -I reads.bam
```
