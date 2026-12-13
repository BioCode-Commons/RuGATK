# gatk-rs

A Rust port in progress, based on [GATK 4.7.0.0](https://github.com/broadinstitute/gatk/releases/tag/4.7.0.0), commit [0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8](https://github.com/broadinstitute/gatk/tree/0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8). The project is independent of the Broad Institute.

Rust sources follow the upstream package and class paths, with `src/main/java` mapped to `src/main/rust`. Ported tests follow the same convention under `src/test`. Shared test data keep their upstream paths. The Python launcher at the repository root comes from the same release.

Development proceeds in batches. Individual test comparisons establish agreement only for the inputs, configurations and outputs they cover. Whole-toolkit equivalence and formal verification are open.
