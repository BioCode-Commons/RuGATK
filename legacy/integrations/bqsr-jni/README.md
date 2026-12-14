# BQSR command integration

Build the private hybrid backend with Rust, Python 3 and the official GATK 4.7.0.0 local JAR. Use JDK 17 to run it. The installer copies the JAR supplied with `--gatk-jar`, verifies that copy against its release SHA-256 and installs it as a read-only file beside the overlay. Both commands load this installed copy. You can move the installation as a directory or remove the build input afterward. Rerun the installer to upgrade a previous symlink-based installation.

```sh
export RUGATK_BQSR_DIR=/absolute/path/to/bqsr-backend
python3 legacy/integrations/bqsr-jni/build.py --gatk-jar /path/to/gatk-package-4.7.0.0-local.jar --out "$RUGATK_BQSR_DIR"
RUGATK_BACKEND=bqsr python3 gatk BaseRecalibrator -I sample.bam -R reference.fa --known-sites known.vcf.gz -O sample.table
RUGATK_BACKEND=bqsr python3 gatk ApplyBQSR -I sample.bam -R reference.fa --bqsr-recal-file sample.table -O recalibrated.bam
```

The original launcher uses `GATK_LOCAL_JAR` for the upstream backend. Select `RUGATK_BQSR_DIR` to choose a BQSR installation. Options such as `--java-options` and `--dry-run` pass through the launcher as usual. Global discovery options, including `--version` and `--list`, report the underlying GATK release and its tool catalog.

The overlay retains the original class names, walker discovery, CLI parameters and release manifest attributes. The launcher passes the overlay to `java -jar`. Its manifest adds the official JAR to the class path so the JDK applies the release module-opening policy.

Rust controls BaseRecalibrator startup, default filter selection, per-read invocation and final report order. It computes the standard read-group, quality, context and cycle keys for ordinary HTSJDK-backed reads. A bulk copy updates the same Java rows held by the original length-keyed cache. Rust traverses those keys in offset, event and covariate order and returns ordered table updates. The original table implementation applies those updates to its existing RecalDatum objects. Nonstandard read classes, changed row shapes and exceptional covariate inputs use the original method body.

ApplyBQSR uses the same Rust covariate calculation. Rust combines the read-group, quality and special-covariate posterior scores and performs the final integer rounding and bounding. Empirical-quality cache misses call the original GATK calculation. The GATK JAR supplies traversal, clipping, BAQ, report generation, quantization and other remaining Java code, together with its original HTSJDK and Picard dependencies.

The two commands run with `RUGATK_BACKEND=bqsr`. The independent `gatk-rs --list` covers the tools available through the Rust backend.
