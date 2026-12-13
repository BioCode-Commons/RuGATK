# Using Rust Smith–Waterman in HaplotypeCaller

The optional shim targets GATK 4.7.0.0 and Java 17. Both the build and verification scripts require the upstream local jar with SHA-256 `882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365`. With the shim first on the classpath, `--smith-waterman JAVA` selects the Rust implementation. JNI transfers the two sequences, scoring parameters and overhang strategy to `gatk_rs::smith_waterman::align` and returns its signed alignment offset and CIGAR to HTSJDK. Haplotype assembly, PairHMM, genotyping and file handling use the original GATK jar.

Build on the machine that will run the caller. Set `GATK_JAR` to the upstream local jar and `PLUGIN` to an absolute output directory. The following invocation targets Linux.

```sh
python3 integrations/smithwaterman-jni/build.py --gatk-jar "$GATK_JAR" --out "$PLUGIN"
java -Dgatk.rs.sw.library="$PLUGIN/libgatk_sw_jni.so" -Dgatk.rs.sw.counts=true \
  -cp "$PLUGIN/gatk-rust-sw.jar:$GATK_JAR" org.broadinstitute.hellbender.Main \
  HaplotypeCaller --smith-waterman JAVA -R "$REFERENCE" -I "$BAM" -L "$INTERVAL" -O calls.vcf
```

The optional count property reports successful native alignments by overhang strategy when GATK closes its aligner. To compare complete VCF and gVCF files against stock GATK, run `verify.py` with the built plugin, indexed BAM, matching indexed FASTA and an interval containing variants. Both runs omit the command-line provenance header and use one native PairHMM thread. The comparison requires identical file digests, nonempty output records and a positive Rust invocation count in each mode.

```sh
python3 integrations/smithwaterman-jni/verify.py \
  --gatk-jar "$GATK_JAR" --plugin-dir "$PLUGIN" \
  --reads "$BAM" --reference "$REFERENCE" --interval "$INTERVAL" \
  --output "$PWD/hybrid-results"
```

Each verification writes a fresh directory with both callers' outputs and logs. The published Sphere comparison used the observed NA12878 DNA alignment and `20:10000000-10100000`. [Exact VCF and gVCF comparison](../../verification/README.md#haplotypecaller-with-rust-smithwaterman)
