# Using Rust Smith–Waterman in HaplotypeCaller

The optional shim targets GATK 4.7.0.0 and Java 17. The build script requires the upstream local jar with SHA-256 `882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365`. With the shim first on the classpath, `--smith-waterman JAVA` selects the Rust implementation. JNI transfers the two sequences, scoring parameters and overhang strategy to `gatk_rs::smith_waterman::align` and returns its signed alignment offset and CIGAR to HTSJDK. Haplotype assembly, PairHMM, genotyping and file handling use the original GATK jar.

Build on the machine that will run the caller. Set `GATK_JAR` to the upstream local jar and `PLUGIN` to an absolute output directory. The following invocation targets Linux.

```sh
python3 legacy/integrations/smithwaterman-jni/build.py --gatk-jar "$GATK_JAR" --out "$PLUGIN"
java -Dgatk.rs.sw.library="$PLUGIN/libgatk_sw_jni.so" -Dgatk.rs.sw.counts=true \
  -cp "$PLUGIN/gatk-rust-sw.jar:$GATK_JAR" org.broadinstitute.hellbender.Main \
  HaplotypeCaller --smith-waterman JAVA -R "$REFERENCE" -I "$BAM" -L "$INTERVAL" -O calls.vcf
```

The optional count property reports successful native alignments by overhang strategy when GATK closes its aligner.
