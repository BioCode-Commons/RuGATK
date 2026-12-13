# Equivalence criteria

The oracle is the official GATK 4.7.0.0 local jar, SHA-256 `882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365`. The native binary and the oracle run on the same Sphere worker with the same inputs. Integer counts, table contents, FASTA, sequence indices, sequence dictionaries, CIGARs, offsets and alignment scores require exact equality. PairHMM uses IEEE 754 binary64 raw bits, including the sign of zero. These experiments establish observations on the listed inputs. Formal proofs and whole-program equivalence are open.

## Results on Sphere

The Sphere w0 and w2 verification runs cover eight partial command ports and the library comparisons below. Each comparison uses the official jar on the same worker as the Rust executable. For read decoding, the completed w0 rerun used the RGR2 bridge, which obtains the optional FASTA index and sequence dictionary through the original HTSJDK. The two data sources were each read in four encodings.

| Read input | SAM | BAM | CRAM 2.1 | CRAM 3.0 |
| --- | ---: | ---: | ---: | ---: |
| NA12878 whole-genome alignment | 5,818 | 5,818 | 5,818 | 5,818 |
| NA12878 STAR RNA-seq alignment | 8,909 | 8,909 | 8,909 | 8,909 |

Both I/O modes matched the independent HTSJDK reader on **58,908 ordered records per mode** across those eight files. The default mode uses HTSJDK 5.0.0 and checks that its Java-to-Rust transport preserves the values used by Rust. The alternative uses noodles for SAM/BAM and samtools/HTSlib followed by noodles for CRAM. The oracle opens each file independently and evaluates the upstream GATK `WellformedReadFilter` for each record. [Java oracle](../src/test/java/org/broadinstitute/hellbender/engine/ReadRecordOracle.java) · [Rust comparison](../src/test/rust/org/broadinstitute/hellbender/engine/ReadsPathDataSourceUnitTest.rs)

The record comparison checks the following values.

- Header order, names, lengths and attributes of sequence dictionary entries (`@SQ`), plus read-group IDs, order and attributes (`@RG`).
- Record order through end of file, read name, flags, reference ID/name, alignment start, MAPQ, mate reference ID/name, mate start, insert size and every CIGAR operation.
- Sequence bytes, raw Phred quality bytes including their lengths, all observed auxiliary tags including `RG`, and the filter decision on every record. Integer tags use the logical integer exposed by HTSJDK. Array comparisons preserve element width and signedness, and floating tags use raw binary32 bits.

The scope is these records in these four encodings. Other header sections, representations absent from the samples, malformed or truncated files, writer round trips, and arbitrary combinations of read groups and sequence dictionaries remain outside this comparison.

### Command outputs

Both I/O modes passed the eight command integration suites on the observed inputs. Alignment command tests compare stdout and output-file bytes against the upstream command. FASTA tests compare the emitted FASTA, `.fai` and `.dict` bytes. The interval and option combinations below describe the tested surface.

| Commands | Exercised cases |
| --- | --- |
| CountReads, CountBases, FlagStat | SAM, BAM, CRAM 2.1 and 3.0 for WGS, the separate RNA BAM, default and disabled read filters, and two matching-dictionary inputs supplied via repeated `-I`. FlagStat compares the full formatted summary. |
| GetSampleName | The same single-input WGS encodings and the RNA BAM, with default and URL-encoding modes. |
| CountVariants | GIAB and Phase 3 site counts, plain and BGZF VCF, overlapping intervals within a deletion, and unions of disjoint positions. |
| VariantsToTable | Default table, site and genotype field selection, filtered sites, multiallelic splitting, molten output and an overlapping deletion. A separate failure-path check verifies that a missing requested field preserves an existing table. |
| FastaReferenceMaker | Selected GRCh37 intervals, overlapping and adjacent intervals, a single base, and explicit line widths. |
| FastaAlternateReferenceMaker | GIAB variants applied to the GRCh37 interval, sample IUPAC, SNP masking with both precedence settings, and intervals beginning inside or ending at the anchor of an observed deletion. |

In a separate w2 test, an unindexed copy of the observed HG001 VCF was used first as the primary input and then as the SNP mask paired with an indexed primary input. Upstream and both Rust I/O modes rejected each invocation and identified the VCF and `IndexFeatureFile` in the diagnostic. RuGATK checks for the index before traversal. GATK can defer this error until the first query against the affected feature source. The test compares the rejection and remedy on this interval. Full error streams, precise failure timing and partially written files are outside its scope.

### Alignment kernels and genotype indexing

Of the 5,818 WGS records, 5,795 were mapped primary unspliced alignments with usable sequence, qualities and a complete reference window. They included 2,904 reverse-strand reads and 1,845 reads whose sequence differed from the reference window. The reads lacked BI and BD tags, so the oracle used upstream defaults for insertion and deletion qualities and the standard gap continuation penalty of 10.

| Library check | Sphere result |
| --- | --- |
| Smith–Waterman | All **92,720** CIGAR, signed offset and score triples matched across four scoring presets and four overhang strategies per read. |
| Rust Log10PairHMM with JDK math | All **23,180** binary64 likelihoods matched bit for bit using the JDK elementary math functions via JNI, in EXACT and ORIGINAL modes with tristate correction on and off. |
| Rust Log10PairHMM without the JVM | **Three of 23,180** likelihoods failed the same bitwise test. Each differed by one ULP. There was one mismatch each for EXACT with tristate on, EXACT with tristate off, and ORIGINAL with tristate on. |
| GenotypeAlleleCounts and GenotypeIndexCalculator | **218** observed GT calls and **27** observed PL entries matched the original genotype enumeration and indexing methods on w2. The tested calls were diploid and included biallelic and triallelic sites. The checks cover genotype rank, allele multiplicities, index and log10 combination count, including raw binary64 comparisons for floating results. |

The PL checks use indices present in the two source call sets. They verify genotype ordering and indexing. The pipeline that produced those source likelihoods is outside this check.

### HaplotypeCaller with Rust Smith–Waterman

On w0 the stock caller and the same GATK release with Rust replacing its scalar Smith–Waterman aligner ran on the indexed NA12878 DNA BAM, hs37d5 and interval `20:10000000-10100000`. The rest of HaplotypeCaller ran upstream. Both used `--smith-waterman JAVA`, one native PairHMM thread, and disabled the VCF command-line provenance header and output index. Each row compares the complete uncompressed file, including the other headers.

| Output | Records | Bytes | SHA-256 of both files | Rust alignments |
| --- | ---: | ---: | --- | ---: |
| VCF | 168 | 38,405 | `72680525755565372685290a822d1e28dc4b7997cf1cc0e06bbcb254d4c23c52` | 1,307 |
| gVCF | 10,510 | 885,984 | `2d2b575f87e9d418aff4f9469939a7031a8bf734f48f57d95add2476395c6fcb` | 1,307 |

The Rust implementation reported 1,279 SOFTCLIP and 28 LEADING_INDEL alignments in each caller run. IGNORE and INDEL had zero invocations in this interval. Reproduction requires a BAM index (`samtools index NA12878.bam`), the matching FASTA index and sequence dictionary. [Hybrid build and verification](../integrations/smithwaterman-jni/README.md)

## Data

- [1000 Genomes Phase 3 NA12878 aligned reads](https://1000genomes.s3.amazonaws.com/phase3/data/NA12878/alignment/NA12878.mapped.ILLUMINA.bwa.CEU.low_coverage.20121211.bam). The primary comparison uses GRCh37 interval `20:10000000-10100000` with inclusive endpoints. It contains 5,818 records. BAM SHA-256 is `c28c5b22b2af618d773319d22cf9802fd91e5b54b6bad9b6e316fddace38d67c`.
- [GIAB HG001 GRCh37 v4.2.1](https://giab.s3.amazonaws.com/release/NA12878_HG001/NISTv4.2.1/GRCh37/HG001_GRCh37_1_22_v4.2.1_benchmark.vcf.gz). The same interval contains 209 observed records. Extracted VCF SHA-256 is `0de5c71053eb3e6c15ec06dd811950a831980d70f823c435dfa508514bbddb48`.
- [GRCh37 plus decoys reference](https://1000genomes.s3.amazonaws.com/technical/reference/phase2_reference_assembly_sequence/README_human_reference_20110707). The uncompressed `hs37d5` FASTA SHA-256 is `65add55817fc9a5de8221caf36e84bf8670f94bef9cff7889093692b271a765d`. Re-encoded CRAM files include the local reference URI in their header.
- [NA12878 RNA-seq BAM from the pinned upstream repository](https://github.com/broadinstitute/gatk/blob/4.7.0.0/src/test/resources/large/NA12878.RNAseq.bam). Its read groups and STAR program header identify NA12878 RNA-seq. This is a separate observed dataset containing spliced alignments. Its BAM SHA-256 is `0507bbbe367c26e328e6ec733b90acd1e240c54470b9d3dbf8b1d2ba63141e14`.
- The small bundled 1000 Genomes Phase 3 VCF preserves the upstream resource path. Its header records the input call set, selected samples and extraction interval. The BGZF file is a re-encoding of the same observations.

## Reproduce on Sphere

Use a Rust toolchain, JDK 17 including javac and jar, Python 3.11+, curl, and HTTPS-enabled samtools/HTSlib 1.22.1 with tabix. The following commands assume absolute paths for both environment variables.

```bash
export GATK_LOCAL_JAR=/path/to/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar
export RUGATK_READ_TEST_DIR=/path/to/observed-data
scripts/verification/fetch_real_data.sh "$RUGATK_READ_TEST_DIR"
export RUGATK_RNA_BAM="$RUGATK_READ_TEST_DIR/NA12878.RNAseq.bam"
RUGATK_IO=htsjdk scripts/verification/check_commands.sh
RUGATK_IO=alternative scripts/verification/check_commands.sh
python3 scripts/verify_read_kernels.py --release --pairhmm-math jdk \
  --reads "$RUGATK_READ_TEST_DIR/NA12878.bam" \
  --reference "$RUGATK_READ_TEST_DIR/reference.fasta" \
  --gatk-jar "$GATK_LOCAL_JAR" --limit 5818
```

Using `--pairhmm-math both` repeats both PairHMM modes and returns a failure when either math implementation differs by even one bit.

[Source mapping](source-map.tsv) ties the implemented Rust sources to upstream package paths and Git blobs. [Command inventory](tools.tsv) tracks all 312 commands exposed by the upstream launcher. A partial entry covers selected arguments and input formats. [Dependency inventory and boundaries](DEPENDENCIES.md) describes the external components.
