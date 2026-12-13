#[path = "ReadTestSupport.rs"]
mod support;

#[test]
#[ignore = "requires real NA12878 alignments, reference FASTA, GATK_JAR and samtools"]
fn compare_released_gatk_on_na12878() {
    support::compare("GetSampleName");
}
