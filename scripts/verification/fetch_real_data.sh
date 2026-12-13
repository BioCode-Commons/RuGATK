#!/usr/bin/env bash
# NA12878 (GIAB HG001), GRCh37. Requires samtools with HTTPS support and tabix.
# Usage: fetch_real_data.sh DEST [REGION]. Allow 6 GB of scratch space.
set -euo pipefail
dest=${1:?supply a directory for reference, indices and region outputs}
region=${2:-20:10000000-10100000}
mkdir -p "$dest"
cd "$dest"
bam=https://1000genomes.s3.amazonaws.com/phase3/data/NA12878/alignment/NA12878.mapped.ILLUMINA.bwa.CEU.low_coverage.20121211.bam
ref=https://1000genomes.s3.amazonaws.com/technical/reference/phase2_reference_assembly_sequence/hs37d5.fa.gz
vcf=https://giab.s3.amazonaws.com/release/NA12878_HG001/NISTv4.2.1/GRCh37/HG001_GRCh37_1_22_v4.2.1_benchmark.vcf.gz
get() {
    if [[ ! -s "$2" ]]; then
        curl --fail --location --silent --show-error --retry 3 "$1" -o "$2.part"
        mv "$2.part" "$2"
    fi
}
get "$bam.bai" source.bai
samtools view --no-PG -b -o NA12878.bam.part -X "$bam" source.bai "$region"
mv NA12878.bam.part NA12878.bam
samtools quickcheck NA12878.bam
samtools index NA12878.bam
samtools view --no-PG -h -o NA12878.sam NA12878.bam
get "$vcf" benchmark.vcf.gz
get "$vcf.tbi" benchmark.vcf.gz.tbi
tabix -h benchmark.vcf.gz "$region" > HG001.vcf.part
mv HG001.vcf.part HG001.vcf
if [[ ! -s reference.fasta ]]; then
    get "$ref" hs37d5.fa.gz
    # The official razip file has an index after the gzip member (see the
    # publisher's README_human_reference_20110707). Verify the member layout.
    gzip_status=0
    gzip -dc hs37d5.fa.gz > reference.fasta.part || gzip_status=$?
    [[ $gzip_status == 0 || $gzip_status == 2 ]]
    get "$ref.fai" source.fai
    samtools faidx reference.fasta.part
    cmp source.fai reference.fasta.part.fai
    mv reference.fasta.part reference.fasta
fi
echo '65add55817fc9a5de8221caf36e84bf8670f94bef9cff7889093692b271a765d  reference.fasta' | sha256sum -c -
samtools faidx reference.fasta
samtools dict -u "$ref" -o reference.dict reference.fasta
samtools view --no-PG -C -T reference.fasta --output-fmt-option version=3.0 -o NA12878.cram NA12878.bam
samtools view --no-PG -C -T reference.fasta --output-fmt-option version=2.1 -o NA12878.v21.cram NA12878.bam
samtools view -c NA12878.bam
awk '!/^#/ { n++ } END { print n+0 }' HG001.vcf

# Upstream's STAR RNA-seq alignment of NA12878 includes naturally spliced reads.
rna=https://media.githubusercontent.com/media/broadinstitute/gatk/4.7.0.0/src/test/resources/large/NA12878.RNAseq.bam
get "$rna" NA12878.RNAseq.bam
echo '0507bbbe367c26e328e6ec733b90acd1e240c54470b9d3dbf8b1d2ba63141e14  NA12878.RNAseq.bam' | sha256sum -c -
samtools view --no-PG -h -o NA12878.RNAseq.sam NA12878.RNAseq.bam
samtools view --no-PG -C -T reference.fasta --output-fmt-option version=3.0 -o NA12878.RNAseq.cram NA12878.RNAseq.bam
samtools view --no-PG -C -T reference.fasta --output-fmt-option version=2.1 -o NA12878.RNAseq.v21.cram NA12878.RNAseq.bam
