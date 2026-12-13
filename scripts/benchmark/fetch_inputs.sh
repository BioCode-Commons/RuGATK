#!/usr/bin/env bash
# Prepare the three real-data inputs consumed by scripts/benchmark/cli.py.
# Usage: fetch_inputs.sh DATA_DIRECTORY
# The recorded run used samtools/HTSlib 1.22.1 with HTTPS support on Sphere.
set -euo pipefail

dest=${1:?usage: fetch_inputs.sh DATA_DIRECTORY}
mkdir -p -- "$dest"
cd -- "$dest"
stage=$(mktemp -d "./.benchmark-inputs.XXXXXXXX")
trap 'rm -rf -- "$stage"' EXIT

bam=https://1000genomes.s3.amazonaws.com/phase3/data/NA12878/alignment/NA12878.mapped.ILLUMINA.bwa.CEU.low_coverage.20121211.bam
vcf=https://giab.s3.amazonaws.com/release/NA12878_HG001/NISTv4.2.1/GRCh37/HG001_GRCh37_1_22_v4.2.1_benchmark.vcf.gz

check_sha256() {
    printf '%s  %s\n' "$1" "$2" | sha256sum --check --status
}

fetch() {
    local url=$1 file=$2 checksum=$3
    if [[ -f "$file" ]] && check_sha256 "$checksum" "$file"; then
        return
    fi
    curl --fail --silent --show-error --location --retry 3 "$url" -o "$stage/$file"
    if ! check_sha256 "$checksum" "$stage/$file"; then
        echo "SHA-256 mismatch for $url" >&2
        return 1
    fi
    mv -f -- "$stage/$file" "$file"
}

fetch "$bam.bai" source.bai 5edc42f5dc31f1cfaf1aa628e32f7de2e4f34b64f4b8083528f40fd18d518b07
fetch "$vcf" source.vcf.gz 1b4817526dcc249dd8e3aff48500ec8220bc865ba3743e62ba5468deda12fc61
fetch "$vcf.tbi" source.vcf.gz.tbi 72a5a4ca596c33899553a2ae373b90ce9304fb0c7f5505f5811704c68072232e

# Regions use samtools' 1-based, inclusive coordinates; preserve both endpoints
# from the benchmark. The remote BAM is read using HTTP range requests.
samtools view --no-PG -b -o "$stage/NA12878.10Mb.bam" -X "$bam" source.bai 20:10000001-20000000
samtools view --no-PG -b -o "$stage/NA12878.100kb.bam" -X "$bam" source.bai 20:10000000-10100000
tabix -h source.vcf.gz 20 > "$stage/HG001.chr20.vcf"

samtools quickcheck "$stage/NA12878.10Mb.bam" "$stage/NA12878.100kb.bam"
check_count() {
    if [[ "$2" != "$3" ]]; then
        echo "Record count mismatch for $1: expected $3, found $2" >&2
        return 1
    fi
}
check_count NA12878.10Mb.bam "$(samtools view -c "$stage/NA12878.10Mb.bam")" 576085
check_count NA12878.100kb.bam "$(samtools view -c "$stage/NA12878.100kb.bam")" 5818
check_count HG001.chr20.vcf "$(awk '!/^#/ {n++} END {print n+0}' "$stage/HG001.chr20.vcf")" 82640

# Match the exact bytes timed on Sphere. For the two compressed BAMs this
# includes BGZF output from the samtools/HTSlib 1.22.1 build.
(
    cd -- "$stage"
    sha256sum --check <<'SHA256'
ba93931693a9a65d03199d75d4378c7bab88a612d5a08ad1e70db38b1269c078  NA12878.10Mb.bam
c28c5b22b2af618d773319d22cf9802fd91e5b54b6bad9b6e316fddace38d67c  NA12878.100kb.bam
c7840abcc9dbf3aa9edc3d27fa4907dcb226c41ac09596a4fdc89cfcbc41c002  HG001.chr20.vcf
SHA256
)

for file in NA12878.10Mb.bam NA12878.100kb.bam HG001.chr20.vcf; do
    mv -f -- "$stage/$file" "$file"
done
sha256sum NA12878.10Mb.bam NA12878.100kb.bam HG001.chr20.vcf
