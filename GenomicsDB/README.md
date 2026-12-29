# GenomicsDB

This Rust crate implements the local storage subset used by
RuGATK. The source layout follows GenomicsDB 1.5.5 at `addd795b` and its
TileDB dependency at `86e72457`.

- `src/main/rust/genomicsdb/variant_storage_manager.rs` opens one local
  sparse array and can rebuild a fragment from decoded fields.
- `src/main/rust/genomicsdb/array_metadata.rs` and `variant_array_schema.rs`
  create workspace markers, array bounds and sparse schemas.
- `src/main/rust/loader/vcf2tiledb.rs` merges single-sample VCF streams and
  writes a new fragment. The caller checks the merged germline field layout
  and supplies the dictionary and sample order.
- `src/main/rust/vcf/` converts the supported INFO and FORMAT fields.
  Simple diploid 0/0 reference blocks use inline storage. Other supported
  records use the general field encoder.
- `src/main/rust/loader/load_operators.rs` orders decoded cells and emits
  reverse END records, including truncated overlaps in the same sample.
- `dependencies/TileDB/core/src/` contains the array schema, tile codecs,
  fragment index, reader and writer.
- `src/main/rust/genomicsdb/query_variants.rs` scans overlapping cells,
  carries active sample calls across tiles and splits gVCF ranges.
- `src/main/rust/query_operations/` combines alleles, remaps genotypes
  and produces VCF text or uncompressed BCF 2.1 records.

## Build and run

From the RuGATK repository root, build the command line and local workers
with the default `standalone` feature. The Rust storage and query code
runs without a JVM or the C++ GenomicsDB and TileDB libraries.

```sh
cargo build --locked --release --bins --lib
./target/release/gatk GenomicsDBImport --help
./target/release/gatk GenotypeGVCFs --help
```

See the [RuGATK build instructions](../README.md#build-and-run) for
prerequisites and installation. To build only the storage libraries,
run the following command from the same repository root. All three
packages share the root `Cargo.lock` and target directory.

```sh
cargo build --locked --release -p rugatk-genomicsdb -p rugatk-tiledb
```

## Supported workspaces

`GenomicsDBImport` uses this crate for new local Linux workspaces.
It supports interval partitions, sample batching and
selected germline field layouts. The caller writes the merged header, VID
map and callset map. Each nonempty batch contributes a fragment to its
partition. Supported allele-specific fields include histogram annotations.
To export intervals from a local workspace, use `GenomicsDBImport` with
`--genomicsdb-update-workspace-path` and `--output-interval-list-to-file`
together. This operation is read-only. Updating an existing workspace
remains unsupported.

`GenotypeGVCFs` expects contig partitions, a complete GATK header,
the germline VID mapping, contiguous sample rows and a plain indexed
FASTA. It does not implement arbitrary VID mappings, compressed FASTA,
incremental workspaces or cloud storage. Multiple distinct IDs at a
locus and ambiguous signed-zero medians can return unsupported errors.

## Compression

The default RuGATK build enables both `fast-deflate` and `fast-inflate`.
For new imports, `fast-deflate` uses the same libdeflater release as RuHTSJDK
for selected columns. Fragments smaller than one full tile keep the
original zlib levels on every stream. The `fast-inflate` option reuses a decoder for each
column and checks both consumed and produced lengths for each tile.
The storage-only command above leaves both features off and uses
the original zlib compression settings. Rewrites retain the settings
recorded in the source schema.

Both modes write independent zlib members. Compressed bytes and physical
offsets can differ. Compare decoded fields, logical index contents and
downstream genotypes. Size depends on the input, so compare complete
workspaces when evaluating compression. For comparisons requiring the
pinned zlib settings, build the storage crates without `fast-deflate`.
