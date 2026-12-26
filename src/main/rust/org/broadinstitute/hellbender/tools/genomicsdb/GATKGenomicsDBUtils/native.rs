//! Native GATKGenomicsDBUtils.createExportConfiguration and local GenomicsDB
//! partition queries. The Rust operator performs the variant merge.
#![allow(non_snake_case)]

use crate::{
    genomicsdb_constants as names, genomicsdb_options::GenomicsDBOptions,
    genomicsdb_query_stream::GenomicsDBQueryStream, simple_interval::SimpleInterval,
};
use ruhtsjdk::htsjdk::variant::vcf::{VCFIterator, VCFIteratorBuilder};
use std::{fs, io, path::Path};

use rugatk_genomicsdb::genomicsdb::query_variants::ExportConfiguration;

fn utf8(path: &Path) -> io::Result<&str> {
    path.to_str()
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "non-UTF-8 path"))
}

/// Pass typed export options directly to the local Rust query processor.
pub fn createExportConfiguration(
    workspace: &Path,
    array_name: &str,
    options: GenomicsDBOptions<'_>,
) -> io::Result<ExportConfiguration> {
    let reference = options.reference.ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::InvalidInput,
            "GenomicsDB requires a reference",
        )
    })?;
    Ok(ExportConfiguration {
        workspace: std::path::absolute(workspace)?,
        array_name: array_name.to_owned(),
        reference: std::path::absolute(reference)?,
        max_alt: options.args.maxDiploidAltAllelesThatCanBeGenotyped as u32 as usize,
        max_genotypes: options.maxGenotypeCount as u32 as usize,
    })
}

struct Partition {
    name: String,
    range: Option<SimpleInterval>,
    config: ExportConfiguration,
}

/// Read an existing local workspace with the default array or contig partitions.
/// Reject other storage layouts before opening any query, including layouts
/// that require vid-map lookups to locate coalesced contigs.
pub struct GenomicsDBFeatureReader {
    partitions: Vec<Partition>,
    bcf: bool,
    produce_gt: bool,
}

impl GenomicsDBFeatureReader {
    pub fn new(workspace: &Path, options: GenomicsDBOptions<'_>) -> io::Result<Self> {
        for name in [
            names::DEFAULT_CALLSETMAP_FILE_NAME,
            names::DEFAULT_VIDMAP_FILE_NAME,
            names::DEFAULT_VCFHEADER_FILE_NAME,
        ] {
            fs::File::open(workspace.join(name))?;
        }
        let mut partitions = Vec::new();
        for entry in fs::read_dir(workspace)? {
            let entry = entry?;
            let kind = entry.file_type()?;
            if !kind.is_dir() && !kind.is_symlink() {
                continue;
            }
            let path = entry.path();
            if kind.is_symlink() && !fs::metadata(&path)?.is_dir() {
                continue;
            }
            if !path.join("__array_schema.tdb").try_exists()? {
                continue;
            }
            let filename = entry.file_name();
            let name = utf8(Path::new(&filename))?;
            let range = if name == names::DEFAULT_ARRAY_NAME {
                None
            } else {
                let mut parts = name.split('$');
                let unsupported = || {
                    io::Error::new(
                        io::ErrorKind::Unsupported,
                        format!("Unsupported GenomicsDB partition {name}"),
                    )
                };
                let contig = parts.next().ok_or_else(unsupported)?;
                let begin = parts
                    .next()
                    .and_then(|s| s.parse().ok())
                    .ok_or_else(unsupported)?;
                let end = parts
                    .next()
                    .and_then(|s| s.parse().ok())
                    .ok_or_else(unsupported)?;
                if parts.next().is_some() {
                    return Err(unsupported());
                }
                Some(SimpleInterval::new(Some(contig), begin, end).map_err(|_| unsupported())?)
            };
            let config = createExportConfiguration(workspace, name, options)?;
            partitions.push(Partition {
                name: name.to_owned(),
                range,
                config,
            });
        }
        if partitions.is_empty() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "There is no genome data stored in the database",
            ));
        }
        if partitions.iter().any(|p| p.range.is_none()) {
            partitions.retain(|p| p.range.is_none());
        }
        // ChrArrayFolderComparator uses String.compareTo and numeric starts.
        partitions.sort_by(|a, b| match (&a.range, &b.range) {
            (Some(x), Some(y)) => x
                .getContig()
                .encode_utf16()
                .cmp(y.getContig().encode_utf16())
                .then_with(|| x.getStart().cmp(&y.getStart())),
            _ => a.name.cmp(&b.name),
        });
        Ok(Self {
            partitions,
            bcf: options.args.useBCFCodec,
            produce_gt: options.args.callGenotypes,
        })
    }

    pub(crate) fn whole_partitions(
        &self,
    ) -> impl Iterator<Item = (&ExportConfiguration, Option<&SimpleInterval>)> {
        self.partitions
            .iter()
            .map(|p| (&p.config, p.range.as_ref()))
    }

    pub fn headerStream(&self) -> io::Result<GenomicsDBQueryStream> {
        GenomicsDBQueryStream::open(&self.partitions[0].config, None, self.bcf)
    }

    pub(crate) fn partitions_for<'a>(
        &'a self,
        interval: &'a SimpleInterval,
    ) -> impl Iterator<Item = (&'a ExportConfiguration, &'a str, i32, i32)> + 'a {
        self.partitions.iter().filter_map(move |p| {
            let contig = interval.getContig();
            let mut start = interval.getStart();
            let mut end = interval.getEnd();
            if let Some(range) = &p.range {
                if range.getContig() != contig {
                    return None;
                }
                start = start.max(range.getStart());
                end = end.min(range.getEnd());
                if start > end {
                    return None;
                }
            }
            Some((&p.config, contig, start, end))
        })
    }

    /// The iterator opens only the current overlapping partition. Each stream
    /// contains its own header, including when there are no variant records.
    pub fn streams<'a>(
        &'a self,
        interval: &'a SimpleInterval,
    ) -> impl Iterator<Item = io::Result<GenomicsDBQueryStream>> + 'a {
        self.partitions_for(interval)
            .map(move |(config, contig, start, end)| {
                if !self.produce_gt {
                    return Err(io::Error::new(
                        io::ErrorKind::Unsupported,
                        "Use the locus visitor for GenomicsDB queries without genotype fields",
                    ));
                }
                GenomicsDBQueryStream::open(
                    config,
                    Some((contig, i64::from(start), i64::from(end))),
                    self.bcf,
                )
            })
    }

    pub fn query<'a>(
        &'a self,
        interval: &'a SimpleInterval,
    ) -> impl Iterator<Item = io::Result<Box<dyn VCFIterator>>> + 'a {
        self.streams(interval)
            .map(|stream| VCFIteratorBuilder::new().open(stream?))
    }
}
