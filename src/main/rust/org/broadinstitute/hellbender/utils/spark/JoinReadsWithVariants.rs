//! Local implementation of the indexed known-sites join. Fetch an overlapping
//! record only once per lookahead window; do not assume reads are sorted.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult}, feature_context_native::FeatureContext, queryname_sam::exception,
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::SAMRecord,
    variant::vcf::{VCFFileReader, VCFReader},
};
use std::{fs, path::Path};
const DEFAULT_QUERY_LOOKAHEAD_BASES: i32 = 100_000;
pub(crate) struct JoinReadsWithVariants {
    features: FeatureContext,
}

/// Optional HC tracks are registered before BQSR. In the Spark pipeline
/// their readers never receive record queries. Transfer an indexed reader
/// for an identical untagged input to the known-sites join exactly once.
pub(crate) struct KnownSiteInputs<'a> {
    paths: &'a [String],
    readers: Vec<(usize, VCFFileReader)>,
}

impl<'a> KnownSiteInputs<'a> {
    pub(crate) fn new(paths: &'a [String]) -> Self {
        Self { paths, readers: Vec::new() }
    }

    pub(crate) fn checkSparkInput(&mut self, raw: &str, tag: Option<&str>) -> HtsResult<()> {
        use crate::feature_data_source_native::variant_track::openVariantFile;

        let (_, mut reader, indexed) = openVariantFile(raw, tag)?;
        if indexed && tag.is_none() && (raw.ends_with(".vcf") || raw.ends_with(".vcf.gz"))
            && Self::plainAbsolute(raw)
        {
            if let Some(i) = self.paths.iter().position(|path| path.as_str() == raw) {
                self.readers.push((i, reader));
                return Ok(());
            }
        }
        reader.close().map_err(user)
    }

    // For normalized absolute POSIX paths HtsPath::toPath() is identical
    // to Path::new(raw). Delay HtsPath's directory probe and URI encoding
    // until a diagnostic needs them. Keep all URI and relative-path rules.
    fn plainAbsolute(raw: &str) -> bool {
        cfg!(unix) && raw.strip_prefix('/').is_some_and(|path| {
            path.split('/').all(|part| {
                !matches!(part, "" | "." | "..") && !part.contains([':', '\0'])
            })
        })
    }

    // Spark resolves a bare local path to its canonical URI for addFile,
    // whereas an explicit file: URI retains its spelling. SparkFiles.get
    // looks up the original basename for both the data and its sidecar.
    fn localized(path: &Path, explicitUri: bool, direct: &mut bool) -> Option<bool> {
        if explicitUri {
            return path.exists().then_some(true);
        }
        let info = fs::symlink_metadata(path).ok()?;
        // A same-name symlink is still a valid input. Keep the original
        // open sequence for it, using this same lstat for both decisions.
        *direct &= info.is_file();
        if !info.file_type().is_symlink() {
            return Some(true);
        }
        let target = path.canonicalize().ok()?;
        Some(target.file_name() == path.file_name())
    }

    pub(crate) fn join(self) -> HtsResult<JoinReadsWithVariants> {
        let Self { paths, mut readers } = self;
        let features = FeatureContext::withKnownVariants(paths, DEFAULT_QUERY_LOOKAHEAD_BASES, |raw| {
            let plain = raw.ends_with(".vcf");
            if !plain && !raw.ends_with(".vcf.gz") {
                return Err(exception(
                    "java.lang.IllegalArgumentException",
                    "Unrecognized known sites file extension. Must be .vcf or .vcf.gz",
                ));
            }
            let file = if Self::plainAbsolute(raw) {
                None
            } else {
                Some(HtsPath::new(raw).map_err(user)?)
            };
            let path = match &file {
                Some(file) => file.toPath().map_err(user)?,
                None => Path::new(raw),
            };
            let explicitUri = raw.starts_with("file:");
            let mut direct = file.is_none();
            let data = Self::localized(path, explicitUri, &mut direct);
            if data != Some(true) {
                let file = match file {
                    Some(file) => file,
                    None => HtsPath::new(raw).map_err(user)?,
                };
                if data.is_none() {
                    let uri = file.getURI().replacen("file:///", "file:/", 1);
                    return Err(exception(
                        "java.io.FileNotFoundException",
                        format!("File {uri} does not exist"),
                    ));
                }
                return Err(exception(
                    "org.broadinstitute.hellbender.exceptions.UserException$CouldNotReadInputFile",
                    format!("Couldn't read file {}. Error was: It doesn't exist.", file.getURI()),
                ));
            }
            let mut index = path.as_os_str().to_owned();
            index.push(if plain { ".idx" } else { ".tbi" });
            let index = Path::new(&index);
            let indexed = Self::localized(index, explicitUri, &mut direct) == Some(true);
            // Never bypass Spark localization, even if the optional caller
            // track already found a queryable sidecar. Only hand off an
            // untouched reader when both files are direct, regular files.
            if let Some(i) = readers.iter().position(|(id, _)| paths[*id].as_str() == raw) {
                let mut reader = readers.swap_remove(i).1;
                if direct && indexed {
                    return Ok((reader, true));
                }
                reader.close().map_err(user)?;
            }
            // FeatureDataSource decodes the header before checking random access.
            let reader = if indexed {
                VCFFileReader::withIndexAndRequirement(path, index, false)
            } else {
                VCFFileReader::withRequirement(path, false)
            }.map_err(user)?;
            Ok((reader, indexed))
        })?;
        Ok(JoinReadsWithVariants { features })
    }
}

impl JoinReadsWithVariants {
    pub(crate) fn join(paths: &[String]) -> HtsResult<Self> {
        KnownSiteInputs::new(paths).join()
    }

    pub(crate) fn getVariantsOverlappingRead(
        &mut self,
        read: &SAMRecord,
    ) -> HtsResult<&[(i32, i32)]> {
        self.features.getValues(read)
    }
    pub(crate) fn close(self) -> HtsResult<()> {
        // CloseAtEndIterator.hasNext wraps the collection's exception once.
        self.features.closeCollection().map_err(|failure| {
            let cause = failure.1;
            let message = cause.lines().next().unwrap_or_default();
            Failure(3, format!("java.lang.RuntimeException: {message}\nCaused by: {cause}"))
        })
    }
}
