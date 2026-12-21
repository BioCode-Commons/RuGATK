//! Load original LearnReadOrientationModel tables. Only canonical rows supply priors.
#![allow(non_snake_case)]
use crate::{
    artifact_prior::{reverseComplement, ArtifactPrior},
    f1r2_filter_constants::{allKmers, precedes, NUM_KMERS},
    java_stack_trace::{self, Site},
    reference_types::{exception_if, text, DetailedFailure, Failure, HtsResult},
    table_reader::TableReader,
    table_utils::SAMPLE_METADATA_TAG,
};
use jni::{objects::JObject, JNIEnv};
use std::collections::HashMap;

fn site(line: i32) -> Site {
    Site::new(
        "org.broadinstitute.hellbender.tools.walkers.readorientation.ArtifactPriorCollection",
        "readArtifactPriors",
        "ArtifactPriorCollection.java",
        line,
    )
}

// Keep the provider's actual exception and Java stack for a failed table open.
fn open<'j>(env: &mut JNIEnv<'j>, file: &JObject, path: &JObject) -> HtsResult<TableReader<'j>> {
    match TableReader::new(env, path) {
        Ok(reader) => Ok(reader),
        Err(e) => {
            let Some(cause) = exception_if(env, "java/nio/file/NoSuchFileException")? else {
                return Err(e);
            };
            let input = text(env, file, "toString")?;
            let message = format!("Encountered an IO exception while reading from {input}.");
            java_stack_trace::add_frames(
                env,
                &cause,
                &[
                    Site::new(
                        "org.broadinstitute.hellbender.utils.io.IOUtils",
                        "makeReaderMaybeGzipped",
                        "IOUtils.java",
                        384,
                    ),
                    Site::new(
                        "org.broadinstitute.hellbender.utils.tsv.TableReader",
                        "<init>",
                        "TableReader.java",
                        162,
                    ),
                    Site::new(
                        crate::artifact_prior::READER,
                        "<init>",
                        "ArtifactPrior.java",
                        100,
                    ),
                    site(72),
                ],
            )?;
            let detail = env.new_string(&message)?;
            let wrapper = java_stack_trace::wrap_native_cause(
                env,
                &cause,
                &detail,
                crate::user_exception::CLASS,
                site(79),
            )?;
            let trace = java_stack_trace::diagnostic(env, wrapper, &[]);
            Err(DetailedFailure(2, message, Some(trace.1)))
        }
    }
}

pub struct ArtifactPriorCollection {
    sample: Option<String>,
    map: HashMap<String, ArtifactPrior>,
}
impl ArtifactPriorCollection {
    pub fn getSample(&self) -> Option<&str> {
        self.sample.as_deref()
    }
    pub fn get(&self, kmer: &str) -> Option<&ArtifactPrior> {
        self.map.get(kmer)
    }
    pub fn getNumUniqueContexts(&self) -> usize {
        self.map.values().filter(|p| p.numExamples > 0).count() / 2
    }
    pub fn readArtifactPriors(
        env: &mut JNIEnv,
        file: &JObject,
        warnUser: &mut impl FnMut(&str),
    ) -> HtsResult<Self> {
        use crate::record_table::{file_to_path, finish, iterator_result, translate_io};
        let result = (|| {
            let path = file_to_path(env, file)?;
            let mut reader = open(env, file, &path)?;
            let rows = reader
                .toList(env, ArtifactPrior::createRecord)
                .map_err(|e| {
                    if env.exception_check().unwrap_or(true) {
                        e
                    } else {
                        crate::record_table::at(
                            crate::table_reader::collect_record_error(env, e),
                            &[site(73)],
                        )
                    }
                });
            let rows = iterator_result(env, rows).map(|rows| {
                let sample = reader.metadata.remove(SAMPLE_METADATA_TAG);
                if rows.len() != NUM_KMERS {
                    warnUser(concat!(
                        "Reading from a prior table that was not created by ",
                        "ArtifactPriorCollection::writeArtifactPriors"
                    ));
                }
                (rows, sample)
            });
            finish(env, rows, |env| reader.close(env))
        })();
        let (rows, sample) = translate_io(env, result, file, "reading from", site(79))?;
        // Keep the library's k-mer order for the first missing-context error.
        let mut map = HashMap::with_capacity(NUM_KMERS);
        for kmer in allKmers(env)? {
            env.with_local_frame(16, |env| -> HtsResult<()> {
                if map.contains_key(kmer.as_str()) {
                    return Ok(());
                }
                let rc = reverseComplement(env, &kmer)?;
                let canonical = if precedes(env, &kmer, &rc)? { kmer.as_str() } else { rc.as_str() };
                let Some(prior) = rows.iter().find(|p| p.referenceContext == canonical) else {
                    let input = text(env, file, "toString")?;
                    let message = format!(
                        "Bad input: ArtifactPrior object isn't present for reference context {canonical}in file {input}"
                    );
                    return Err(Failure(2, message).with_java_trace(crate::user_exception::BAD_INPUT, &[site(93)]));
                };
                let other = prior.getReverseComplement(env)?;
                map.insert(prior.referenceContext.clone(), prior.clone());
                map.insert(other.referenceContext.clone(), other);
                Ok(())
            })?;
        }
        Ok(Self { sample, map })
    }
}

impl ArtifactPriorCollection {
    pub fn new(env: &mut JNIEnv, sample: Option<String>) -> HtsResult<Self> {
        use crate::{
            f1r2_filter_utils::getMiddleBase, learn_read_orientation_model_engine::getFlatPrior,
        };
        let mut map = HashMap::with_capacity(NUM_KMERS);
        for k in allKmers(env)? {
            let flat = getFlatPrior(getMiddleBase(env, &k)?)?;
            map.insert(k.clone(), ArtifactPrior::new(k, flat, 0, 0));
        }
        Ok(Self { sample, map })
    }
    pub fn set(&mut self, env: &mut JNIEnv, prior: ArtifactPrior) -> HtsResult<()> {
        let ctx = prior.getReferenceContext();
        let current = self
            .get(ctx)
            .ok_or_else(|| Failure(3, "java.lang.NullPointerException".into()))?;
        if current.getNumExamples() != 0 {
            return Err(Failure(3,format!("java.lang.IllegalStateException: updating an existing ArtifactPrior is not allowed. Ref context = {ctx}")));
        }
        if !crate::f1r2_filter_constants::isCanonical(env, ctx)? {
            return Err(Failure(3,"java.lang.IllegalStateException: set must be called on an artifactPrior object with a canonical representation".into()));
        }
        let stored = self.map.entry(ctx.to_owned()).insert_entry(prior);
        let rc = env.with_local_frame(8, |env| stored.get().getReverseComplement(env))?;
        self.map.insert(rc.referenceContext.clone(), rc);
        Ok(())
    }
}

impl ArtifactPriorCollection {
    pub fn writeArtifactPriors(&self, env: &mut JNIEnv, output: &JObject) -> HtsResult<()> {
        use crate::{
            artifact_prior::COLUMNS,
            record_table::{file_to_path, finish, translate_io},
            table_writer::TableWriter,
        };
        // Java holds the initial 64 entries in a presized HashMap. All subsequent
        // updates replace existing values and leave its key traversal unchanged.
        let kmers = allKmers(env)?;
        let order = crate::learn_read_orientation_model::hash_order(
            env,
            &kmers,
            Some(NUM_KMERS as i32),
            false,
        )?;
        let result = (|| {
            let path = file_to_path(env, output)?;
            let mut writer = TableWriter::new(env, &path)?;
            let body = (|| {
                writer.writeMetadata(
                    env,
                    SAMPLE_METADATA_TAG,
                    self.getSample().unwrap_or("null"),
                )?;
                for key in order {
                    let prior = self
                        .get(&key)
                        .ok_or_else(|| Failure(3, "java.lang.NullPointerException".into()))?;
                    env.with_local_frame(36, |env| {
                        writer.writeRecord(env, COLUMNS, |env, line| prior.composeLine(env, line))
                    })?;
                }
                Ok(())
            })();
            finish(env, body, |env| writer.close(env, COLUMNS))
        })();
        translate_io(env,result,output,"writing to",Site::new("org.broadinstitute.hellbender.tools.walkers.readorientation.ArtifactPriorCollection","writeArtifactPriors","ArtifactPriorCollection.java",62))
    }
}
