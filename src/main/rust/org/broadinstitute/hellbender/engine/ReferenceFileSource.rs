//! Open the original HTSJDK indexed FASTA reader used by ReferenceFileSource.
use crate::{
    cached_reference::CachingIndexedFastaSequenceFile,
    reference_types::{hts_path, nio, pending, HtsResult},
};
use jni::{objects::JObject, JNIEnv};

pub(crate) fn with_reference<'j, T>(
    env: &mut JNIEnv<'j>,
    raw: &str,
    use_reader: impl FnOnce(&mut JNIEnv<'j>, &JObject<'j>) -> HtsResult<T>,
) -> HtsResult<T> {
    let hts = hts_path(env, raw)?;
    let path = nio(env, &hts)?;
    with_reference_path(env, &path, use_reader)
}

pub(crate) fn with_reference_path<'j, T>(
    env: &mut JNIEnv<'j>,
    path: &JObject<'j>,
    use_reader: impl FnOnce(&mut JNIEnv<'j>, &JObject<'j>) -> HtsResult<T>,
) -> HtsResult<T> {
    with_cache(env, path, |env, cache| {
        let reader = env.new_local_ref(cache.backing())?;
        use_reader(env, &reader)
    })
}

pub(crate) fn with_cached_reference<'j, T>(
    env: &mut JNIEnv<'j>,
    raw: &str,
    use_reader: impl FnOnce(&mut JNIEnv<'j>, &mut CachingIndexedFastaSequenceFile) -> HtsResult<T>,
) -> HtsResult<T> {
    let path = hts_path(env, raw)?;
    let path = nio(env, &path)?;
    with_cache(env, &path, use_reader)
}
pub(crate) fn with_cache<'j, T>(
    env: &mut JNIEnv<'j>,
    path: &JObject,
    use_reader: impl FnOnce(&mut JNIEnv<'j>, &mut CachingIndexedFastaSequenceFile) -> HtsResult<T>,
) -> HtsResult<T> {
    let mut reader = CachingIndexedFastaSequenceFile::new(env, path)?;
    let result = use_reader(env, &mut reader).map_err(|e| pending(env, e));
    let closed = reader.close(env).map_err(|e| pending(env, e.into()));
    let value = result?;
    closed?;
    Ok(value)
}

pub struct ReferenceFileSource {
    reference: CachingIndexedFastaSequenceFile,
}
impl ReferenceFileSource {
    pub(crate) fn for_traversal(env: &mut JNIEnv, path: &JObject) -> HtsResult<Self> {
        use crate::cached_reference::FastaError;
        use crate::java_stack_trace::{CallerScope, Site, diagnostic};
        use crate::reference_types::Failure;
        let reference = CachingIndexedFastaSequenceFile::new(env, path).map_err(|error| {
            let line = match &error {
                FastaError::Gatk { class, .. } => match *class {
                    "org.broadinstitute.hellbender.exceptions.UserException$MissingReference" => 177,
                    "org.broadinstitute.hellbender.exceptions.UserException$MissingReferenceFaiFile" => 189,
                    "org.broadinstitute.hellbender.exceptions.UserException$MissingReferenceDictFile" => 192,
                    "org.broadinstitute.hellbender.exceptions.UserException$MissingReferenceGziFile" => 199,
                    _ => return Failure::from(error),
                },
                FastaError::Java(_) => {
                    // Only getDefaultDictionaryForReferenceSequence rejects an
                    // unrecognized suffix before the original open/catch block.
                    let extension_error = (|| -> jni::errors::Result<bool> {
                        if !env.exception_check()? { return Ok(false); }
                        let thrown = env.exception_occurred()?;
                        env.exception_clear()?;
                        let bad = env.is_instance_of(&thrown, "java/lang/IllegalArgumentException");
                        env.throw(thrown)?;
                        bad
                    })();
                    if !extension_error.unwrap_or(false) { return Failure::from(error); }
                    184
                }
            };
            let cache = |method, line| Site::new("org.broadinstitute.hellbender.utils.fasta.CachingIndexedFastaSequenceFile", method, "CachingIndexedFastaSequenceFile.java", line);
            let mut frames = vec![
                cache("checkFastaPath", line), cache("<init>",147), cache("<init>",129), cache("<init>",114),
                Site::new("org.broadinstitute.hellbender.engine.ReferenceFileSource", "<init>", "ReferenceFileSource.java", 35),
                Site::new("org.broadinstitute.hellbender.engine.ReferenceDataSource", "of", "ReferenceDataSource.java", 27),
                Site::new("org.broadinstitute.hellbender.engine.GATKTool", "initializeReference", "GATKTool.java", 455),
            ];
            frames.extend(CallerScope::frames());
            match error {
                FastaError::Gatk { class, message, .. } => Failure(2, message).with_java_trace(class, &frames),
                FastaError::Java(e) => diagnostic(env, e.into(), &frames),
            }
        })?;
        Ok(Self { reference })
    }

    pub fn new(env: &mut JNIEnv, path: &JObject, preserve_file_bases: bool) -> HtsResult<Self> {
        crate::utils::nonNull(path)?;
        Ok(Self {
            reference: CachingIndexedFastaSequenceFile::withPreservedBases(
                env,
                path,
                preserve_file_bases,
            )?,
        })
    }
}
#[allow(non_snake_case)]
impl crate::reference_data_source::ReferenceDataSource for ReferenceFileSource {
    fn queryAndPrefetch<'j>(
        &mut self,
        env: &mut JNIEnv<'j>,
        contig: &str,
        start: i64,
        stop: i64,
    ) -> HtsResult<JObject<'j>> {
        let name = env.auto_local(env.new_string(contig)?);
        Ok(self.reference.getSubsequenceAt(env, &name, start, stop)?)
    }
    fn getSequenceDictionary<'j>(&self, env: &mut JNIEnv<'j>) -> HtsResult<JObject<'j>> {
        Ok(self.reference.getSequenceDictionary(env)?)
    }
    fn close(&self, env: &mut JNIEnv) -> HtsResult<()> {
        Ok(self.reference.close(env)?)
    }
}
