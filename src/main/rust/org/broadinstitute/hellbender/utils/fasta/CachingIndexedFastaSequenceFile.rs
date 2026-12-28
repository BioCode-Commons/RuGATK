//! GATK's indexed FASTA cache over the original HTSJDK ReferenceSequenceFile.
#![allow(non_snake_case)]
use crate::reference_types::Failure;
use jni::objects::{GlobalRef, JByteArray, JClass, JMethodID, JStaticMethodID, JValue};
use jni::signature::{Primitive, ReturnType};
const FACTORY: &str = "htsjdk/samtools/reference/ReferenceSequenceFileFactory";
const SEQUENCE: &str = "htsjdk/samtools/reference/ReferenceSequence";
pub const DEFAULT_CACHE_SIZE: i64 = 1_000_000;

/// Java exceptions from HTSJDK/the JDK retain their pending throwable. Native GATK
/// exceptions carry the original class and message, and any original Java cause.
#[derive(Debug)]
pub enum FastaCause {
    Java(GlobalRef),
    Gatk {
        class: &'static str,
        message: String,
    },
}
#[derive(Debug)]
pub enum FastaError {
    Java(jni::errors::Error),
    Gatk {
        class: &'static str,
        message: String,
        cause: Option<FastaCause>,
    },
}
type FastaResult<T> = std::result::Result<T, FastaError>;
impl From<jni::errors::Error> for FastaError {
    fn from(error: jni::errors::Error) -> Self {
        Self::Java(error)
    }
}
impl From<FastaError> for Failure {
    fn from(error: FastaError) -> Self {
        match error {
            FastaError::Java(error) => error.into(),
            FastaError::Gatk { class, message, .. } if class.contains("UserException$") => {
                Failure(2, message)
            }
            FastaError::Gatk { class, message, .. } => Failure(3, format!("{class}: {message}")),
        }
    }
}
const INPUT: &str = "org.broadinstitute.hellbender.exceptions.UserException$CouldNotReadInputFile";
const GATK: &str = "org.broadinstitute.hellbender.exceptions.GATKException";
fn native(class: &'static str, message: String) -> FastaError {
    FastaError::Gatk {
        class,
        message,
        cause: None,
    }
}
fn jdk_error(env: &mut JNIEnv, class: &str, message: String) -> FastaResult<FastaError> {
    env.throw_new(class, message)?;
    Ok(FastaError::Java(jni::errors::Error::JavaException))
}
fn take_if<'j>(env: &mut JNIEnv<'j>, class: &str) -> Result<Option<JObject<'j>>> {
    if !env.exception_check()? {
        return Ok(None);
    }
    let e = env.exception_occurred()?;
    env.exception_clear()?;
    if env.is_instance_of(&e, class)? {
        Ok(Some(e.into()))
    } else {
        env.throw(e)?;
        Ok(None)
    }
}
fn java_text(env: &mut JNIEnv, obj: &JObject, method: &str) -> Result<String> {
    let s = JString::from(
        env.call_method(obj, method, "()Ljava/lang/String;", &[])?
            .l()?,
    );
    if s.is_null() {
        return Ok("null".to_owned());
    }
    let value: String = env.get_string(&s)?.into();
    Ok(value)
}
fn exception_message(env: &mut JNIEnv, e: &JObject) -> Result<String> {
    let s = JString::from(
        env.call_method(e, "getMessage", "()Ljava/lang/String;", &[])?
            .l()?,
    );
    if s.is_null() {
        let c = env.get_object_class(e)?;
        return java_text(env, &c, "getName");
    }
    let message: String = env.get_string(&s)?.into();
    Ok(message)
}
fn caused(
    env: &mut JNIEnv,
    class: &'static str,
    message: String,
    cause: JObject,
) -> FastaResult<FastaError> {
    Ok(FastaError::Gatk {
        class,
        message,
        cause: Some(FastaCause::Java(env.new_global_ref(cause)?)),
    })
}
use jni::{
    errors::Result,
    objects::{JObject, JString},
    JNIEnv,
};

fn exists(env: &mut JNIEnv, path: &JObject) -> Result<bool> {
    let options = env.new_object_array(0, "java/nio/file/LinkOption", JObject::null())?;
    env.call_static_method(
        "java/nio/file/Files",
        "exists",
        "(Ljava/nio/file/Path;[Ljava/nio/file/LinkOption;)Z",
        &[path.into(), (&options).into()],
    )?
    .z()
}

fn uri(env: &mut JNIEnv, path: &JObject) -> Result<String> {
    let uri = env
        .call_method(path, "toUri", "()Ljava/net/URI;", &[])?
        .l()?;
    let value = JString::from(
        env.call_method(uri, "toString", "()Ljava/lang/String;", &[])?
            .l()?,
    );
    let text: String = env.get_string(&value)?.into();
    Ok(text)
}

pub fn checkFastaPath(env: &mut JNIEnv, fasta: &JObject) -> FastaResult<()> {
    if !exists(env, fasta)? {
        return Err(native(
            "org.broadinstitute.hellbender.exceptions.UserException$MissingReference",
            format!(
                "The specified fasta file ({}) does not exist.",
                uri(env, fasta)?
            ),
        ));
    }
    const GET_PATH: &str = "(Ljava/nio/file/Path;)Ljava/nio/file/Path;";
    // GATK computes both names before checking for the two required files.
    let index = env
        .call_static_method(FACTORY, "getFastaIndexFileName", GET_PATH, &[fasta.into()])?
        .l()?;
    let dict = env
        .call_static_method(
            FACTORY,
            "getDefaultDictionaryForReferenceSequence",
            GET_PATH,
            &[fasta.into()],
        )?
        .l()?;
    for (name, path) in [("index", &index), ("dict", &dict)] {
        if !exists(env, path)? {
            let class = if name == "index" {
                "org.broadinstitute.hellbender.exceptions.UserException$MissingReferenceFaiFile"
            } else {
                "org.broadinstitute.hellbender.exceptions.UserException$MissingReferenceDictFile"
            };
            return Err(native(class,format!("Fasta {name} file {} for reference {} does not exist. Please see https://gatk.broadinstitute.org/hc/articles/360035531652-FASTA-Reference-genome-format for help creating it.",uri(env,path)?,uri(env,fasta)?)));
        }
    }
    let gzi = env
        .call_static_method(
            "htsjdk/samtools/util/GZIIndex",
            "resolveIndexNameForBgzipFile",
            GET_PATH,
            &[fasta.into()],
        )?
        .l()?;
    let compressed = env
        .call_static_method(
            "htsjdk/samtools/util/IOUtil",
            "isBlockCompressed",
            "(Ljava/nio/file/Path;Z)Z",
            &[fasta.into(), true.into()],
        )
        .and_then(|v| v.z());
    let compressed = match compressed {
        Ok(b) => b,
        Err(e) => {
            if let Some(cause) = take_if(env, "java/io/IOException")? {
                let reason = exception_message(env, &cause)?;
                let path = uri(env, fasta)?;
                return Err(caused(env,INPUT,format!("Couldn't read file. Error was: Couldn't open fasta file: {path}. with exception: {reason}"),cause)?);
            }
            return Err(e.into());
        }
    };
    if compressed && !exists(env, &gzi)? {
        return Err(native("org.broadinstitute.hellbender.exceptions.UserException$MissingReferenceGziFile",format!("Fasta bgzip index file {} for reference {} does not exist. A gzi index can be created using bgzip.",uri(env,&gzi)?,uri(env,fasta)?)));
    }
    Ok(())
}

// Resolve the exact HTSJDK/JDK signatures once for this reader. The pinned
// reference reader and class globals keep their declaring loaders alive.
struct Methods {
    dictionary: JMethodID,
    record: JMethodID,
    length: JMethodID,
    index: JMethodID,
    arrays: GlobalRef,
    copy: JStaticMethodID,
    reference: GlobalRef,
    construct: JMethodID,
}
impl Methods {
    fn new(env: &mut JNIEnv) -> Result<Self> {
        let arrays = env.find_class("java/util/Arrays")?;
        let reference = env.find_class(SEQUENCE)?;
        Ok(Self {
            dictionary: env.get_method_id(
                "htsjdk/samtools/reference/ReferenceSequenceFile",
                "getSequenceDictionary",
                "()Lhtsjdk/samtools/SAMSequenceDictionary;",
            )?,
            record: env.get_method_id(
                "htsjdk/samtools/SAMSequenceDictionary",
                "getSequence",
                "(Ljava/lang/String;)Lhtsjdk/samtools/SAMSequenceRecord;",
            )?,
            length: env.get_method_id(
                "htsjdk/samtools/SAMSequenceRecord",
                "getSequenceLength",
                "()I",
            )?,
            index: env.get_method_id(
                "htsjdk/samtools/SAMSequenceRecord",
                "getSequenceIndex",
                "()I",
            )?,
            copy: env.get_static_method_id(&arrays, "copyOfRange", "([BII)[B")?,
            construct: env.get_method_id(&reference, "<init>", "(Ljava/lang/String;I[B)V")?,
            arrays: env.new_global_ref(arrays)?,
            reference: env.new_global_ref(reference)?,
        })
    }
}
struct CachedSequence {
    name: GlobalRef,
    index: i32,
    bases: GlobalRef,
}
impl CachedSequence {
    // ReferenceSequence's name, index and array reference are final. The
    // mutable bases remain the very same Java array returned by getBases().
    fn from(env: &mut JNIEnv, seq: &JObject) -> Result<Self> {
        let name = env
            .call_method(seq, "getName", "()Ljava/lang/String;", &[])?
            .l()?;
        let index = env.call_method(seq, "getContigIndex", "()I", &[])?.i()?;
        let bases = env.call_method(seq, "getBases", "()[B", &[])?.l()?;
        Ok(Self {
            name: env.new_global_ref(name)?,
            index,
            bases: env.new_global_ref(bases)?,
        })
    }
}
struct Cache {
    start: i64,
    stop: i64,
    seq: Option<CachedSequence>,
}
pub struct CachingIndexedFastaSequenceFile {
    sequenceFile: GlobalRef,
    methods: Methods,
    cacheSize: i64,
    cacheMissBackup: i64,
    preserveCase: bool,
    preserveIUPAC: bool,
    cacheHits: i64,
    cacheMisses: i64,
    cache: Cache,
}

impl CachingIndexedFastaSequenceFile {
    pub fn fromGATKPath(env: &mut JNIEnv, fasta: &JObject) -> FastaResult<Self> {
        let path = env
            .call_method(fasta, "toPath", "()Ljava/nio/file/Path;", &[])?
            .l()?;
        Self::new(env, &path)
    }
    pub fn new(env: &mut JNIEnv, path: &JObject) -> FastaResult<Self> {
        Self::withPreservedBases(env, path, false)
    }
    pub fn withPreservedBases(
        env: &mut JNIEnv,
        path: &JObject,
        preserve: bool,
    ) -> FastaResult<Self> {
        Self::withCacheSize(env, path, DEFAULT_CACHE_SIZE, preserve, preserve)
    }
    pub fn withCacheSize(
        env: &mut JNIEnv,
        path: &JObject,
        cacheSize: i64,
        preserveCase: bool,
        preserveIUPAC: bool,
    ) -> FastaResult<Self> {
        checkFastaPath(env, path)?;
        if cacheSize <= 0 {
            return Err(jdk_error(
                env,
                "java/lang/IllegalStateException",
                format!("Cache size must be > 0 but was {cacheSize}"),
            )?);
        }
        let open = (|| -> FastaResult<_> {
            let reader = env
                .call_static_method(
                    FACTORY,
                    "getReferenceSequenceFile",
                    "(Ljava/nio/file/Path;ZZ)Lhtsjdk/samtools/reference/ReferenceSequenceFile;",
                    &[path.into(), true.into(), true.into()],
                )?
                .l()?;
            Self::requireIndex(env, path, &reader)?;
            Ok(reader)
        })();
        let reader = match open {
            Ok(reader) => reader,
            Err(FastaError::Java(error)) => {
                let Some(cause) = take_if(env, "java/lang/Exception")? else {
                    return Err(error.into());
                };
                let reason = if env.is_instance_of(&cause, "java/lang/IllegalArgumentException")? {
                    "Could not read reference sequence.  The FASTA must have either a .fasta or .fa extension".to_string()
                } else {
                    exception_message(env, &cause)?
                };
                let message = format!(
                    "Couldn't read file {}. Error was: {reason}",
                    uri(env, path)?
                );
                return Err(caused(env, INPUT, message, cause)?);
            }
            Err(FastaError::Gatk {
                class,
                message: reason,
                ..
            }) => {
                let message = format!(
                    "Couldn't read file {}. Error was: {reason}",
                    uri(env, path)?
                );
                return Err(FastaError::Gatk {
                    class: INPUT,
                    message,
                    cause: Some(FastaCause::Gatk {
                        class,
                        message: reason,
                    }),
                });
            }
        };
        Ok(Self {
            sequenceFile: env.new_global_ref(reader)?,
            methods: Methods::new(env)?,
            cacheSize,
            cacheMissBackup: (cacheSize / 1000).max(1),
            preserveCase,
            preserveIUPAC,
            cacheHits: 0,
            cacheMisses: 0,
            cache: Cache {
                start: -1,
                stop: -1,
                seq: None,
            },
        })
    }
    fn requireIndex(env: &mut JNIEnv, path: &JObject, reader: &JObject) -> FastaResult<()> {
        if !env.call_method(reader, "isIndexed", "()Z", &[])?.z()? {
            return Err(native(
                GATK,
                format!(
                    "Could not load {} as an indexed fasta despite passing checks before loading.",
                    uri(env, path)?
                ),
            ));
        }
        Ok(())
    }
    pub(crate) fn backing(&self) -> &JObject<'static> {
        self.sequenceFile.as_obj()
    }
    pub fn calcEfficiency(&self) -> f64 {
        100.0 * self.cacheHits as f64 / (self.cacheMisses as f64 + self.cacheHits as f64 * 1.0)
    }
    pub fn getCacheHits(&self) -> i64 {
        self.cacheHits
    }
    pub fn getCacheMisses(&self) -> i64 {
        self.cacheMisses
    }
    pub fn getCacheSize(&self) -> i64 {
        self.cacheSize
    }
    pub fn isPreservingCase(&self) -> bool {
        self.preserveCase
    }
    pub fn isIndexed(&self) -> bool {
        true
    }
    pub fn printEfficiency(&self, env: &mut JNIEnv, priority: &JObject) -> FastaResult<()> {
        let name = env.new_string(
            "org.broadinstitute.hellbender.utils.fasta.CachingIndexedFastaSequenceFile",
        )?;
        let logger = env
            .call_static_method(
                "org/apache/logging/log4j/LogManager",
                "getLogger",
                "(Ljava/lang/String;)Lorg/apache/logging/log4j/Logger;",
                &[(&name).into()],
            )?
            .l()?;
        let vals = env.new_object_array(3, "java/lang/Object", JObject::null())?;
        for (i, n) in [self.cacheHits, self.cacheMisses].iter().enumerate() {
            let v = env
                .call_static_method(
                    "java/lang/Long",
                    "valueOf",
                    "(J)Ljava/lang/Long;",
                    &[(*n).into()],
                )?
                .l()?;
            env.set_object_array_element(&vals, i as i32, v)?;
        }
        let efficiency = env
            .call_static_method(
                "java/lang/Double",
                "valueOf",
                "(D)Ljava/lang/Double;",
                &[self.calcEfficiency().into()],
            )?
            .l()?;
        env.set_object_array_element(&vals, 2, efficiency)?;
        let fmt =
            env.new_string("### CachingIndexedFastaReader: hits=%d misses=%d efficiency %.6f%%")?;
        let msg = env
            .call_static_method(
                "java/lang/String",
                "format",
                "(Ljava/lang/String;[Ljava/lang/Object;)Ljava/lang/String;",
                &[(&fmt).into(), (&vals).into()],
            )?
            .l()?;
        env.call_method(
            logger,
            "log",
            "(Lorg/apache/logging/log4j/Level;Ljava/lang/String;)V",
            &[priority.into(), (&msg).into()],
        )?;
        Ok(())
    }
    pub fn getSequenceDictionary<'j>(&self, env: &mut JNIEnv<'j>) -> FastaResult<JObject<'j>> {
        // SAFETY: backing implements ReferenceSequenceFile and this is its no-argument getter.
        Ok(unsafe {
            env.call_method_unchecked(
                self.backing(),
                self.methods.dictionary,
                ReturnType::Object,
                &[],
            )
        }?
        .l()?)
    }
    pub fn nextSequence<'j>(&self, env: &mut JNIEnv<'j>) -> FastaResult<JObject<'j>> {
        Ok(env
            .call_method(
                self.backing(),
                "nextSequence",
                "()Lhtsjdk/samtools/reference/ReferenceSequence;",
                &[],
            )?
            .l()?)
    }
    pub fn reset(&self, env: &mut JNIEnv) -> FastaResult<()> {
        env.call_method(self.backing(), "reset", "()V", &[])?;
        Ok(())
    }
    pub fn close(&self, env: &mut JNIEnv) -> FastaResult<()> {
        if let Err(e) = env.call_method(self.backing(), "close", "()V", &[]) {
            if let Some(io) = take_if(env, "java/io/IOException")? {
                let message = format!(
                    "Error closing file: {}",
                    java_text(env, self.backing(), "toString")?
                );
                return Err(caused(env, GATK, message, io)?);
            }
            return Err(e.into());
        }
        Ok(())
    }
    pub fn getSequence<'j>(
        &mut self,
        env: &mut JNIEnv<'j>,
        contig: &JObject,
    ) -> FastaResult<JObject<'j>> {
        let dict = self.getSequenceDictionary(env)?;
        let record = env
            .call_method(
                dict,
                "getSequence",
                "(Ljava/lang/String;)Lhtsjdk/samtools/SAMSequenceRecord;",
                &[contig.into()],
            )?
            .l()?;
        if record.is_null() {
            let name = java_name(env, contig)?;
            return Err(jdk_error(
                env,
                "java/lang/IllegalArgumentException",
                format!("Contig: {name} not found in sequence dictionary."),
            )?);
        }
        let end = env
            .call_method(record, "getSequenceLength", "()I", &[])?
            .i()?;
        self.getSubsequenceAt(env, contig, 1, i64::from(end))
    }
    fn read<'j>(
        &self,
        env: &mut JNIEnv<'j>,
        name: &JObject,
        start: i64,
        stop: i64,
    ) -> FastaResult<JObject<'j>> {
        Ok(env
            .call_method(
                self.backing(),
                "getSubsequenceAt",
                "(Ljava/lang/String;JJ)Lhtsjdk/samtools/reference/ReferenceSequence;",
                &[name.into(), start.into(), stop.into()],
            )?
            .l()?)
    }
    fn normalize(&self, env: &mut JNIEnv, seq: &JObject, skip_first: bool) -> FastaResult<()> {
        let bases = JByteArray::from(env.call_method(seq, "getBases", "()[B", &[])?.l()?);
        if !self.preserveCase {
            env.call_static_method(
                "htsjdk/samtools/util/StringUtil",
                "toUpperCase",
                "([B)V",
                &[(&bases).into()],
            )?;
        }
        if !self.preserveIUPAC {
            // Write any normalized prefix back even when BaseUtils rejects a later byte.
            // SAFETY: the HTSJDK query just allocated this Java byte array. Neither
            // the cached array nor the direct-query result has escaped to the caller.
            // The guards release the array before we invoke any other JNI method.
            let fail = {
                let mut elements =
                    unsafe { env.get_array_elements(&bases, jni::objects::ReleaseMode::CopyBack)? };
                // JNI jbyte is i8; u8 has the same layout and all bit patterns are valid.
                let bytes = unsafe {
                    std::slice::from_raw_parts_mut(
                        elements.as_mut_ptr().cast::<u8>(),
                        elements.len(),
                    )
                };
                crate::base_utils::convertIUPACtoN(bytes, true, skip_first).err()
            };
            if let Some(e) = fail {
                return Err(native(
                    "org.broadinstitute.hellbender.exceptions.UserException$BadInput",
                    e,
                ));
            }
        }
        Ok(())
    }
    pub fn getSubsequenceAt<'j>(
        &mut self,
        env: &mut JNIEnv<'j>,
        contig: &JObject,
        start: i64,
        stop: i64,
    ) -> FastaResult<JObject<'j>> {
        if stop.wrapping_sub(start).wrapping_add(1) > self.cacheSize {
            self.cacheMisses = self.cacheMisses.wrapping_add(1);
            let seq = self.read(env, contig, start, stop)?;
            self.normalize(env, &seq, start < 1)?;
            return Ok(seq);
        }
        let dict = self.getSequenceDictionary(env)?;
        // SAFETY: dict is the SAMSequenceDictionary returned by this reader.
        let rec = unsafe {
            env.call_method_unchecked(
                &dict,
                self.methods.record,
                ReturnType::Object,
                &[JValue::Object(contig).as_jni()],
            )
        }?
        .l()?;
        if rec.is_null() {
            let name = java_name(env, contig)?;
            let list = env
                .call_method(&dict, "getSequences", "()Ljava/util/List;", &[])?
                .l()?;
            let size = env.call_method(&list, "size", "()I", &[])?.i()?;
            let mut names = Vec::new();
            for i in 0..size {
                let r = env
                    .call_method(&list, "get", "(I)Ljava/lang/Object;", &[i.into()])?
                    .l()?;
                let r = env.auto_local(r);
                names.push(java_text(env, &r, "getSequenceName")?);
            }
            return Err(native("org.broadinstitute.hellbender.exceptions.UserException$MissingContigInSequenceDictionary",format!("Contig {name} not present in the sequence dictionary [{}]\n",names.join(", "))));
        }
        // SAFETY: rec is the non-null SAMSequenceRecord returned by getSequence(String).
        let integer = ReturnType::Primitive(Primitive::Int);
        let length = i64::from(
            unsafe { env.call_method_unchecked(&rec, self.methods.length, integer.clone(), &[]) }?
                .i()?,
        );
        if stop > length {
            let name = java_name(env, contig)?;
            return Err(jdk_error(env,"htsjdk/samtools/SAMException",format!("Query asks for data past end of contig. Query contig {name} start:{start} stop:{stop} contigLength:{length}"))?);
        }
        let miss = if start < self.cache.start || stop > self.cache.stop {
            true
        } else if let Some(seq) = &self.cache.seq {
            // SAFETY: same SAMSequenceRecord receiver as for getSequenceLength above.
            seq.index
                != unsafe { env.call_method_unchecked(&rec, self.methods.index, integer, &[]) }?
                    .i()?
        } else {
            true
        };
        if miss {
            self.cacheMisses = self.cacheMisses.wrapping_add(1);
            self.cache.start = start.wrapping_sub(self.cacheMissBackup).max(0);
            self.cache.stop = start
                .wrapping_add(self.cacheSize)
                .wrapping_add(self.cacheMissBackup)
                .min(length);
            let seq = self.read(env, contig, self.cache.start, self.cache.stop)?;
            self.cache.seq = Some(CachedSequence::from(env, &seq)?);
            self.normalize(env, &seq, self.cache.start == 0)?;
        } else {
            self.cacheHits = self.cacheHits.wrapping_add(1);
        }
        let seq = self.cache.seq.as_ref().expect("cached reference sequence");
        let first = start.wrapping_sub(self.cache.start) as i32;
        let last = stop
            .wrapping_sub(start)
            .wrapping_add(i64::from(first))
            .wrapping_add(1) as i32;
        let bases: &JByteArray = seq.bases.as_obj().into();
        let arrays: &JClass = self.methods.arrays.as_obj().into();
        // SAFETY: copy is Arrays.copyOfRange(byte[],int,int) and returns byte[].
        let copy = match unsafe {
            env.call_static_method_unchecked(
                arrays,
                self.methods.copy,
                ReturnType::Array,
                &[
                    JValue::Object(bases.as_ref()).as_jni(),
                    JValue::Int(first).as_jni(),
                    JValue::Int(last).as_jni(),
                ],
            )
        } {
            Ok(v) => v.l()?,
            Err(e) => {
                let Some(cause) = take_if(env, "java/lang/ArrayIndexOutOfBoundsException")? else {
                    return Err(e.into());
                };
                let len = env.get_array_length(bases)?;
                let msg=format!("BUG: bad array indexing.  Cache start {} and end {}, request start {start} end {stop}, offset start {first} and end {last}, base size {len}",self.cache.start,self.cache.stop);
                return Err(caused(env, GATK, msg, cause)?);
            }
        };
        let class: &JClass = self.methods.reference.as_obj().into();
        // SAFETY: construct is ReferenceSequence(String,int,byte[]); the
        // name and index came directly from HTSJDK and copy is a fresh byte[].
        Ok(unsafe {
            env.new_object_unchecked(
                class,
                self.methods.construct,
                &[
                    JValue::Object(seq.name.as_obj()).as_jni(),
                    JValue::Int(seq.index).as_jni(),
                    JValue::Object(&copy).as_jni(),
                ],
            )
        }?)
    }
    /// One position on the same contig as the last successful single-base
    /// lookup. Only the file-backed traversal cursor holds this exclusive borrow.
    #[cfg(feature = "jdk-math")]
    pub(crate) fn cachedTraversalBase(
        &mut self,
        env: &mut JNIEnv,
        position: i64,
    ) -> FastaResult<Option<u8>> {
        if position < 1 || position < self.cache.start || position > self.cache.stop {
            return Ok(None);
        }
        let Some(seq) = &self.cache.seq else {
            return Ok(None);
        };
        let Ok(index) = i32::try_from(position - self.cache.start) else {
            return Ok(None);
        };
        let bases: &JByteArray = seq.bases.as_obj().into();
        if index >= env.get_array_length(bases)? {
            // Let the original copyOfRange handle a truncated reference.
            return Ok(None);
        }
        let mut base = [0];
        env.get_byte_array_region(bases, index, &mut base)?;
        self.cacheHits = self.cacheHits.wrapping_add(1);
        Ok(Some(base[0] as u8))
    }

    // ReferenceWalker visits consecutive single positions. Deliver one cache window at a
    // time, accounting for each original single-locus access, without one JNI call per base.
    pub(crate) fn sequentialBases(
        &mut self,
        env: &mut JNIEnv,
        name: &JObject,
        start: i64,
        end: i64,
    ) -> FastaResult<Vec<u8>> {
        self.getSubsequenceAt(env, name, start, start)?;
        let stop = self.cache.stop.min(end);
        let bases: &JByteArray = self
            .cache
            .seq
            .as_ref()
            .expect("warmed cache")
            .bases
            .as_obj()
            .into();
        let offset = (start - self.cache.start) as i32;
        let length = (stop - start + 1) as usize;
        let mut bytes = vec![0i8; length];
        env.get_byte_array_region(bases, offset, &mut bytes)?;
        self.cacheHits = self.cacheHits.wrapping_add(stop - start);
        Ok(bytes.into_iter().map(|b| b as u8).collect())
    }
}
fn java_name(env: &mut JNIEnv, contig: &JObject) -> Result<String> {
    if contig.is_null() {
        return Ok("null".into());
    }
    java_text(env, contig, "toString")
}
