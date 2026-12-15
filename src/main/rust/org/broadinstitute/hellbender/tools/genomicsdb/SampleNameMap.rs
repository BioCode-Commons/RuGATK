//! SampleNameMap from GATK 4.7.0.0. Keep the actual SortedMap<String, URI>
//! consumed by GenomicsDB so ordering and mutations follow java.util.TreeMap.
#![allow(non_snake_case)]
use crate::{
    io_utils,
    java_stack_trace::{CallerScope, Site},
    reference_types::{exception_if, text, Failure, HtsResult},
};
use jni::{
    objects::{GlobalRef, JObject, JString},
    JNIEnv,
};

pub struct SampleNameMap {
    sampleNameToVcfPath: GlobalRef,
    sampleNameToVcfIndexPath: GlobalRef,
}

fn site(method: &'static str, line: i32) -> Site {
    Site::new(
        "org.broadinstitute.hellbender.tools.genomicsdb.SampleNameMap",
        method,
        "SampleNameMap.java",
        line,
    )
}

fn bad_input(reason: String, location: Site) -> Failure {
    let mut frames = vec![location];
    frames.extend(CallerScope::frames());
    Failure(2, format!("Bad input: {reason}")).with_java_trace(
        "org.broadinstitute.hellbender.exceptions.UserException$BadInput",
        &frames,
    )
}

// Java String.trim() removes only units <= U+0020, including control characters.
fn trim(value: &str) -> &str {
    value.trim_matches(|c: char| c <= '\u{20}')
}

fn put(
    env: &mut JNIEnv,
    map: &JObject,
    sample: &JString,
    uri: &JObject,
) -> HtsResult<Option<String>> {
    let previous = env
        .call_method(
            map,
            "put",
            "(Ljava/lang/Object;Ljava/lang/Object;)Ljava/lang/Object;",
            &[sample.into(), uri.into()],
        )?
        .l()?;
    if previous.is_null() {
        Ok(None)
    } else {
        Ok(Some(text(env, &previous, "toString")?))
    }
}

fn uri<'j>(env: &mut JNIEnv<'j>, raw: &str) -> HtsResult<JObject<'j>> {
    let value = env.new_string(raw)?;
    match env.new_object("java/net/URI", "(Ljava/lang/String;)V", &[(&value).into()]) {
        Ok(obj) => Ok(obj),
        Err(error) => {
            let Some(cause) = exception_if(env, "java/net/URISyntaxException")? else {
                return Err(error.into());
            };
            let mut frames = vec![site("loadSampleNameMapFile", 153)];
            frames.extend(CallerScope::frames());
            Err(Failure(
                2,
                format!("Malformed URI: {}", text(env, &cause, "toString")?),
            )
            .with_java_trace(
                "org.broadinstitute.hellbender.exceptions.UserException",
                &frames,
            ))
        }
    }
}

impl SampleNameMap {
    pub(crate) fn indexMap(&self) -> &JObject<'static> {
        self.sampleNameToVcfIndexPath.as_obj()
    }

    pub fn new(env: &mut JNIEnv) -> HtsResult<Self> {
        let mut map = || -> HtsResult<GlobalRef> {
            let object = env.new_object("java/util/TreeMap", "()V", &[])?;
            Ok(env.new_global_ref(object)?)
        };
        Ok(Self {
            sampleNameToVcfPath: map()?,
            sampleNameToVcfIndexPath: map()?,
        })
    }

    /// SampleNameMap(Path)
    pub fn from_path(env: &mut JNIEnv, path: &JObject) -> HtsResult<Self> {
        let _scope = CallerScope::enter(&[site("<init>", 79)]);
        Self::from_path_checked(env, path, false)
    }

    /// SampleNameMap(Path, boolean)
    pub fn from_path_checked(env: &mut JNIEnv, path: &JObject, check: bool) -> HtsResult<Self> {
        let result = Self::new(env)?;
        let _scope = CallerScope::enter(&[site("<init>", 104)]);
        result.loadSampleNameMapFile(env, path, check)?;
        Ok(result)
    }

    fn loadSampleNameMapFile(
        &self,
        env: &mut JNIEnv,
        path: &JObject,
        check: bool,
    ) -> HtsResult<()> {
        let load = |line| site("loadSampleNameMapFile", line);
        let lines = match env.call_static_method(
            "java/nio/file/Files",
            "readAllLines",
            "(Ljava/nio/file/Path;)Ljava/util/List;",
            &[path.into()],
        ) {
            Ok(list) => list.l()?,
            Err(error) => {
                let Some(cause) = exception_if(env, "java/io/IOException")? else {
                    return Err(error.into());
                };
                let absolute = env
                    .call_method(path, "toAbsolutePath", "()Ljava/nio/file/Path;", &[])?
                    .l()?;
                let uri = env
                    .call_method(absolute, "toUri", "()Ljava/net/URI;", &[])?
                    .l()?;
                let name = text(env, &uri, "toString")?;
                return Err(crate::user_exception::file_error(env,
                    "org/broadinstitute/hellbender/exceptions/UserException$CouldNotReadInputFile",
                    format!("Couldn't read file {name}. Error was: exception while reading sample->filename mapping file"),
                    &cause, load(109), load(157),
                )?);
            }
        };
        let count = env.call_method(&lines, "size", "()I", &[])?.i()?;
        if count == 0 {
            return Err(bad_input(
                "At least 1 sample is required but none were found in the sample mapping file"
                    .into(),
                load(111),
            ));
        }
        for i in 0..count {
            env.with_local_frame(48, |env| -> HtsResult<()> {
                let object = env.call_method(&lines,"get","(I)Ljava/lang/Object;", &[i.into()])?.l()?;
                let line: String = env.get_string(&JString::from(object))?.into();
                // Unlike split_terminator, split retains trailing empty columns.
                let fields: Vec<_> = line.split('\t').collect();
                if !matches!(fields.len(), 2 | 3) {
                    return Err(bad_input(format!("Sample name map file must have 2 or 3 fields per line in the format:\nSample\tFile\nor:\nSample\tFile\tIndex\nbut found line: \"{line}\" with {} fields", fields.len()),load(117)));
                }
                let sample = fields[0];
                let path = trim(fields[1]);
                if !Self::sampleNameIsLegal(Some(sample)) || path.is_empty() {
                    return Err(bad_input(format!("Sample name map file must have lines in the format:\nSample\tFile\nor:\nSample\tFile\tIndex\n but found line: '{line}'\nValid sample names must be non-empty strings that cannot begin or end with whitespace and valid file names must be non-empty and not all whitespace"),load(121)));
                }
                let index = fields.get(2).map(|v| trim(v));
                if index == Some("") {
                    return Err(bad_input(format!("Found a line in the sample name map file with an empty or all-whitespace value for the index:\n\"{line}\""),load(131)));
                }
                let key = env.new_string(sample)?;
                let vcf_uri = uri(env, path)?;
                if let Some(existing) = put(env, self.sampleNameToVcfPath.as_obj(), &key, &vcf_uri)? {
                    return Err(bad_input(format!("Found two mappings for the same sample: {sample}\n{path}\n{existing}"), load(138)));
                }
                if let Some(index) = index {
                    let index_uri = uri(env, index)?;
                    if let Some(existing) = put(env, self.sampleNameToVcfIndexPath.as_obj(), &key, &index_uri)? {
                        return Err(bad_input(format!("Found two indices for the same sample: {sample}\n{index}\n{existing}"), load(144)));
                    }
                }
                if check {
                    let _scope = CallerScope::enter(&[load(149)]);
                    let file = io_utils::getPath(env, path)?;
                    let index = match index {
                        Some(index) => io_utils::getPath(env, index)?,
                        None => JObject::null(),
                    };
                    crate::gatk_genomicsdb_utils::assertVariantFileIsCompressedAndIndexed(env, &file, &index)?;
                }
                Ok(())
            })?;
        }
        Ok(())
    }

    fn sampleNameIsLegal(sample: Option<&str>) -> bool {
        sample.is_some_and(|s| !s.is_empty() && trim(s) == s)
    }

    /// addSample(String, URI)
    pub fn addSample(
        &mut self,
        env: &mut JNIEnv,
        sample: Option<&str>,
        path: &JObject,
    ) -> HtsResult<()> {
        let _scope = CallerScope::enter(&[site("addSample", 181)]);
        self.addSampleWithIndex(env, sample, path, &JObject::null())
    }

    /// addSample(String, URI, URI)
    pub fn addSampleWithIndex(
        &mut self,
        env: &mut JNIEnv,
        sample: Option<&str>,
        path: &JObject,
        index: &JObject,
    ) -> HtsResult<()> {
        let add = |line| site("addSample", line);
        if !Self::sampleNameIsLegal(sample) {
            return Err(bad_input(format!("Sample name {} is not legal. Sample names must be non-empty and not contain leading or trailing whitespace",sample.unwrap_or("null")),add(193)));
        }
        let sample = sample.expect("validated sample name");
        if path.is_null() {
            return Err(bad_input(
                format!("VCF path for sample {sample} was null"),
                add(196),
            ));
        }
        env.with_local_frame(8, |env| -> HtsResult<()> {
            let key = env.new_string(sample)?;
            // put first: a duplicate replaces the previous URI before BadInput is thrown.
            if let Some(previous) = put(env, self.sampleNameToVcfPath.as_obj(), &key, path)? {
                return Err(bad_input(format!("Duplicate sample: {sample}. Sample was found in both {} and {previous}.",text(env,path,"toString")?),add(201)));
            }
            if !index.is_null() {
                if let Some(previous) = put(env, self.sampleNameToVcfIndexPath.as_obj(), &key, index)? {
                    return Err(bad_input(format!("For sample {sample}, attempted to specify multiple indices: {} and {previous}", text(env,index,"toString")?),add(208)));
                }
            }
            Ok(())
        })
    }

    pub fn getSampleNameToVcfPath(&self) -> &JObject<'static> {
        self.sampleNameToVcfPath.as_obj()
    }

    fn lookup<'j>(
        env: &mut JNIEnv<'j>,
        map: &JObject,
        sample: &str,
        as_path: bool,
    ) -> HtsResult<JObject<'j>> {
        env.with_local_frame_returning_local(16, |env| {
            let key = env.new_string(sample)?;
            let uri = env
                .call_method(
                    map,
                    "get",
                    "(Ljava/lang/Object;)Ljava/lang/Object;",
                    &[(&key).into()],
                )?
                .l()?;
            if !as_path || uri.is_null() {
                return Ok(uri);
            }
            let value = text(env, &uri, "toString")?;
            io_utils::getPath(env, &value)
        })
    }

    pub fn getVCFForSample<'j>(
        &self,
        env: &mut JNIEnv<'j>,
        sample: &str,
    ) -> HtsResult<JObject<'j>> {
        Self::lookup(env, self.sampleNameToVcfPath.as_obj(), sample, false)
    }
    pub fn getVCFForSampleAsPath<'j>(
        &self,
        env: &mut JNIEnv<'j>,
        sample: &str,
    ) -> HtsResult<JObject<'j>> {
        Self::lookup(env, self.sampleNameToVcfPath.as_obj(), sample, true)
    }
    pub fn getVCFIndexForSample<'j>(
        &self,
        env: &mut JNIEnv<'j>,
        sample: &str,
    ) -> HtsResult<JObject<'j>> {
        Self::lookup(env, self.sampleNameToVcfIndexPath.as_obj(), sample, false)
    }
    pub fn getVCFIndexForSampleAsPath<'j>(
        &self,
        env: &mut JNIEnv<'j>,
        sample: &str,
    ) -> HtsResult<JObject<'j>> {
        Self::lookup(env, self.sampleNameToVcfIndexPath.as_obj(), sample, true)
    }
    pub fn getNumSamples(&self, env: &mut JNIEnv) -> HtsResult<i32> {
        Ok(env
            .call_method(self.sampleNameToVcfPath.as_obj(), "size", "()I", &[])?
            .i()?)
    }
    pub fn getSampleNamesInSortedOrder<'j>(&self, env: &mut JNIEnv<'j>) -> HtsResult<JObject<'j>> {
        let keys = env
            .call_method(
                self.sampleNameToVcfPath.as_obj(),
                "keySet",
                "()Ljava/util/Set;",
                &[],
            )?
            .l()?;
        Ok(env.new_object(
            "java/util/ArrayList",
            "(Ljava/util/Collection;)V",
            &[(&keys).into()],
        )?)
    }
    pub fn indicesSpecified(&self, env: &mut JNIEnv) -> HtsResult<bool> {
        Ok(!env
            .call_method(
                self.sampleNameToVcfIndexPath.as_obj(),
                "isEmpty",
                "()Z",
                &[],
            )?
            .z()?)
    }
}
