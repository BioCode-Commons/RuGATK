//! Input path, explicit index, and validation arguments common to read tools.
#![allow(non_snake_case, non_upper_case_globals)]
use crate::java_stack_trace::{AtJavaSite, Site};
use crate::{
    command_line_program::{Argument, Cardinality},
    reference_types::HtsResult,
};
use jni::{
    objects::{GlobalRef, JObject},
    JNIEnv,
};

pub(crate) const readIndices:Argument=Argument{name:"read-index",short:"",kind:"GATKPath",cardinality:Cardinality::ManyOptional,doc:"Indices to use for the read inputs. If specified, an index must be provided for every read input and in the same order as the read inputs. If this argument is not specified, the path to the index for each input will be inferred automatically."};
pub(crate) const readValidationStringency:Argument=Argument{name:"read-validation-stringency",short:"VS",kind:"ValidationStringency",cardinality:Cardinality::Stringency,doc:"Validation stringency for all SAM/BAM/CRAM/SRA files read by this program.  The default stringency value SILENT can improve performance when processing a BAM file in which variable-length data (read, qualities, tags) do not otherwise need to be decoded."};

pub struct ReadInputArguments {
    path_mapper: std::sync::OnceLock<GlobalRef>,
    pub(crate) readIndices: Option<GlobalRef>,
    readValidationStringency: Option<GlobalRef>,
}

pub fn collectPathSpecifiers(
    env: &mut JNIEnv,
    field: &str,
    raw: &[String],
    tags: &[Option<String>],
) -> HtsResult<GlobalRef> {
    let list = env.new_object("java/util/ArrayList", "()V", &[])?;
    for (i, value) in raw.iter().enumerate() {
        env.with_local_frame(16, |env| -> HtsResult<()> {
            let path =
                crate::gatk_path::parse(env, field, value, tags.get(i).and_then(Option::as_deref))?;
            env.call_method(&list, "add", "(Ljava/lang/Object;)Z", &[(&path).into()])?;
            Ok(())
        })?;
    }
    Ok(env.new_global_ref(list)?)
}
pub(crate) fn elements<'j>(env: &mut JNIEnv<'j>, list: &JObject) -> HtsResult<Vec<JObject<'j>>> {
    let n = env.call_method(list, "size", "()I", &[])?.i()?;
    (0..n)
        .map(|i| {
            Ok(env
                .call_method(list, "get", "(I)Ljava/lang/Object;", &[i.into()])?
                .l()?)
        })
        .collect()
}
fn method_type<'j>(
    env: &mut JNIEnv<'j>,
    loader: &JObject,
    descriptor: &str,
) -> HtsResult<JObject<'j>> {
    let descriptor = env.new_string(descriptor)?;
    Ok(env
        .call_static_method(
            "java/lang/invoke/MethodType",
            "fromMethodDescriptorString",
            "(Ljava/lang/String;Ljava/lang/ClassLoader;)Ljava/lang/invoke/MethodType;",
            &[(&descriptor).into(), loader.into()],
        )?
        .l()?)
}
fn path_mapper<'j>(env: &mut JNIEnv<'j>) -> HtsResult<JObject<'j>> {
    let path = env.find_class(crate::gatk_path::CLASS)?;
    let loader = env
        .call_method(&path, "getClassLoader", "()Ljava/lang/ClassLoader;", &[])?
        .l()?;
    let trusted = env
        .get_static_field(
            "java/lang/invoke/MethodHandles$Lookup",
            "IMPL_LOOKUP",
            "Ljava/lang/invoke/MethodHandles$Lookup;",
        )?
        .l()?;
    let lookup = env
        .call_method(
            &trusted,
            "in",
            "(Ljava/lang/Class;)Ljava/lang/invoke/MethodHandles$Lookup;",
            &[(&path).into()],
        )?
        .l()?;
    let to_path = env.new_string("toPath")?;
    let signature = method_type(env, &loader, "()Ljava/nio/file/Path;")?;
    let target=env.call_method(&lookup,"findVirtual","(Ljava/lang/Class;Ljava/lang/String;Ljava/lang/invoke/MethodType;)Ljava/lang/invoke/MethodHandle;",&[(&path).into(),(&to_path).into(),(&signature).into()])?.l()?;
    let name = env.new_string("apply")?;
    let supplier = method_type(env, &loader, "()Ljava/util/function/Function;")?;
    let erased = method_type(env, &loader, "(Ljava/lang/Object;)Ljava/lang/Object;")?;
    let typed = method_type(
        env,
        &loader,
        "(Lorg/broadinstitute/hellbender/engine/GATKPath;)Ljava/nio/file/Path;",
    )?;
    let site=env.call_static_method("java/lang/invoke/LambdaMetafactory","metafactory","(Ljava/lang/invoke/MethodHandles$Lookup;Ljava/lang/String;Ljava/lang/invoke/MethodType;Ljava/lang/invoke/MethodType;Ljava/lang/invoke/MethodHandle;Ljava/lang/invoke/MethodType;)Ljava/lang/invoke/CallSite;",&[(&lookup).into(),(&name).into(),(&supplier).into(),(&erased).into(),(&target).into(),(&typed).into()])?.l()?;
    let factory = env
        .call_method(site, "getTarget", "()Ljava/lang/invoke/MethodHandle;", &[])?
        .l()?;
    let args = env.new_object_array(0, "java/lang/Object", JObject::null())?;
    Ok(env
        .call_method(
            factory,
            "invokeWithArguments",
            "([Ljava/lang/Object;)Ljava/lang/Object;",
            &[(&args).into()],
        )?
        .l()?)
}
fn paths<'j>(
    env: &mut JNIEnv<'j>,
    source: &JObject,
    arguments: &ReadInputArguments,
) -> HtsResult<JObject<'j>> {
    let stream = env
        .call_method(source, "stream", "()Ljava/util/stream/Stream;", &[])?
        .l()?;
    let mapper = match arguments.path_mapper.get() {
        Some(mapper) => mapper,
        None => {
            let mapper = path_mapper(env)?;
            let candidate = env.new_global_ref(mapper)?;
            arguments.path_mapper.get_or_init(|| candidate)
        }
    };
    let mapped = env
        .call_method(
            stream,
            "map",
            "(Ljava/util/function/Function;)Ljava/util/stream/Stream;",
            &[mapper.as_obj().into()],
        )?
        .l()?;
    let collector = env
        .call_static_method(
            "java/util/stream/Collectors",
            "toList",
            "()Ljava/util/stream/Collector;",
            &[],
        )?
        .l()?;
    Ok(env
        .call_method(
            mapped,
            "collect",
            "(Ljava/util/stream/Collector;)Ljava/lang/Object;",
            &[(&collector).into()],
        )?
        .l()?)
}

pub trait ReadInputArgumentCollection {
    fn arguments(&self) -> &ReadInputArguments;
    fn getReadPathSpecifiers<'j>(&self, env: &mut JNIEnv<'j>) -> HtsResult<JObject<'j>>;
    fn getReadPaths<'j>(&self, env: &mut JNIEnv<'j>) -> HtsResult<JObject<'j>> {
        let specs = self.getReadPathSpecifiers(env)?;
        paths(env, &specs,self.arguments()).at(env,Site::new("org.broadinstitute.hellbender.cmdline.argumentcollections.ReadInputArgumentCollection","getReadPaths","ReadInputArgumentCollection.java",51))
    }
    fn getReadIndexPaths<'j>(&self, env: &mut JNIEnv<'j>) -> HtsResult<Option<JObject<'j>>> {
        let Some(indices) = &self.arguments().readIndices else {
            return Ok(None);
        };
        if env.call_method(indices, "isEmpty", "()Z", &[])?.z()? {
            return Ok(None);
        }
        paths(env, indices,self.arguments()).at(env,Site::new("org.broadinstitute.hellbender.cmdline.argumentcollections.ReadInputArgumentCollection","getReadIndexPaths","ReadInputArgumentCollection.java",66)).map(Some)
    }
    fn getReadValidationStringency<'j>(&self, env: &mut JNIEnv<'j>) -> HtsResult<JObject<'j>> {
        match &self.arguments().readValidationStringency {
            Some(value) => Ok(env.new_local_ref(value)?),
            None => Ok(JObject::null()),
        }
    }
}

impl ReadInputArguments {
    pub fn new(env: &mut JNIEnv) -> HtsResult<Self> {
        use crate::read_constants as constants;
        static INIT: std::sync::Mutex<()> = std::sync::Mutex::new(());
        let _guard = INIT
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner);
        let class = match env.find_class(constants::CLASS) {
            Ok(c) => c,
            Err(e) => {
                if crate::reference_types::exception_if(env, "java/lang/NoClassDefFoundError")?
                    .is_none()
                {
                    return Err(e.into());
                }
                let loader = env
                    .call_static_method(
                        "java/lang/ClassLoader",
                        "getSystemClassLoader",
                        "()Ljava/lang/ClassLoader;",
                        &[],
                    )?
                    .l()?;
                env.define_class(
                    constants::CLASS,
                    &loader,
                    include_bytes!(concat!(env!("OUT_DIR"), "/ReadConstants.class")),
                )?
            }
        };
        let default = env
            .get_static_field(
                class,
                constants::DEFAULT_READ_VALIDATION_STRINGENCY,
                "Lhtsjdk/samtools/ValidationStringency;",
            )?
            .l()?;
        Ok(Self {
            path_mapper: std::sync::OnceLock::new(),
            readIndices: None,
            readValidationStringency: if default.is_null() {
                None
            } else {
                Some(env.new_global_ref(default)?)
            },
        })
    }

    pub fn set_read_indices(
        &mut self,
        env: &mut JNIEnv,
        raw: &[String],
        tags: &[Option<String>],
    ) -> HtsResult<()> {
        self.readIndices = Some(collectPathSpecifiers(env, readIndices.name, raw, tags)?);
        Ok(())
    }
    pub fn set_validation_stringency(
        &mut self,
        env: &mut JNIEnv,
        name: Option<&str>,
    ) -> HtsResult<()> {
        self.readValidationStringency = name
            .map(|name| -> HtsResult<GlobalRef> {
                let value = env
                    .get_static_field(
                        "htsjdk/samtools/ValidationStringency",
                        name,
                        "Lhtsjdk/samtools/ValidationStringency;",
                    )?
                    .l()?;
                Ok(env.new_global_ref(value)?)
            })
            .transpose()?;
        Ok(())
    }
}
