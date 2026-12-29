//! Project selected GATK site and genotype fields from decoded HTSJDK records.
use std::process::ExitCode;
#[cfg(not(feature = "jvm-free"))]
use std::process::ExitStatus;

#[cfg(feature = "jvm-free")]
pub fn run(args: &[String]) -> Result<(), String> {
    let result = crate::variants_to_table_native::run(args);
    let code = result.as_ref().err().map(|failure| failure.0);
    let _ = crate::variant_walker::native::report(result);
    match code {
        None | Some(0) => Ok(()),
        Some(status) => Err(format!("VariantsToTable exited with exit status: {status}")),
    }
}

#[cfg(feature = "jvm-free")]
pub fn run_cli(args: &[String]) -> ExitCode {
    crate::variant_walker::native::report(crate::variants_to_table_native::run(args))
}

#[cfg(not(feature = "jvm-free"))]
fn launch(args: &[String]) -> Result<ExitStatus, String> {
    crate::htsjdk_io::variant_command()?
        .arg("VariantsToTable")
        .args(args)
        .status()
        .map_err(|e| format!("Cannot start the variant reader: {e}"))
}
#[cfg(not(feature = "jvm-free"))]
pub fn run(args: &[String]) -> Result<(), String> {
    let status = launch(args)?;
    if status.success() {
        Ok(())
    } else {
        Err(format!("VariantsToTable exited with {status}"))
    }
}
#[cfg(not(feature = "jvm-free"))]
pub fn run_cli(args: &[String]) -> ExitCode {
    match launch(args) {
        Ok(status) => ExitCode::from(
            status
                .code()
                .and_then(|c| u8::try_from(c).ok())
                .unwrap_or(1),
        ),
        Err(e) => {
            eprintln!("{e}");
            ExitCode::FAILURE
        }
    }
}

#[cfg(feature = "htsjdk-jni")]
#[allow(non_snake_case)]
mod native {
    use crate::{
        feature_data_source,
        gatk_variant_context_utils::{isTransition, GenotypeMergeType},
        reference_types::{pending, text, Failure, HtsResult},
        simple_interval::SimpleInterval,
        variant_walker::VariantWalker,
        vcf_utils::getSortedSampleSet,
    };
    use jni::{
        objects::{
            GlobalRef, JIntArray, JLongArray, JMethodID, JObject, JObjectArray, JString, JValue,
        },
        signature::{Primitive, ReturnType},
        JNIEnv,
    };
    use std::{collections::BTreeSet, process::ExitCode};
    const OWNER: &str = "org.broadinstitute.hellbender.tools.walkers.variantutils.VariantsToTable";
    const SPLIT_MULTI_ALLELIC_LONG_NAME: &str = "split-multi-allelic";
    const SPLIT_MULTI_ALLELIC_SHORT_NAME: &str = "SMA";
    const LIST: &str = "()Ljava/util/List;";
    const ALLELE: &str = "()Lhtsjdk/variant/variantcontext/Allele;";

    #[derive(Clone, Copy)]
    enum PrimaryField {
        Genotype,
        Depth,
        Quality,
        AlleleDepths,
        Likelihoods,
    }
    struct Name {
        name: String,
        key: GlobalRef,
        primary: Option<PrimaryField>,
    }
    impl Name {
        fn new(env: &mut JNIEnv, name: String) -> HtsResult<Self> {
            let key = env.new_string(&name)?;
            let primary = match name.as_str() {
                "GT" => Some(PrimaryField::Genotype),
                "DP" => Some(PrimaryField::Depth),
                "GQ" => Some(PrimaryField::Quality),
                "AD" => Some(PrimaryField::AlleleDepths),
                "PL" => Some(PrimaryField::Likelihoods),
                _ => None,
            };
            Ok(Self {
                name,
                primary,
                key: env.new_global_ref(key)?,
            })
        }
    }
    // Compose the released HTSJDK presence check and getter with public JDK method handles.
    // Function.apply / ToLongFunction.applyAsLong provide ordinary JNI-callable entry points.
    struct GuardedFields {
        adapters: [Option<GlobalRef>; 5],
        gt_row: Option<GenotypeRow>,
        apply: JMethodID,
        batch: Option<SampleBatch>,
        as_long: JMethodID,
    }
    const MH: &str = "Ljava/lang/invoke/MethodHandle;";
    const MT: &str = "Ljava/lang/invoke/MethodType;";

    fn descriptor<'a>(
        env: &mut JNIEnv<'a>,
        text: &str,
        loader: &JObject,
    ) -> HtsResult<JObject<'a>> {
        let text = env.new_string(text)?;
        Ok(env
            .call_static_method(
                "java/lang/invoke/MethodType",
                "fromMethodDescriptorString",
                "(Ljava/lang/String;Ljava/lang/ClassLoader;)Ljava/lang/invoke/MethodType;",
                &[(&text).into(), loader.into()],
            )?
            .l()?)
    }

    fn virtual_handle<'a>(
        env: &mut JNIEnv<'a>,
        class: &JObject,
        lookup: &JObject,
        loader: &JObject,
        name: &str,
        sig: &str,
    ) -> HtsResult<JObject<'a>> {
        let mt = descriptor(env, sig, loader)?;
        let name = env.new_string(name)?;
        Ok(env
            .call_method(
                lookup,
                "findVirtual",
                format!("(Ljava/lang/Class;Ljava/lang/String;{MT}){MH}"),
                &[class.into(), (&name).into(), (&mt).into()],
            )?
            .l()?)
    }
    fn bind_arg<'a>(
        env: &mut JNIEnv<'a>,
        handle: &JObject,
        value: &JObject,
    ) -> HtsResult<JObject<'a>> {
        let args = env.new_object_array(1, "java/lang/Object", value)?;
        Ok(env
            .call_static_method(
                "java/lang/invoke/MethodHandles",
                "insertArguments",
                format!("({MH}I[Ljava/lang/Object;){MH}"),
                &[handle.into(), 1.into(), (&args).into()],
            )?
            .l()?)
    }
    // A plain GT table uses the same sorted keys and HTSJDK getters as the
    // scalar path. Keep one row of strings on the Java side until println.
    struct GenotypeRow {
        fill: GlobalRef,
        values: GlobalRef,
        delimiter: GlobalRef,
    }

    impl GenotypeRow {
        fn new(
            env: &mut JNIEnv,
            samples: &[Name],
            getter: &JObject,
            missing: &JObject,
            loader: &JObject,
            lookup: &JObject,
        ) -> HtsResult<Self> {
            let handles = "java/lang/invoke/MethodHandles";
            let size = samples.len() as i32;
            let keys = env.new_object_array(size, "java/lang/String", JObject::null())?;
            for (i, sample) in samples.iter().enumerate() {
                env.set_object_array_element(&keys, i as i32, sample.key.as_obj())?;
            }
            let values = env.new_object_array(size, "java/lang/String", JObject::null())?;
            let class = env.get_object_class(&keys)?;
            let mut element = |method: &str, array: &JObject| -> HtsResult<_> {
                let handle = env
                    .call_static_method(
                        handles,
                        method,
                        format!("(Ljava/lang/Class;){MH}"),
                        &[(&class).into()],
                    )?
                    .l()?;
                Ok(env
                    .call_method(
                        handle,
                        "bindTo",
                        format!("(Ljava/lang/Object;){MH}"),
                        &[array.into()],
                    )?
                    .l()?)
            };
            let key = element("arrayElementGetter", &keys)?;
            let store = element("arrayElementSetter", &values)?;
            let vc = env.find_class("htsjdk/variant/variantcontext/VariantContext")?;
            let find = virtual_handle(
                env,
                &vc,
                lookup,
                loader,
                "getGenotype",
                "(Ljava/lang/String;)Lhtsjdk/variant/variantcontext/Genotype;",
            )?;
            // getGenotype may return null. Do not call hasAnyAttribute in that case.
            let objects = env.find_class("java/util/Objects")?;
            let non_null = env.new_string("nonNull")?;
            let signature = descriptor(env, "(Ljava/lang/Object;)Z", loader)?;
            let present = env
                .call_method(
                    lookup,
                    "findStatic",
                    format!("(Ljava/lang/Class;Ljava/lang/String;{MT}){MH}"),
                    &[(&objects).into(), (&non_null).into(), (&signature).into()],
                )?
                .l()?;
            let predicate = descriptor(env, "(Lhtsjdk/variant/variantcontext/Genotype;)Z", loader)?;
            let present = env
                .call_method(
                    present,
                    "asType",
                    format!("({MT}){MH}"),
                    &[(&predicate).into()],
                )?
                .l()?;
            let render = env
                .call_static_method(
                    handles,
                    "guardWithTest",
                    format!("({MH}{MH}{MH}){MH}"),
                    &[(&present).into(), getter.into(), missing.into()],
                )?
                .l()?;
            let read = env
                .call_static_method(
                    handles,
                    "filterReturnValue",
                    format!("({MH}{MH}){MH}"),
                    &[(&find).into(), (&render).into()],
                )?
                .l()?;
            // Compose values[i] = render(vc.getGenotype(keys[i])). The index
            // feeds both arrays. countedLoop visits keys once in ascending order.
            let mut collect = |target: &JObject, value: &JObject| -> HtsResult<_> {
                Ok(env
                    .call_static_method(
                        handles,
                        "collectArguments",
                        format!("({MH}I{MH}){MH}"),
                        &[target.into(), 1.into(), value.into()],
                    )?
                    .l()?)
            };
            let read_at = collect(&read, &key)?;
            let write_at = collect(&store, &read_at)?;
            let order = env.new_int_array(3)?;
            env.set_int_array_region(&order, 0, &[0, 1, 0])?;
            let ty = descriptor(
                env,
                "(ILhtsjdk/variant/variantcontext/VariantContext;)V",
                loader,
            )?;
            let body = env
                .call_static_method(
                    handles,
                    "permuteArguments",
                    format!("({MH}{MT}[I){MH}"),
                    &[(&write_at).into(), (&ty).into(), (&order).into()],
                )?
                .l()?;
            let int = env
                .get_static_field("java/lang/Integer", "TYPE", "Ljava/lang/Class;")?
                .l()?;
            let count = env
                .call_static_method(
                    "java/lang/Integer",
                    "valueOf",
                    "(I)Ljava/lang/Integer;",
                    &[size.into()],
                )?
                .l()?;
            let limit = env
                .call_static_method(
                    handles,
                    "constant",
                    format!("(Ljava/lang/Class;Ljava/lang/Object;){MH}"),
                    &[(&int).into(), (&count).into()],
                )?
                .l()?;
            let fill = env
                .call_static_method(
                    handles,
                    "countedLoop",
                    format!("({MH}{MH}{MH}){MH}"),
                    &[(&limit).into(), (&JObject::null()).into(), (&body).into()],
                )?
                .l()?;
            let consumer = env.find_class("java/util/function/Consumer")?;
            let fill = env
                .call_static_method(
                    "java/lang/invoke/MethodHandleProxies",
                    "asInterfaceInstance",
                    format!("(Ljava/lang/Class;{MH})Ljava/lang/Object;"),
                    &[(&consumer).into(), (&fill).into()],
                )?
                .l()?;
            let delimiter = env.new_string("\t")?;
            Ok(Self {
                fill: env.new_global_ref(fill)?,
                values: env.new_global_ref(values)?,
                delimiter: env.new_global_ref(delimiter)?,
            })
        }

        fn render<'a>(
            &self,
            env: &mut JNIEnv<'a>,
            vc: &JObject,
            mut prefix: String,
            first: bool,
        ) -> HtsResult<JObject<'a>> {
            env.call_method(&self.fill, "accept", "(Ljava/lang/Object;)V", &[vc.into()])?;
            let gt = env
                .call_static_method(
                    "java/lang/String",
                    "join",
                    "(Ljava/lang/CharSequence;[Ljava/lang/CharSequence;)Ljava/lang/String;",
                    &[self.delimiter.as_obj().into(), self.values.as_obj().into()],
                )?
                .l()?;
            if first {
                return Ok(gt);
            }
            prefix.push('\t');
            let prefix = env.new_string(prefix)?;
            Ok(env
                .call_method(
                    prefix,
                    "concat",
                    "(Ljava/lang/String;)Ljava/lang/String;",
                    &[(&gt).into()],
                )?
                .l()?)
        }
    }
    struct SampleBatch {
        accept: JMethodID,
        consumer: GlobalRef,
        objects: GlobalRef,
        numbers: GlobalRef,
        numeric: bool,
    }
    // A worker handles one genotype at a time. Overwrite every requested slot before
    // reading it, so a missing value cannot reuse a previous sample's data.
    fn collect_sample_fields(
        env: &mut JNIEnv,
        fields: &[PrimaryField],
        getters: &[Option<GlobalRef>],
    ) -> HtsResult<SampleBatch> {
        let objects =
            env.new_object_array(fields.len() as i32, "java/lang/Object", JObject::null())?;
        let numbers = env.new_long_array(fields.len() as i32)?;
        let handles = "java/lang/invoke/MethodHandles";
        let mut chain: Option<GlobalRef> = None;
        let mut numeric = false;
        // foldArguments runs the combiner first. Prepend each getter in reverse order.
        for (index, field) in fields.iter().enumerate().rev() {
            let scalar = matches!(field, PrimaryField::Depth | PrimaryField::Quality);
            numeric |= scalar;
            let next = env.with_local_frame(16, |env| -> HtsResult<GlobalRef> {
                let buffer: &JObject = if scalar { &numbers } else { &objects };
                let class = env.get_object_class(buffer)?;
                let setter = env
                    .call_static_method(
                        handles,
                        "arrayElementSetter",
                        format!("(Ljava/lang/Class;){MH}"),
                        &[(&class).into()],
                    )?
                    .l()?;
                let slot = env
                    .call_static_method(
                        "java/lang/Integer",
                        "valueOf",
                        "(I)Ljava/lang/Integer;",
                        &[(index as i32).into()],
                    )?
                    .l()?;
                let setter = bind_arg(env, &setter, &slot)?;
                let setter = env
                    .call_method(
                        setter,
                        "bindTo",
                        format!("(Ljava/lang/Object;){MH}"),
                        &[buffer.into()],
                    )?
                    .l()?;
                let step = env
                    .call_static_method(
                        handles,
                        "filterReturnValue",
                        format!("({MH}{MH}){MH}"),
                        &[
                            getters[*field as usize]
                                .as_ref()
                                .expect("requested getter")
                                .as_obj()
                                .into(),
                            (&setter).into(),
                        ],
                    )?
                    .l()?;
                let combined = if let Some(tail) = &chain {
                    env.call_static_method(
                        handles,
                        "foldArguments",
                        format!("({MH}{MH}){MH}"),
                        &[tail.as_obj().into(), (&step).into()],
                    )?
                    .l()?
                } else {
                    step
                };
                Ok(env.new_global_ref(combined)?)
            })?;
            chain = Some(next);
        }
        let consumer = env.find_class("java/util/function/Consumer")?;
        let proxy = env
            .call_static_method(
                "java/lang/invoke/MethodHandleProxies",
                "asInterfaceInstance",
                format!("(Ljava/lang/Class;{MH})Ljava/lang/Object;"),
                &[
                    (&consumer).into(),
                    chain.as_ref().expect("nonempty projection").as_obj().into(),
                ],
            )?
            .l()?;
        Ok(SampleBatch {
            accept: env.get_method_id(&consumer, "accept", "(Ljava/lang/Object;)V")?,
            consumer: env.new_global_ref(proxy)?,
            objects: env.new_global_ref(objects)?,
            numbers: env.new_global_ref(numbers)?,
            numeric,
        })
    }
    impl GuardedFields {
        fn new(
            env: &mut JNIEnv,
            fields: &[PrimaryField],
            requested: &[Name],
            samples: &[Name],
        ) -> HtsResult<Self> {
            let class = env.find_class("htsjdk/variant/variantcontext/Genotype")?;
            let loader = env
                .call_method(&class, "getClassLoader", "()Ljava/lang/ClassLoader;", &[])?
                .l()?;
            let lookup = env
                .call_static_method(
                    "java/lang/invoke/MethodHandles",
                    "publicLookup",
                    "()Ljava/lang/invoke/MethodHandles$Lookup;",
                    &[],
                )?
                .l()?;
            let check = virtual_handle(
                env,
                &class,
                &lookup,
                &loader,
                "hasAnyAttribute",
                "(Ljava/lang/String;)Z",
            )?;
            let mut adapters = [const { None }; 5];
            let mut gt_row = None;
            let only_gt = matches!(fields, [PrimaryField::Genotype]);
            let mut getters = [const { None }; 5];
            for (slot, (name, method, sig)) in [
                ("GT", "getGenotypeString", "(Z)Ljava/lang/String;"),
                ("DP", "getDP", "()I"),
                ("GQ", "getGQ", "()I"),
                ("AD", "getAD", "()[I"),
                ("PL", "getPL", "()[I"),
            ]
            .into_iter()
            .enumerate()
            {
                if !requested.iter().any(|n| n.name == name) {
                    continue;
                }
                env.with_local_frame(96, |env| -> HtsResult<()> {
                    let key = env.new_string(name)?;
                    let predicate = bind_arg(env, &check, &key)?;
                    let mut read = virtual_handle(env, &class, &lookup, &loader, method, sig)?;
                    let numeric = matches!(name, "DP" | "GQ");
                    if name == "GT" {
                        let yes = env
                            .get_static_field("java/lang/Boolean", "TRUE", "Ljava/lang/Boolean;")?
                            .l()?;
                        read = bind_arg(env, &read, &yes)?;
                    } else if numeric {
                        let widened = descriptor(
                            env,
                            "(Lhtsjdk/variant/variantcontext/Genotype;)J",
                            &loader,
                        )?;
                        read = env
                            .call_method(
                                &read,
                                "asType",
                                format!("({MT}){MH}"),
                                &[(&widened).into()],
                            )?
                            .l()?;
                    }
                    let rt = env
                        .call_method(&read, "type", format!("(){MT}"), &[])?
                        .l()?;
                    let rt = env
                        .call_method(&rt, "returnType", "()Ljava/lang/Class;", &[])?
                        .l()?;
                    let missing = if numeric {
                        env.call_static_method(
                            "java/lang/Long",
                            "valueOf",
                            "(J)Ljava/lang/Long;",
                            &[i64::MIN.into()],
                        )?
                        .l()?
                    } else if only_gt {
                        env.new_string("NA")?.into()
                    } else {
                        JObject::null()
                    };
                    let fallback = env
                        .call_static_method(
                            "java/lang/invoke/MethodHandles",
                            "constant",
                            format!("(Ljava/lang/Class;Ljava/lang/Object;){MH}"),
                            &[(&rt).into(), (&missing).into()],
                        )?
                        .l()?;
                    let arg = env.new_object_array(1, "java/lang/Class", &class)?;
                    let fallback = env
                        .call_static_method(
                            "java/lang/invoke/MethodHandles",
                            "dropArguments",
                            format!("({MH}I[Ljava/lang/Class;){MH}"),
                            &[(&fallback).into(), 0.into(), (&arg).into()],
                        )?
                        .l()?;
                    let guard = env
                        .call_static_method(
                            "java/lang/invoke/MethodHandles",
                            "guardWithTest",
                            format!("({MH}{MH}{MH}){MH}"),
                            &[(&predicate).into(), (&read).into(), (&fallback).into()],
                        )?
                        .l()?;
                    if only_gt {
                        gt_row = Some(GenotypeRow::new(
                            env, samples, &guard, &fallback, &loader, &lookup,
                        )?);
                        return Ok(());
                    }
                    if !fields.is_empty() {
                        let ty = descriptor(
                            env,
                            "(Lhtsjdk/variant/variantcontext/Genotype;)Ljava/lang/Object;",
                            &loader,
                        )?;
                        let getter = if numeric {
                            env.new_local_ref(&guard)?
                        } else {
                            env.call_method(
                                &guard,
                                "asType",
                                format!("({MT}){MH}"),
                                &[(&ty).into()],
                            )?
                            .l()?
                        };
                        getters[slot] = Some(env.new_global_ref(getter)?);
                        return Ok(());
                    }
                    let interface = env.find_class(if numeric {
                        "java/util/function/ToLongFunction"
                    } else {
                        "java/util/function/Function"
                    })?;
                    let adapter = env
                        .call_static_method(
                            "java/lang/invoke/MethodHandleProxies",
                            "asInterfaceInstance",
                            format!("(Ljava/lang/Class;{MH})Ljava/lang/Object;"),
                            &[(&interface).into(), (&guard).into()],
                        )?
                        .l()?;
                    adapters[slot] = Some(env.new_global_ref(adapter)?);
                    Ok(())
                })?;
            }
            let batch = if fields.is_empty() || only_gt {
                None
            } else {
                Some(collect_sample_fields(env, fields, &getters)?)
            };
            Ok(Self {
                batch,
                gt_row,
                adapters,
                apply: env.get_method_id(
                    "java/util/function/Function",
                    "apply",
                    "(Ljava/lang/Object;)Ljava/lang/Object;",
                )?,
                as_long: env.get_method_id(
                    "java/util/function/ToLongFunction",
                    "applyAsLong",
                    "(Ljava/lang/Object;)J",
                )?,
            })
        }
    }
    /// Fixed HTSJDK classes loaded by this worker's JVM. Hold the classes alive with the IDs.
    struct GenotypeMethods {
        _variant_class: GlobalRef,
        _genotype_class: GlobalRef,
        get_genotype: JMethodID,
        guarded: GuardedFields,
    }

    impl GenotypeMethods {
        fn new(
            env: &mut JNIEnv,
            fields: &[PrimaryField],
            requested: &[Name],
            samples: &[Name],
        ) -> HtsResult<Self> {
            let variant = env.find_class("htsjdk/variant/variantcontext/VariantContext")?;
            let genotype = env.find_class("htsjdk/variant/variantcontext/Genotype")?;
            Ok(Self {
                _variant_class: env.new_global_ref(&variant)?,
                _genotype_class: env.new_global_ref(&genotype)?,
                get_genotype: env.get_method_id(
                    &variant,
                    "getGenotype",
                    "(Ljava/lang/String;)Lhtsjdk/variant/variantcontext/Genotype;",
                )?,
                guarded: GuardedFields::new(env, fields, requested, samples)?,
            })
        }

        fn genotype<'a>(
            &self,
            env: &mut JNIEnv<'a>,
            vc: &JObject,
            sample: &Name,
        ) -> HtsResult<JObject<'a>> {
            // SAFETY: the traversal provides a VariantContext, Name.key is a Java String,
            // and get_genotype was resolved with that parameter and a Genotype object result.
            Ok(unsafe {
                env.call_method_unchecked(
                    vc,
                    self.get_genotype,
                    ReturnType::Object,
                    &[JValue::Object(sample.key.as_obj()).as_jni()],
                )
            }?
            .l()?)
        }

        /// Return false when HTSJDK reports that the field is absent.
        fn primary(
            &self,
            env: &mut JNIEnv,
            gt: &JObject,
            field: PrimaryField,
            batch: (Option<&[i64]>, usize),
            rows: &mut Rows,
            integers: &mut Vec<i32>,
        ) -> HtsResult<bool> {
            // SAFETY: gt is a non-null Genotype returned by VariantContext.getGenotype.
            // The field selects the ID resolved above with the corresponding JNI return and argument types.
            unsafe {
                let adapter = || {
                    self.guarded.adapters[field as usize]
                        .as_ref()
                        .expect("scalar adapter")
                        .as_obj()
                };
                let args = [JValue::Object(gt).as_jni()];
                let mut object = || -> HtsResult<_> {
                    if let (Some(values), (Some(_), index)) = (&self.guarded.batch, batch) {
                        let array: &JObjectArray = values.objects.as_obj().into();
                        Ok(env.get_object_array_element(array, index as i32)?)
                    } else {
                        Ok(env
                            .call_method_unchecked(
                                adapter(),
                                self.guarded.apply,
                                ReturnType::Object,
                                &args,
                            )?
                            .l()?)
                    }
                };
                match field {
                    PrimaryField::Genotype => {
                        let string = object()?;
                        if string.is_null() {
                            return Ok(false);
                        }
                        let string = env.auto_local(JString::from(string));
                        // getGenotypeString(true) returns a String including its actual phase and symbolic-allele rules.
                        let text = env.get_string_unchecked(&string)?;
                        if let Ok(value) = text.to_str() {
                            for row in rows {
                                row.next_value().push_str(value);
                            }
                        } else {
                            add_scalar(text.into(), rows);
                        }
                    }
                    PrimaryField::Depth | PrimaryField::Quality => {
                        let value = if let (Some(numbers), index) = batch {
                            numbers[index]
                        } else {
                            env.call_method_unchecked(
                                adapter(),
                                self.guarded.as_long,
                                ReturnType::Primitive(Primitive::Long),
                                &args,
                            )?
                            .j()?
                        };
                        if value == i64::MIN {
                            return Ok(false);
                        }
                        use std::fmt::Write;
                        for row in rows {
                            write!(row.next_value(), "{value}").expect("writing to a String");
                        }
                    }
                    PrimaryField::AlleleDepths | PrimaryField::Likelihoods => {
                        let array = object()?;
                        if array.is_null() {
                            return Ok(false);
                        }
                        let array = env.auto_local(JIntArray::from(array));
                        integers.resize(env.get_array_length(&*array)? as usize, 0);
                        env.get_int_array_region(&*array, 0, integers)?;
                        use std::fmt::Write;
                        if let [row] = rows.as_mut_slice() {
                            let out = row.next_value();
                            for (index, value) in integers.iter().enumerate() {
                                if index != 0 {
                                    out.push(',');
                                }
                                write!(out, "{value}").expect("writing to a String");
                            }
                        } else if rows.len() == integers.len() {
                            for (row, value) in rows.iter_mut().zip(integers) {
                                write!(row.next_value(), "{value}").expect("writing to a String");
                            }
                        } else {
                            use std::fmt::Write;
                            let mut text = String::new();
                            for value in integers {
                                if !text.is_empty() {
                                    text.push(',');
                                }
                                write!(text, "{value}").expect("writing to a String");
                            }
                            add_scalar(text, rows);
                        }
                    }
                }
            }
            Ok(true)
        }
    }

    #[derive(Default)]
    struct VariantsToTable<'a> {
        reference: Option<&'a str>,
        fieldsToTake: Vec<Name>,
        asFieldsToTake: Vec<Name>,
        genotypeFieldsToTake: Vec<Name>,
        asGenotypeFieldsToTake: Vec<Name>,
        samples: Vec<Name>,
        genotype_methods: Option<GenotypeMethods>,
        inputHeader: Option<GlobalRef>,
        drivingVariantName: String,
        outputStream: Option<GlobalRef>,
        out: String,
        splitMultiAllelic: bool,
        moltenizeOutput: bool,
        showFiltered: bool,
        errorIfMissingData: bool,
        nRecords: i64,
    }

    fn object<'a>(
        env: &mut JNIEnv<'a>,
        obj: &JObject,
        method: &str,
        sig: &str,
    ) -> HtsResult<JObject<'a>> {
        Ok(env.call_method(obj, method, sig, &[])?.l()?)
    }
    fn is(env: &mut JNIEnv, obj: &JObject, method: &str) -> HtsResult<bool> {
        Ok(env.call_method(obj, method, "()Z", &[])?.z()?)
    }
    fn integer(env: &mut JNIEnv, obj: &JObject, method: &str) -> HtsResult<i32> {
        Ok(env.call_method(obj, method, "()I", &[])?.i()?)
    }
    fn utf8(env: &mut JNIEnv, s: JObject) -> HtsResult<String> {
        let s: JString = s.into();
        let result = env.get_string(&s)?.into();
        Ok(result)
    }
    fn for_each(
        env: &mut JNIEnv,
        collection: &JObject,
        mut f: impl FnMut(&mut JNIEnv, &JObject) -> HtsResult<()>,
    ) -> HtsResult<()> {
        let it = object(env, collection, "iterator", "()Ljava/util/Iterator;")?;
        while is(env, &it, "hasNext")? {
            env.with_local_frame(12, |env| {
                let obj = object(env, &it, "next", "()Ljava/lang/Object;")?;
                f(env, &obj)
            })?;
        }
        Ok(())
    }
    fn strings(env: &mut JNIEnv, col: &JObject, method: &str) -> HtsResult<Vec<String>> {
        let mut values = Vec::new();
        for_each(env, col, |env, item| {
            values.push(text(env, item, method)?);
            Ok(())
        })?;
        Ok(values)
    }
    fn prettyPrintObject(env: &mut JNIEnv, obj: &JObject) -> HtsResult<String> {
        if obj.is_null() {
            return Ok(String::new());
        }
        if env.is_instance_of(obj, "java/util/List")? {
            let mut parts = Vec::new();
            for_each(env, obj, |env, el| {
                parts.push(prettyPrintObject(env, el)?);
                Ok(())
            })?;
            return Ok(parts.join(","));
        }
        let cls = env.get_object_class(obj)?;
        if !is(env, cls.as_ref(), "isArray")? {
            return text(env, obj, "toString");
        }
        let reflection = "java/lang/reflect/Array";
        let n = env
            .call_static_method(
                reflection,
                "getLength",
                "(Ljava/lang/Object;)I",
                &[obj.into()],
            )?
            .i()?;
        let mut elements = Vec::with_capacity(n as usize);
        for i in 0..n {
            elements.push(env.with_local_frame(8, |env| {
                let sub = env
                    .call_static_method(
                        reflection,
                        "get",
                        "(Ljava/lang/Object;I)Ljava/lang/Object;",
                        &[obj.into(), i.into()],
                    )?
                    .l()?;
                prettyPrintObject(env, &sub)
            })?);
        }
        Ok(elements.join(","))
    }
    enum Row {
        Table { text: String, first: bool },
        Molten(Vec<String>),
    }

    impl Row {
        fn new(molten: bool) -> Self {
            if molten {
                Self::Molten(Vec::new())
            } else {
                Self::Table {
                    text: String::new(),
                    first: true,
                }
            }
        }

        fn next_value(&mut self) -> &mut String {
            match self {
                Self::Table { text, first } => {
                    if !*first {
                        text.push('\t');
                    }
                    *first = false;
                    text
                }
                Self::Molten(fields) => {
                    fields.push(String::new());
                    fields.last_mut().unwrap()
                }
            }
        }

        fn push(&mut self, value: String) {
            match self {
                Self::Table { .. } => self.next_value().push_str(&value),
                Self::Molten(fields) => fields.push(value),
            }
        }
    }
    type Rows = Vec<Row>;
    fn add_scalar(val: String, rows: &mut Rows) {
        if let Some((last, others)) = rows.split_last_mut() {
            for row in others {
                row.push(val.clone());
            }
            last.push(val);
        }
    }
    fn add_strings(values: Vec<String>, rows: &mut Rows) {
        if rows.len() != 1 && rows.len() == values.len() {
            for (row, v) in rows.iter_mut().zip(values) {
                row.push(v);
            }
        } else {
            add_scalar(values.join(","), rows);
        }
    }
    fn addFieldValue(env: &mut JNIEnv, val: &JObject, result: &mut Rows) -> HtsResult<()> {
        if result.len() != 1
            && !val.is_null()
            && env.is_instance_of(val, "java/util/List")?
            && integer(env, val, "size")? as usize == result.len()
        {
            let mut i = 0;
            for_each(env, val, |env, elt| {
                result[i].push(text(env, elt, "toString")?);
                i += 1;
                Ok(())
            })
        } else {
            add_scalar(prettyPrintObject(env, val)?, result);
            Ok(())
        }
    }
    fn java_split(s: &str) -> Vec<String> {
        if s.is_empty() {
            return vec![String::new()];
        }
        let mut values = s.split(',').map(str::to_owned).collect::<Vec<_>>();
        while values.last().is_some_and(|s| s.is_empty()) {
            values.pop();
        }
        values
    }
    fn int_array(env: &mut JNIEnv, gt: &JObject, method: &str) -> HtsResult<Vec<i32>> {
        let arr = JIntArray::from(object(env, gt, method, "()[I")?);
        let mut vals = vec![0; env.get_array_length(&arr)? as usize];
        env.get_int_array_region(&arr, 0, &mut vals)?;
        Ok(vals)
    }
    impl VariantsToTable<'_> {
        fn handleMissingData(
            &self,
            env: &mut JNIEnv,
            field: &str,
            vc: &JObject,
            rows: &mut Rows,
        ) -> HtsResult<()> {
            if self.errorIfMissingData {
                return Err(Failure(
                    2,
                    format!(
                        "Missing field {field} in vc {} at {}",
                        text(env, vc, "getSource")?,
                        text(env, vc, "toString")?
                    ),
                ));
            }
            for row in rows {
                row.next_value().push_str("NA");
            }
            Ok(())
        }
        fn createPrintStream(&self, env: &mut JNIEnv) -> HtsResult<GlobalRef> {
            let target = env.new_string(&self.out)?;
            match env.new_object(
                "java/io/PrintStream",
                "(Ljava/lang/String;)V",
                &[(&target).into()],
            ) {
                Ok(stream) => Ok(env.new_global_ref(stream)?),
                Err(jni::errors::Error::JavaException) => {
                    let err = env.exception_occurred()?;
                    env.exception_clear()?;
                    if env.is_instance_of(&err, "java/io/FileNotFoundException")? {
                        return Err(Failure(2, self.out.clone()));
                    }
                    env.throw(err)?;
                    Err(jni::errors::Error::JavaException.into())
                }
                Err(e) => Err(e.into()),
            }
        }
        fn println(&self, env: &mut JNIEnv, line: &str) -> HtsResult<()> {
            let line = env.new_string(line)?;
            env.call_method(
                self.outputStream.as_ref().expect("started table").as_obj(),
                "println",
                "(Ljava/lang/String;)V",
                &[(&line).into()],
            )?;
            Ok(())
        }
        fn createGenotypeFields(&self) -> Vec<String> {
            self.samples
                .iter()
                .flat_map(|sample| {
                    self.genotypeFieldsToTake
                        .iter()
                        .chain(&self.asGenotypeFieldsToTake)
                        .map(move |gf| format!("{}.{}", sample.name.replace(' ', "_"), gf.name))
                })
                .collect()
        }
        fn emitMoltenizedOutput(&self, env: &mut JNIEnv, record: &[String]) -> HtsResult<()> {
            let mut i = 0;
            for field in &self.fieldsToTake {
                self.println(
                    env,
                    &format!("{}\tsite\t{}\t{}", self.nRecords, field.name, record[i]),
                )?;
                i += 1;
            }
            for sample in &self.samples {
                for gf in &self.genotypeFieldsToTake {
                    self.println(
                        env,
                        &format!(
                            "{}\t{}\t{}\t{}",
                            self.nRecords,
                            sample.name.replace(' ', "_"),
                            gf.name,
                            record[i]
                        ),
                    )?;
                    i += 1;
                }
            }
            Ok(())
        }
        fn addAlleleSpecificFieldValue(
            &self,
            env: &mut JNIEnv,
            mut vals: Vec<String>,
            rows: &mut Rows,
            field: &Name,
            format: bool,
        ) -> HtsResult<()> {
            let (method, sig) = if format {
                (
                    "getFormatHeaderLine",
                    "(Ljava/lang/String;)Lhtsjdk/variant/vcf/VCFFormatHeaderLine;",
                )
            } else {
                (
                    "getInfoHeaderLine",
                    "(Ljava/lang/String;)Lhtsjdk/variant/vcf/VCFInfoHeaderLine;",
                )
            };
            let line = env
                .call_method(
                    self.inputHeader.as_ref().unwrap().as_obj(),
                    method,
                    sig,
                    &[field.key.as_obj().into()],
                )?
                .l()?;
            let count = object(
                env,
                &line,
                "getCountType",
                "()Lhtsjdk/variant/vcf/VCFHeaderLineCount;",
            )?;
            if text(env, &count, "name")? == "R" {
                if vals.is_empty() {
                    return Err(Failure(3, "fromIndex(1) > toIndex(0)".into()));
                }
                vals.remove(0);
            }
            add_strings(vals, rows);
            Ok(())
        }
        fn addGenotypeFieldsToRecords(
            &self,
            env: &mut JNIEnv,
            vc: &JObject,
            rows: &mut Rows,
        ) -> HtsResult<()> {
            let Some(methods) = &self.genotype_methods else {
                return Ok(());
            };
            if methods.guarded.gt_row.is_some() {
                return Ok(());
            }
            let mut integers = Vec::new();
            let batch = methods.guarded.batch.as_ref().filter(|_| rows.len() == 1);
            let mut numbers = vec![0i64; batch.map_or(0, |_| self.genotypeFieldsToTake.len())];
            for sample in &self.samples {
                env.with_local_frame(24, |env| -> HtsResult<()> {
                    let gt = methods.genotype(env, vc, sample)?;
                    if let Some(getter) = batch.filter(|_| !gt.is_null()) {
                        // SAFETY: the bound Consumer accepts one non-null Genotype and returns void.
                        unsafe {
                            env.call_method_unchecked(
                                &getter.consumer,
                                getter.accept,
                                ReturnType::Primitive(Primitive::Void),
                                &[JValue::Object(&gt).as_jni()],
                            )?
                        };
                        if getter.numeric {
                            let scalars: &JLongArray = getter.numbers.as_obj().into();
                            env.get_long_array_region(scalars, 0, &mut numbers)?;
                        }
                    }
                    for (fields, allele_specific) in [
                        (&self.genotypeFieldsToTake, false),
                        (&self.asGenotypeFieldsToTake, true),
                    ] {
                        for (index, gf) in fields.iter().enumerate() {
                            if let (false, Some(field)) = (allele_specific, gf.primary) {
                                if gt.is_null()
                                    || !methods.primary(
                                        env,
                                        &gt,
                                        field,
                                        (batch.map(|_| numbers.as_slice()), index),
                                        rows,
                                        &mut integers,
                                    )?
                                {
                                    self.handleMissingData(env, &gf.name, vc, rows)?;
                                }
                                continue;
                            }
                            env.with_local_frame(12, |env| -> HtsResult<()> {
                                let args = [gf.key.as_obj().into()];
                                if gt.is_null()
                                    || !env
                                        .call_method(
                                            &gt,
                                            "hasAnyAttribute",
                                            "(Ljava/lang/String;)Z",
                                            &args,
                                        )?
                                        .z()?
                                {
                                    return self.handleMissingData(env, &gf.name, vc, rows);
                                }
                                if allele_specific {
                                    if self.splitMultiAllelic && gf.name == "AD" {
                                        let vals = int_array(env, &gt, "getAD")?;
                                        let alts = vals
                                            .iter()
                                            .skip(1)
                                            .map(|ad| format!("{},{ad}", vals[0]))
                                            .collect();
                                        add_strings(alts, rows);
                                    } else if self.splitMultiAllelic {
                                        let val = env
                                            .call_method(
                                                &gt,
                                                "getExtendedAttribute",
                                                "(Ljava/lang/String;)Ljava/lang/Object;",
                                                &args,
                                            )?
                                            .l()?;
                                        let raw = text(env, &val, "toString")?;
                                        self.addAlleleSpecificFieldValue(
                                            env,
                                            java_split(&raw),
                                            rows,
                                            gf,
                                            true,
                                        )?;
                                    } else {
                                        let val = env
                                            .call_method(
                                                &gt,
                                                "getAnyAttribute",
                                                "(Ljava/lang/String;)Ljava/lang/Object;",
                                                &args,
                                            )?
                                            .l()?;
                                        let mut s = text(env, &val, "toString")?;
                                        if gf.name == "AD" {
                                            s.retain(|c| {
                                                !matches!(
                                                    c,
                                                    '[' | ']'
                                                        | ' '
                                                        | '\t'
                                                        | '\n'
                                                        | '\r'
                                                        | '\x0c'
                                                        | '\x0b'
                                                )
                                            });
                                        }
                                        add_scalar(s, rows);
                                    }
                                } else {
                                    let val = env
                                        .call_method(
                                            &gt,
                                            "getAnyAttribute",
                                            "(Ljava/lang/String;)Ljava/lang/Object;",
                                            &args,
                                        )?
                                        .l()?;
                                    if val.is_null() {
                                        self.handleMissingData(env, &gf.name, vc, rows)?;
                                    } else {
                                        addFieldValue(env, &val, rows)?;
                                    }
                                }
                                Ok(())
                            })?;
                        }
                    }
                    Ok(())
                })?;
            }
            Ok(())
        }
        fn extractFields(
            &self,
            env: &mut JNIEnv,
            vc: &JObject,
            location: &SimpleInterval,
        ) -> HtsResult<Rows> {
            let nalt = integer(env, vc, "getNAlleles")? - 1;
            let n = if self.splitMultiAllelic {
                nalt as usize
            } else {
                1
            };
            let mut rows = (0..n)
                .map(|_| Row::new(self.moltenizeOutput))
                .collect::<Rows>();
            for field in &self.fieldsToTake {
                env.with_local_frame(24, |env| -> HtsResult<()> {
                    let v = match field.name.as_str() {
                        "CHROM" => location.getContig().to_string(),
                        "POS" => location.getStart().to_string(),
                        "REF" => {
                            let a = object(env, vc, "getReference", ALLELE)?;
                            text(env, &a, "getDisplayString")?
                        }
                        "ALT" if nalt == 1 => {
                            let allele = env
                                .call_method(
                                    vc,
                                    "getAlternateAllele",
                                    "(I)Lhtsjdk/variant/variantcontext/Allele;",
                                    &[0.into()],
                                )?
                                .l()?;
                            text(env, &allele, "toString")?
                        }
                        "ALT" => {
                            let alt = object(env, vc, "getAlternateAlleles", LIST)?;
                            let values = strings(env, &alt, "toString")?;
                            if self.splitMultiAllelic {
                                add_strings(values, &mut rows);
                                return Ok(());
                            }
                            if values.is_empty() {
                                ".".into()
                            } else {
                                values.join(",")
                            }
                        }
                        "EVENTLENGTH" => {
                            let a = object(env, vc, "getReference", ALLELE)?;
                            let reference = integer(env, &a, "length")?;
                            let alt = object(env, vc, "getAlternateAlleles", LIST)?;
                            let mut longest = 0_i32;
                            for_each(env, &alt, |env, item| {
                                let delta = integer(env, item, "length")? - reference;
                                if delta.abs() > longest.abs() {
                                    longest = delta;
                                }
                                Ok(())
                            })?;
                            longest.to_string()
                        }
                        "QUAL" => {
                            let q = env.call_method(vc, "getPhredScaledQual", "()D", &[])?.d()?;
                            let s = env
                                .call_static_method(
                                    "java/lang/Double",
                                    "toString",
                                    "(D)Ljava/lang/String;",
                                    &[q.into()],
                                )?
                                .l()?;
                            utf8(env, s)?
                        }
                        "TRANSITION" => {
                            if is(env, vc, "isSNP")? && is(env, vc, "isBiallelic")? {
                                i32::from(isTransition(env, vc)?).to_string()
                            } else {
                                "-1".into()
                            }
                        }
                        "FILTER" => {
                            if is(env, vc, "isNotFiltered")? {
                                "PASS".into()
                            } else {
                                let vals = object(env, vc, "getFilters", "()Ljava/util/Set;")?;
                                strings(env, &vals, "toString")?.join(",")
                            }
                        }
                        "ID" => text(env, vc, "getID")?,
                        "HET" => integer(env, vc, "getHetCount")?.to_string(),
                        "HOM-REF" => integer(env, vc, "getHomRefCount")?.to_string(),
                        "HOM-VAR" => integer(env, vc, "getHomVarCount")?.to_string(),
                        "NO-CALL" => integer(env, vc, "getNoCallCount")?.to_string(),
                        "TYPE" => {
                            let kind = object(
                                env,
                                vc,
                                "getType",
                                "()Lhtsjdk/variant/variantcontext/VariantContext$Type;",
                            )?;
                            text(env, &kind, "toString")?
                        }
                        "VAR" => integer(env, vc, "getHetCount")?
                            .wrapping_add(integer(env, vc, "getHomVarCount")?)
                            .to_string(),
                        "NSAMPLES" => integer(env, vc, "getNSamples")?.to_string(),
                        "NCALLED" => integer(env, vc, "getNSamples")?
                            .wrapping_sub(integer(env, vc, "getNoCallCount")?)
                            .to_string(),
                        "MULTI-ALLELIC" => (nalt > 1).to_string(),
                        "SAMPLE_NAME" => {
                            let gt = env
                                .call_method(
                                    vc,
                                    "getGenotype",
                                    "(I)Lhtsjdk/variant/variantcontext/Genotype;",
                                    &[0.into()],
                                )?
                                .l()?;
                            text(env, &gt, "getSampleName")?
                        }
                        _ => {
                            if env
                                .call_method(
                                    vc,
                                    "hasAttribute",
                                    "(Ljava/lang/String;)Z",
                                    &[field.key.as_obj().into()],
                                )?
                                .z()?
                            {
                                let attr = env
                                    .call_method(
                                        vc,
                                        "getAttribute",
                                        "(Ljava/lang/String;)Ljava/lang/Object;",
                                        &[field.key.as_obj().into()],
                                    )?
                                    .l()?;
                                return addFieldValue(env, &attr, &mut rows);
                            }
                            if let Some(prefix) = field.name.strip_suffix('*') {
                                let attrs = object(env, vc, "getAttributes", "()Ljava/util/Map;")?;
                                let entries = object(env, &attrs, "entrySet", "()Ljava/util/Set;")?;
                                let mut found = BTreeSet::new();
                                for_each(env, &entries, |env, entry| {
                                    let key = object(env, entry, "getKey", "()Ljava/lang/Object;")?;
                                    if utf8(env, key)?.starts_with(prefix) {
                                        let value =
                                            object(env, entry, "getValue", "()Ljava/lang/Object;")?;
                                        found.insert(
                                            text(env, &value, "toString")?
                                                .encode_utf16()
                                                .collect::<Vec<_>>(),
                                        );
                                    }
                                    Ok(())
                                })?;
                                if found.is_empty() {
                                    "NA".into()
                                } else {
                                    found
                                        .into_iter()
                                        .map(|s| String::from_utf16_lossy(&s))
                                        .collect::<Vec<_>>()
                                        .join(",")
                                }
                            } else {
                                return self.handleMissingData(env, &field.name, vc, &mut rows);
                            }
                        }
                    };
                    add_scalar(v, &mut rows);
                    Ok(())
                })?;
            }
            for field in &self.asFieldsToTake {
                env.with_local_frame(12, |env| -> HtsResult<()> {
                    let key = field.key.as_obj();
                    if !env
                        .call_method(vc, "hasAttribute", "(Ljava/lang/String;)Z", &[key.into()])?
                        .z()?
                    {
                        return self.handleMissingData(env, &field.name, vc, &mut rows);
                    }
                    let default = env.new_string(".")?;
                    let val = env
                        .call_method(
                            vc,
                            "getAttributeAsString",
                            "(Ljava/lang/String;Ljava/lang/String;)Ljava/lang/String;",
                            &[key.into(), (&default).into()],
                        )?
                        .l()?;
                    let raw = utf8(env, val)?.replace(['[', ']'], "");
                    if self.splitMultiAllelic {
                        self.addAlleleSpecificFieldValue(
                            env,
                            java_split(&raw),
                            &mut rows,
                            field,
                            false,
                        )?;
                    } else {
                        add_scalar(raw, &mut rows);
                    }
                    Ok(())
                })?;
            }
            self.addGenotypeFieldsToRecords(env, vc, &mut rows)?;
            Ok(rows)
        }
    }
    impl VariantWalker for VariantsToTable<'_> {
        fn genomicsDBOptions(&self) -> Option<feature_data_source::GenomicsDBOptions<'_>> {
            Some(feature_data_source::GenomicsDBOptions {
                reference: self.reference,
                ..Default::default()
            })
        }

        fn onTraversalStart(&mut self, env: &mut JNIEnv, header: &JObject) -> HtsResult<()> {
            self.inputHeader = Some(env.new_global_ref(header)?);
            self.outputStream = Some(self.createPrintStream(env)?);
            if self.fieldsToTake.is_empty()
                && self.asFieldsToTake.is_empty()
                && self.genotypeFieldsToTake.is_empty()
                && self.asGenotypeFieldsToTake.is_empty()
            {
                crate::logging_utils::log(
                    env,
                    OWNER,
                    "warn",
                    "No fields were specified. All fields declared in the VCF header will be included in the output table.",
                )?;
                let info = object(
                    env,
                    header,
                    "getInfoHeaderLines",
                    "()Ljava/util/Collection;",
                )?;
                for k in ["CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER"] {
                    self.fieldsToTake.push(Name::new(env, k.into())?);
                }
                for name in strings(env, &info, "getID")? {
                    self.fieldsToTake.push(Name::new(env, name)?);
                }
                let format = object(
                    env,
                    header,
                    "getFormatHeaderLines",
                    "()Ljava/util/Collection;",
                )?;
                for name in strings(env, &format, "getID")? {
                    let f = Name::new(env, name)?;
                    if f.name == "GT" {
                        self.genotypeFieldsToTake.insert(0, f);
                    } else {
                        self.genotypeFieldsToTake.push(f);
                    }
                }
            }
            if !self.genotypeFieldsToTake.is_empty() || !self.asGenotypeFieldsToTake.is_empty() {
                let track = env.new_string(&self.drivingVariantName)?;
                let headers = env
                    .call_static_method(
                        "java/util/Collections",
                        "singletonMap",
                        "(Ljava/lang/Object;Ljava/lang/Object;)Ljava/util/Map;",
                        &[(&track).into(), header.into()],
                    )?
                    .l()?;
                let samples =
                    getSortedSampleSet(env, &headers, Some(GenotypeMergeType::REQUIRE_UNIQUE))?;
                for sample in strings(env, &samples, "toString")? {
                    self.samples.push(Name::new(env, sample)?);
                }
                let grouped = if !self.errorIfMissingData
                    && !self.moltenizeOutput
                    && self.asGenotypeFieldsToTake.is_empty()
                    && !self.splitMultiAllelic
                    && self.asFieldsToTake.is_empty()
                    && (1..=64).contains(&self.genotypeFieldsToTake.len())
                    && self.samples.len() >= 2
                {
                    self.genotypeFieldsToTake
                        .iter()
                        .map(|field| field.primary)
                        .collect::<Option<Vec<_>>>()
                        .unwrap_or_default()
                } else {
                    Vec::new()
                };
                if !self.samples.is_empty() {
                    let grouped = match grouped.as_slice() {
                        [PrimaryField::Genotype] => &grouped[..],
                        [_] => &[],
                        fields => fields,
                    };
                    self.genotype_methods = Some(GenotypeMethods::new(
                        env,
                        grouped,
                        &self.genotypeFieldsToTake,
                        &self.samples,
                    )?);
                }
                if self.samples.is_empty() {
                    self.genotypeFieldsToTake.clear();
                    self.asGenotypeFieldsToTake.clear();
                    crate::logging_utils::log(
                        env,
                        OWNER,
                        "warn",
                        "There are no samples - the genotype fields will be ignored",
                    )?;
                    if self.fieldsToTake.is_empty() && self.asFieldsToTake.is_empty() {
                        return Err(Failure(
                            2,
                            "There are no samples and no fields - no output will be produced"
                                .into(),
                        ));
                    }
                }
            }
            if self.asGenotypeFieldsToTake.is_empty()
                && self.asFieldsToTake.is_empty()
                && !self.splitMultiAllelic
            {
                crate::logging_utils::log(
                    env,
                    OWNER,
                    "warn",
                    &format!("Allele-specific fields will only be split if splitting multi-allelic variants is specified (`--{SPLIT_MULTI_ALLELIC_LONG_NAME}` or `-{SPLIT_MULTI_ALLELIC_SHORT_NAME}`"),
                )?;
            }
            let title = if self.moltenizeOutput {
                "RecordID\tSample\tVariable\tValue".into()
            } else {
                let mut cols = self
                    .fieldsToTake
                    .iter()
                    .chain(&self.asFieldsToTake)
                    .map(|f| f.name.clone())
                    .collect::<Vec<_>>();
                cols.extend(self.createGenotypeFields());
                cols.join("\t")
            };
            self.println(env, &title)
        }
        fn apply(&mut self, env: &mut JNIEnv, vc: &JObject, loc: &SimpleInterval) -> HtsResult<()> {
            if self.showFiltered || is(env, vc, "isNotFiltered")? {
                self.nRecords = self.nRecords.wrapping_add(1);
                for row in self.extractFields(env, vc, loc)? {
                    match row {
                        Row::Table { text, first } => {
                            if let Some(gt) = self
                                .genotype_methods
                                .as_ref()
                                .and_then(|m| m.guarded.gt_row.as_ref())
                            {
                                let line = gt.render(env, vc, text, first)?;
                                env.call_method(
                                    self.outputStream.as_ref().expect("started table").as_obj(),
                                    "println",
                                    "(Ljava/lang/String;)V",
                                    &[(&line).into()],
                                )?;
                            } else {
                                self.println(env, &text)?;
                            }
                        }
                        Row::Molten(fields) => self.emitMoltenizedOutput(env, &fields)?,
                    }
                }
            }
            Ok(())
        }
    }
    fn execute(
        env: &mut JNIEnv,
        argv: &[impl AsRef<std::ffi::OsStr>],
        conditional: &mut bool,
    ) -> HtsResult<()> {
        use crate::command_line_program::Cardinality::{Bool, ManyOptional};
        use crate::variant_walker::arguments::{arg, parse_tool};
        let fields = [
            arg("fields", "F", "String", ManyOptional),
            arg("genotype-fields", "GF", "String", ManyOptional),
            arg("asFieldsToTake", "ASF", "String", ManyOptional),
            arg("asGenotypeFieldsToTake", "ASGF", "String", ManyOptional),
            arg("show-filtered", "raw", "Boolean", Bool),
            arg(
                SPLIT_MULTI_ALLELIC_LONG_NAME,
                SPLIT_MULTI_ALLELIC_SHORT_NAME,
                "Boolean",
                Bool,
            ),
            arg("moltenize", "moltenize", "Boolean", Bool),
            arg("error-if-missing-data", "EMD", "Boolean", Bool),
            crate::gatk_tool::addOutputVCFCommandLine,
        ];
        let mut opts = VariantsToTable::default();
        let Some(arguments) = parse_tool(
            env,
            "VariantsToTable",
            argv,
            false,
            conditional,
            &fields,
            |env, field, values| {
                let enabled = values
                    .first()
                    .is_some_and(|v| v.eq_ignore_ascii_case("true"));
                let names = match field.name {
                    // This inherited switch only affects VCF writers. Tables have no VCF header.
                    "add-output-vcf-command-line" => return Ok(true),
                    "fields" => &mut opts.fieldsToTake,
                    "genotype-fields" => &mut opts.genotypeFieldsToTake,
                    "asFieldsToTake" => &mut opts.asFieldsToTake,
                    "asGenotypeFieldsToTake" => &mut opts.asGenotypeFieldsToTake,
                    "show-filtered" => {
                        opts.showFiltered = enabled;
                        return Ok(true);
                    }
                    SPLIT_MULTI_ALLELIC_LONG_NAME => {
                        opts.splitMultiAllelic = enabled;
                        return Ok(true);
                    }
                    "moltenize" => {
                        opts.moltenizeOutput = enabled;
                        return Ok(true);
                    }
                    "error-if-missing-data" => {
                        opts.errorIfMissingData = enabled;
                        return Ok(true);
                    }
                    _ => return Ok(false),
                };
                for value in values {
                    names.push(Name::new(env, value.clone())?);
                }
                Ok(true)
            },
        )?
        else {
            return Ok(());
        };
        opts.reference = arguments.reference.as_deref();
        let input = arguments.input()?;
        opts.out = arguments.output.clone().unwrap_or_default();
        opts.drivingVariantName = crate::variant_walker::DRIVING_VARIANT_FILE.to_owned();
        let intervals = &arguments.intervals;
        let result = if let Some(reference) = arguments.reference.as_deref() {
            crate::reference_file_source::with_reference(env, reference, |env, reader| {
                let dictionary = crate::reference_types::dictionary(env, reader)?;
                feature_data_source::iterator_with_reference(
                    env,
                    input,
                    intervals,
                    &mut opts,
                    &dictionary,
                    arguments.disable_validation,
                )
            })
        } else {
            feature_data_source::iterator(env, input, intervals, &mut opts)
        }
        .map_err(|error| pending(env, error));
        if let Some(out) = opts.outputStream {
            env.call_method(out.as_obj(), "close", "()V", &[])?;
        }
        result
    }
    pub fn run_worker(env: &mut JNIEnv, args: &[String]) -> ExitCode {
        run_worker_os(env, args)
    }
    pub fn run_worker_os(env: &mut JNIEnv, args: &[impl AsRef<std::ffi::OsStr>]) -> ExitCode {
        let mut conditional = true;
        match execute(env, args, &mut conditional) {
            Ok(()) => ExitCode::SUCCESS,
            Err(err) => {
                crate::command_line_program::report(env, "VariantsToTable", err, conditional)
            }
        }
    }
}
#[cfg(feature = "htsjdk-jni")]
pub use native::{run_worker, run_worker_os};
