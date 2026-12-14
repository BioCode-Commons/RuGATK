//! JNI for the optional GATK 4.7.0.0 BQSR command integration.
use gatk_rs::{base_recalibrator as base, bqsr_read_transformer as transformer};
use jni::{
    errors::Result,
    objects::{JClass, JObject, JObjectArray},
    sys::{jboolean, jbyte, jdouble, jobject},
    JNIEnv,
};
use std::cell::RefCell;
macro_rules! gatk {
    ($name:literal) => {
        concat!("org/broadinstitute/hellbender/", $name)
    };
}
macro_rules! ty {
    ($name:literal) => {
        concat!("Lorg/broadinstitute/hellbender/", $name, ";")
    };
}
const BASE: &str = gatk!("tools/walkers/bqsr/BaseRecalibrator");
const ENGINE: &str = ty!("utils/recalibration/BaseRecalibrationEngine");
const ARGS: &str = ty!("utils/recalibration/RecalibrationArgumentCollection");
const REFERENCE: &str = ty!("engine/ReferenceDataSource");
const LOGGER: &str = "Lorg/apache/logging/log4j/Logger;";

fn finish<T: Default>(env: &mut JNIEnv, result: Result<T>) -> T {
    match result {
        Ok(value) => value,
        Err(error) => {
            if !env.exception_check().unwrap_or(true) {
                let _ = env.throw_new("java/lang/IllegalStateException", error.to_string());
            }
            T::default()
        }
    }
}

struct Walker<'a, 'j> {
    env: &'a mut JNIEnv<'j>,
    tool: JObject<'j>,
    line: &'a mut i32,
}
impl<'j> Walker<'_, 'j> {
    fn args(&mut self) -> Result<JObject<'j>> {
        self.env.get_field(&self.tool, "recalArgs", ARGS)?.l()
    }
    fn engine(&mut self) -> Result<JObject<'j>> {
        self.env
            .get_field(&self.tool, "recalibrationEngine", ENGINE)?
            .l()
    }
    fn header(&mut self) -> Result<JObject<'j>> {
        self.env
            .call_method(
                &self.tool,
                "getHeaderForReads",
                "()Lhtsjdk/samtools/SAMFileHeader;",
                &[],
            )?
            .l()
    }
    fn logger(&mut self) -> Result<JObject<'j>> {
        self.env.get_static_field(BASE, "logger", LOGGER)?.l()
    }
}

impl<'j> base::Walker for Walker<'_, 'j> {
    type Error = jni::errors::Error;
    type Read = JObject<'j>;
    type Features = JObject<'j>;
    fn apply_forced_platform(&mut self) -> Result<()> {
        *self.line = 142;
        let args = self.args()?;
        let forced = self
            .env
            .get_field(&args, "FORCE_PLATFORM", "Ljava/lang/String;")?
            .l()?;
        if !forced.is_null() {
            self.env.set_field(
                &args,
                "DEFAULT_PLATFORM",
                "Ljava/lang/String;",
                (&forced).into(),
            )?;
        }
        Ok(())
    }
    fn warn_on_non_illumina_read_groups(&mut self) -> Result<()> {
        *self.line = 146;
        let header = self.header()?;
        let log = self.logger()?;
        self.env.call_static_method(
            gatk!("utils/Utils"),
            "warnOnNonIlluminaReadGroups",
            "(Lhtsjdk/samtools/SAMFileHeader;Lorg/apache/logging/log4j/Logger;)V",
            &[(&header).into(), (&log).into()],
        )?;
        Ok(())
    }
    fn create_engine(&mut self) -> Result<()> {
        *self.line = 148;
        let args = self.args()?;
        let header = self.header()?;
        let obj = self.env.new_object(
            gatk!("utils/recalibration/BaseRecalibrationEngine"),
            concat!(
                "(",
                ty!("utils/recalibration/RecalibrationArgumentCollection"),
                "Lhtsjdk/samtools/SAMFileHeader;)V"
            ),
            &[(&args).into(), (&header).into()],
        )?;
        self.env
            .set_field(&self.tool, "recalibrationEngine", ENGINE, (&obj).into())
    }
    fn log_covariates(&mut self) -> Result<()> {
        *self.line = 149;
        let engine = self.engine()?;
        self.env
            .call_method(&engine, "logCovariatesUsed", "()V", &[])?;
        Ok(())
    }
    fn open_reference(&mut self) -> Result<()> {
        *self.line = 150;
        let args = self
            .env
            .get_field(
                &self.tool,
                "referenceArguments",
                ty!("cmdline/argumentcollections/ReferenceInputArgumentCollection"),
            )?
            .l()?;
        let path = self
            .env
            .call_method(args, "getReferencePath", "()Ljava/nio/file/Path;", &[])?
            .l()?;
        let reference = self
            .env
            .call_static_method(
                gatk!("engine/ReferenceDataSource"),
                "of",
                concat!("(Ljava/nio/file/Path;)", ty!("engine/ReferenceDataSource")),
                &[(&path).into()],
            )?
            .l()?;
        self.env.set_field(
            &self.tool,
            "referenceDataSource",
            REFERENCE,
            (&reference).into(),
        )
    }
    fn process_read(&mut self, read: Self::Read, features: Self::Features) -> Result<()> {
        *self.line = 189;
        let engine = self.engine()?;
        let reference = self
            .env
            .get_field(&self.tool, "referenceDataSource", REFERENCE)?
            .l()?;
        let known = self
            .env
            .get_field(&self.tool, "knownSites", "Ljava/util/List;")?
            .l()?;
        let sites = self
            .env
            .call_method(
                features,
                "getValues",
                "(Ljava/util/Collection;)Ljava/util/List;",
                &[(&known).into()],
            )?
            .l()?;
        self.env.call_method(
            &engine,
            "processRead",
            concat!(
                "(",
                ty!("utils/read/GATKRead"),
                ty!("engine/ReferenceDataSource"),
                "Ljava/lang/Iterable;)V"
            ),
            &[(&read).into(), (&reference).into(), (&sites).into()],
        )?;
        Ok(())
    }
    fn finalize_data(&mut self) -> Result<()> {
        *self.line = 194;
        let engine = self.engine()?;
        self.env.call_method(engine, "finalizeData", "()V", &[])?;
        Ok(())
    }
    fn info(&mut self, message: &str) -> Result<()> {
        *self.line = match message {
            "Calculating quantized quality scores..." => 196,
            "Writing recalibration report..." => 199,
            "...done!" => 201,
            _ => 203,
        };
        let log = self.logger()?;
        let msg = self.env.new_string(message)?;
        self.env
            .call_method(log, "info", "(Ljava/lang/String;)V", &[(&msg).into()])?;
        Ok(())
    }
    fn quantize_quality_scores(&mut self) -> Result<()> {
        *self.line = 197;
        self.env
            .call_method(&self.tool, "quantizeQualityScores", "()V", &[])?;
        Ok(())
    }
    fn generate_report(&mut self) -> Result<()> {
        *self.line = 200;
        self.env
            .call_method(&self.tool, "generateReport", "()V", &[])?;
        Ok(())
    }
    fn num_reads_processed(&mut self) -> Result<i64> {
        *self.line = 203;
        let engine = self.engine()?;
        self.env
            .call_method(engine, "getNumReadsProcessed", "()J", &[])?
            .j()
    }
}

#[no_mangle]
pub extern "system" fn Java_org_broadinstitute_hellbender_rust_Bqsr_requiresReference(
    _: JNIEnv,
    _: JClass,
    _: JObject,
) -> jboolean {
    base::requiresReference().into()
}
#[no_mangle]
pub extern "system" fn Java_org_broadinstitute_hellbender_rust_Bqsr_bqsrFilters(
    mut env: JNIEnv,
    _: JClass,
) -> jobject {
    let result = (|| -> Result<jobject> {
        let cls = gatk!("engine/filters/ReadFilterLibrary");
        let list = env.new_object("java/util/ArrayList", "(I)V", &[6.into()])?;
        for (name, ty) in base::getBQSRSpecificReadFilterList().iter().zip([
            "MappingQualityNotZero",
            "MappingQualityAvailable",
            "Mapped",
            "NotSecondaryAlignment",
            "NotDuplicate",
            "PassesVendorQualityCheck",
        ]) {
            let filter = env
                .get_static_field(cls, *name, format!("L{cls}${ty}ReadFilter;"))?
                .l()?;
            env.call_method(&list, "add", "(Ljava/lang/Object;)Z", &[(&filter).into()])?;
        }
        Ok(list.into_raw())
    })();
    finish(&mut env, result)
}
#[no_mangle]
pub extern "system" fn Java_org_broadinstitute_hellbender_rust_Bqsr_baseStart<'j>(
    mut env: JNIEnv<'j>,
    _: JClass,
    tool: JObject<'j>,
) {
    let mut line = 142;
    let result = base::onTraversalStart(&mut Walker {
        env: &mut env,
        line: &mut line,
        tool,
    });
    if result.is_err() {
        stack::restore(&mut env, "baseStart", line);
    }
    finish(&mut env, result)
}
#[no_mangle]
pub extern "system" fn Java_org_broadinstitute_hellbender_rust_Bqsr_baseApply<'j>(
    mut env: JNIEnv<'j>,
    _: JClass,
    tool: JObject<'j>,
    read: JObject<'j>,
    _: JObject,
    features: JObject<'j>,
) {
    let mut line = 189;
    let result = base::apply(
        &mut Walker {
            env: &mut env,
            line: &mut line,
            tool,
        },
        read,
        features,
    );
    if result.is_err() {
        stack::restore(&mut env, "baseApply", line);
    }
    finish(&mut env, result)
}
#[no_mangle]
pub extern "system" fn Java_org_broadinstitute_hellbender_rust_Bqsr_baseSuccess<'j>(
    mut env: JNIEnv<'j>,
    _: JClass,
    tool: JObject<'j>,
) -> jobject {
    let mut line = 194;
    let result = base::onTraversalSuccess(&mut Walker {
        env: &mut env,
        line: &mut line,
        tool,
    })
    .and_then(|s| env.new_string(s).map(|j| j.into_raw()));
    if result.is_err() {
        stack::restore(&mut env, "baseSuccess", line);
    }
    finish(&mut env, result)
}
struct DatumFields {
    _class: jni::objects::GlobalRef,
    empirical: jni::objects::JFieldID,
    calculate: jni::objects::JMethodID,
}
fn empirical(env: &mut JNIEnv, datum: &JObject, prior: f64) -> Result<Option<f64>> {
    use jni::signature::{Primitive, ReturnType};
    static FIELDS: std::sync::OnceLock<DatumFields> = std::sync::OnceLock::new();
    if datum.is_null() {
        return Ok(None);
    }
    if FIELDS.get().is_none() {
        let class = env.get_object_class(datum)?;
        let fields = DatumFields {
            empirical: env.get_field_id(&class, "empiricalQuality", "I")?,
            calculate: env.get_method_id(&class, "calcEmpiricalQuality", "(D)V")?,
            _class: env.new_global_ref(class)?,
        };
        let _ = FIELDS.set(fields);
    }
    let fields = FIELDS.get().expect("cache initialized");
    let int = ReturnType::Primitive(Primitive::Int);
    let quality = env
        .get_field_unchecked(datum, fields.empirical, int.clone())?
        .i()?;
    gatk_rs::recal_datum::getEmpiricalQuality(quality, prior, |p| {
        // The final RecalDatum class is retained beside the verified private (D)V ID.
        unsafe {
            env.call_method_unchecked(
                datum,
                fields.calculate,
                ReturnType::Primitive(Primitive::Void),
                &[jni::sys::jvalue { d: p }],
            )?;
        }
        env.get_field_unchecked(datum, fields.empirical, int)?.i()
    })
    .map(Some)
}
#[no_mangle]
pub extern "system" fn Java_org_broadinstitute_hellbender_rust_Bqsr_boundedQuality(
    _: JNIEnv,
    _: JClass,
    _: JObject,
    quality: jdouble,
) -> jbyte {
    transformer::getBoundedIntegerQual(quality)
}
#[no_mangle]
pub extern "system" fn Java_org_broadinstitute_hellbender_rust_Bqsr_hierarchicalQuality(
    mut env: JNIEnv,
    _: JClass,
    prior: jdouble,
    rg: JObject,
    q: JObject,
    special: JObjectArray,
) -> jdouble {
    let result = {
        let e = RefCell::new(&mut env);
        transformer::hierarchicalBayesianQualityEstimate(
            prior,
            |p| empirical(&mut e.borrow_mut(), &rg, p),
            |p| empirical(&mut e.borrow_mut(), &q, p),
            |p, add| {
                let mut env = e.borrow_mut();
                for i in 0..env.get_array_length(&special)? {
                    let datum = env.get_object_array_element(&special, i)?;
                    if let Some(v) = empirical(&mut env, &datum, p)? {
                        add(v);
                    }
                    env.delete_local_ref(datum)?;
                }
                Ok(())
            },
        )
    };
    finish(&mut env, result)
}
mod matrix;
mod stack;
