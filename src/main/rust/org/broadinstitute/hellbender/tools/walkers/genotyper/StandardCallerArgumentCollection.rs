//! StandardCallerArgumentCollection in GATK 4.7.0.0.
#![allow(non_snake_case)]
use crate::{
    genotype_calculation_argument_collection::GenotypeCalculationArgumentCollection,
    instance_method::invoke, output_mode::OutputMode, reference_types::HtsResult,
};
use jni::{
    objects::{GlobalRef, JObject},
    JNIEnv,
};

pub const DEFAULT_CONTAMINATION_FRACTION: f64 = 0.0;

#[derive(Clone)]
pub struct StandardCallerArgumentCollection<'a> {
    pub genotypeArgs: GenotypeCalculationArgumentCollection<'a>,
    pub CONTAMINATION_FRACTION: f64,
    pub CONTAMINATION_FRACTION_FILE: Option<GlobalRef>,
    sampleContamination: Option<GlobalRef>,
    mapHasContaminationSet: bool,
    pub outputMode: OutputMode,
    pub annotateAllSitesWithPLs: bool,
}
impl Default for StandardCallerArgumentCollection<'_> {
    fn default() -> Self {
        Self {
            genotypeArgs: Default::default(),
            CONTAMINATION_FRACTION: DEFAULT_CONTAMINATION_FRACTION,
            CONTAMINATION_FRACTION_FILE: None,
            sampleContamination: None,
            mapHasContaminationSet: false,
            outputMode: OutputMode::EMIT_VARIANTS_ONLY,
            annotateAllSitesWithPLs: false,
        }
    }
}
impl<'a> StandardCallerArgumentCollection<'a> {
    pub(crate) fn withGenotypeArgs(
        genotypeArgs: GenotypeCalculationArgumentCollection<'a>,
        outputMode: OutputMode,
    ) -> Self {
        Self {
            genotypeArgs,
            outputMode,
            ..Self::default()
        }
    }
    pub fn copyStandardCallerArgsFrom(&mut self, env: &mut JNIEnv, other: &Self) -> HtsResult<()> {
        self.genotypeArgs = other.genotypeArgs.clone();
        self.CONTAMINATION_FRACTION = other.CONTAMINATION_FRACTION;
        self.CONTAMINATION_FRACTION_FILE = match &other.CONTAMINATION_FRACTION_FILE {
            Some(file) => Some(env.with_local_frame(6, |env| -> HtsResult<_> {
                let path = invoke!(
                    env,
                    file.as_obj(),
                    "getAbsolutePath",
                    "()Ljava/lang/String;",
                    &[]
                )?
                .l()?;
                let copy =
                    env.new_object("java/io/File", "(Ljava/lang/String;)V", &[(&path).into()])?;
                Ok(env.new_global_ref(copy)?)
            })?),
            None => None,
        };
        // In particular, a null source map leaves an existing map unchanged.
        if let Some(map) = &other.sampleContamination {
            self.setSampleContamination(env, map.as_obj())?;
        }
        self.outputMode = other.outputMode;
        self.annotateAllSitesWithPLs = other.annotateAllSitesWithPLs;
        Ok(())
    }
    pub fn isSampleContaminationPresent(&self) -> bool {
        Self::contaminationFractionIsSet(self.CONTAMINATION_FRACTION) || self.mapHasContaminationSet
    }
    pub fn getSampleContamination<'j>(&mut self, env: &mut JNIEnv<'j>) -> HtsResult<JObject<'j>> {
        if self.sampleContamination.is_none() {
            let empty = env
                .call_static_method(
                    "java/util/Collections",
                    "emptyMap",
                    "()Ljava/util/Map;",
                    &[],
                )?
                .l()?;
            let empty = env.auto_local(empty);
            self.setSampleContamination(env, &empty)?;
        }
        let map = self
            .sampleContamination
            .as_ref()
            .expect("initialized above");
        Ok(env
            .call_static_method(
                "java/util/Collections",
                "unmodifiableMap",
                "(Ljava/util/Map;)Ljava/util/Map;",
                &[map.as_obj().into()],
            )?
            .l()?)
    }
    pub fn setSampleContamination(&mut self, env: &mut JNIEnv, other: &JObject) -> HtsResult<()> {
        env.with_local_frame(16, |env| -> HtsResult<()> {
            let default = env
                .call_static_method(
                    "java/lang/Double",
                    "valueOf",
                    "(D)Ljava/lang/Double;",
                    &[self.CONTAMINATION_FRACTION.into()],
                )?
                .l()?;
            let map = env.new_object(
                "org/apache/commons/collections4/map/DefaultedMap",
                "(Ljava/lang/Object;)V",
                &[(&default).into()],
            )?;
            self.sampleContamination = Some(env.new_global_ref(&map)?);
            invoke!(env, &map, "putAll", "(Ljava/util/Map;)V", &[other.into()])?;
            self.mapHasContaminationSet = Self::contaminationIsPresentInMap(env, &map)?;
            Ok(())
        })
    }
    fn contaminationFractionIsSet(fraction: f64) -> bool {
        !fraction.is_nan() && fraction > 0.0
    }
    fn contaminationIsPresentInMap(env: &mut JNIEnv, map: &JObject) -> HtsResult<bool> {
        if map.is_null() {
            return Ok(false);
        }
        let entries = invoke!(env, map, "entrySet", "()Ljava/util/Set;", &[])?.l()?;
        let it = invoke!(env, &entries, "iterator", "()Ljava/util/Iterator;", &[])?.l()?;
        while invoke!(env, &it, "hasNext", "()Z", &[])?.z()? {
            let entry = invoke!(env, &it, "next", "()Ljava/lang/Object;", &[])?.l()?;
            let entry = env.auto_local(entry);
            let value = invoke!(env, &entry, "getValue", "()Ljava/lang/Object;", &[])?.l()?;
            let value = env.auto_local(value);
            if value.is_null() {
                env.throw_new("java/lang/NullPointerException","Cannot invoke \"java.lang.Double.doubleValue()\" because the return value of \"java.util.Map$Entry.getValue()\" is null")?;
                return Err(jni::errors::Error::JavaException.into());
            }
            if Self::contaminationFractionIsSet(
                invoke!(env, &value, "doubleValue", "()D", &[])?.d()?,
            ) {
                return Ok(true);
            }
        }
        Ok(false)
    }
}
