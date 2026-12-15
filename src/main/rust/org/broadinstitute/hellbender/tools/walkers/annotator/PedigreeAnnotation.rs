//! Shared PedigreeAnnotation inputs. A pedigree is opened lazily by the
//! annotation engine, not when the command line is bound.
#![allow(non_snake_case)]
use crate::reference_types::HtsResult;
use jni::{objects::JObject, JNIEnv};

// GATKAnnotationPluginDescriptor renders examples in the discovery map's order.
pub(crate) const ANNOTATIONS: &[&str] = &[
    "InbreedingCoeff",
    "ExcessHet",
    "PossibleDeNovo",
    "TransmittedSingleton",
];

#[derive(Default)]
pub struct PedigreeAnnotation {
    founderIds: Vec<String>,
    pedigreeFile: Option<String>,
    hasAddedPedigreeFounders: bool,
}

impl PedigreeAnnotation {
    pub fn setFounderIds(&mut self, ids: &[String]) {
        self.founderIds = ids.to_vec();
        self.hasAddedPedigreeFounders = false;
    }
    pub fn setPedigreeFile(&mut self, file: Option<String>) {
        self.pedigreeFile = file;
        self.hasAddedPedigreeFounders = false;
    }
    pub fn getPedigreeFile(&self) -> Option<&str> {
        self.pedigreeFile.as_deref()
    }
    pub fn founderIds(&self) -> &[String] {
        &self.founderIds
    }
    /// The caller supplies the strict SampleDBBuilder loader. Defer opening
    /// a PED until the first variant and retry after a failed load.
    fn initializeSampleDBAndSetFounders(
        &mut self,
        env: &mut JNIEnv,
        load: impl FnOnce(&mut JNIEnv, &str) -> HtsResult<Vec<String>>,
    ) -> HtsResult<()> {
        if let Some(path) = self.pedigreeFile.as_deref() {
            let founders = load(env, path)?;
            self.founderIds.extend(founders);
            self.hasAddedPedigreeFounders = true;
        }
        Ok(())
    }

    pub fn getFounderGenotypes<'j>(
        &mut self,
        env: &mut JNIEnv<'j>,
        vc: &JObject,
        load: impl FnOnce(&mut JNIEnv, &str) -> HtsResult<Vec<String>>,
    ) -> HtsResult<JObject<'j>> {
        if self.pedigreeFile.is_some() && !self.hasAddedPedigreeFounders {
            self.initializeSampleDBAndSetFounders(env, load)?;
        }
        Self::selectFounderGenotypes(env, vc, &self.founderIds)
    }

    pub(crate) fn selectFounderGenotypes<'j>(
        env: &mut JNIEnv<'j>,
        vc: &JObject,
        idsToUse: &[String],
    ) -> HtsResult<JObject<'j>> {
        if idsToUse.is_empty() {
            return Ok(env
                .call_method(
                    vc,
                    "getGenotypes",
                    "()Lhtsjdk/variant/variantcontext/GenotypesContext;",
                    &[],
                )?
                .l()?);
        }
        env.with_local_frame_returning_local(8, |env| {
            let ids = env.new_object("java/util/ArrayList", "()V", &[])?;
            for id in idsToUse {
                let value = env.new_string(id)?;
                env.call_method(&ids, "add", "(Ljava/lang/Object;)Z", &[(&value).into()])?;
                env.delete_local_ref(value)?;
            }
            let founders = env.new_object(
                "java/util/HashSet",
                "(Ljava/util/Collection;)V",
                &[(&ids).into()],
            )?;
            Ok(env
                .call_method(
                    vc,
                    "getGenotypes",
                    "(Ljava/util/Set;)Lhtsjdk/variant/variantcontext/GenotypesContext;",
                    &[(&founders).into()],
                )?
                .l()?)
        })
    }

    pub(crate) fn supplied(&self) -> bool {
        !self.founderIds.is_empty() || self.pedigreeFile.is_some()
    }
    pub fn validateArgumentsWhenPedigreeRequired(&self) -> Option<&'static str> {
        match (self.pedigreeFile.is_some(), self.founderIds.is_empty()) {
            (false,false)=>Some("PossibleDenovo annotation will not be calculated, must provide a valid PED file (-ped). Founder-id arguments cannot be used for this annotation"),
            (false,true)=>Some("PossibleDenovo Annotation will not be calculated, must provide a valid PED file (-ped) from the command line."),
            (true,false)=>Some("PossibleDenovo annotation does not take founder-id arguments, trio information will be extracted only from the provided PED file"),
            (true,true)=>None,
        }
    }

    pub fn validateArguments(&self, env: &mut JNIEnv, annotation: &str) -> HtsResult<()> {
        let message = match annotation {
            "PossibleDeNovo" | "TransmittedSingleton" => self.validateArgumentsWhenPedigreeRequired().map(str::to_owned),
            _ if !self.supplied() => Some(format!("{annotation} annotation will not be calculated, no 'founder-id' or 'pedigree' arguments provided")),
            _ => None,
        };
        if let Some(message) = message {
            crate::logging_utils::log(
                env,
                &format!("org.broadinstitute.hellbender.tools.walkers.annotator.{annotation}"),
                "warn",
                &message,
            )?;
        }
        Ok(())
    }
}
