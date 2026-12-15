//! JNI binding to the GKL PairHMM and nativebindings shipped with GATK.
#![allow(non_snake_case)]
use crate::{
    pairhmm_input_score_imputation::PairHMMInputScoreImputation,
    pairhmm_input_score_imputator::{PairHMMInputScoreImputator, PairHMMReadAdapter},
    reference_types::{Failure, HtsResult},
};
use jni::{
    objects::{GlobalRef, JObject, JObjectArray},
    JNIEnv,
};

const HAPLOTYPE: &str = "org/broadinstitute/gatk/nativebindings/pairhmm/HaplotypeDataHolder";
const COMPUTE:&str="([Lorg/broadinstitute/gatk/nativebindings/pairhmm/ReadDataHolder;[Lorg/broadinstitute/gatk/nativebindings/pairhmm/HaplotypeDataHolder;[D)V";
const READ: &str = "org/broadinstitute/gatk/nativebindings/pairhmm/ReadDataHolder";

pub struct VectorLoglessPairHMM {
    pairHmm: GlobalRef,
    pub(super) omp: bool,
}
impl VectorLoglessPairHMM {
    pub(super) fn load(
        env: &mut JNIEnv,
        omp: bool,
        args: &JObject,
    ) -> HtsResult<Option<Self>> {
        env.with_local_frame(16, |env| {
            let name = if omp {
                "com/intel/gkl/pairhmm/IntelPairHmmOMP"
            } else {
                "com/intel/gkl/pairhmm/IntelPairHmm"
            };
            let instance = env.new_object(name, "()V", &[])?;
            if !env
                .call_method(
                    &instance,
                    "load",
                    "(Ljava/io/File;)Z",
                    &[(&JObject::null()).into()],
                )?
                .z()?
            {
                return Ok(None);
            }
            env.call_method(
                &instance,
                "initialize",
                "(Lorg/broadinstitute/gatk/nativebindings/pairhmm/PairHMMNativeArguments;)V",
                &[args.into()],
            )?;
            Ok(Some(Self {
                pairHmm: env.new_global_ref(&instance)?,
                omp,
            }))
        })
    }

    pub(crate) fn initialize<'j>(
        &self,
        env: &mut JNIEnv<'j>,
        haps: &[(&[u8], bool)],
    ) -> HtsResult<JObjectArray<'j>> {
        let holders = env.new_object_array(haps.len() as i32, HAPLOTYPE, JObject::null())?;
        for (i, (bases, _)) in haps.iter().enumerate() {
            env.with_local_frame(8, |env| -> HtsResult<()> {
                let h = env.new_object(HAPLOTYPE, "()V", &[])?;
                let a = env.byte_array_from_slice(bases)?;
                env.set_field(&h, "haplotypeBases", "[B", (&a).into())?;
                env.set_object_array_element(&holders, i as i32, h)?;
                Ok(())
            })?;
        }
        Ok(holders)
    }

    /// AssemblyResultSet stores distinct haplotypes in insertion order. Its
    /// list is both the initialization list and the indexed allele list.
    pub(crate) fn computeLog10Likelihoods(
        &self,
        env: &mut JNIEnv,
        haplotypes: &JObjectArray,
        processedReads: &[GlobalRef],
        adapter: &PairHMMReadAdapter,
        imputator: &impl PairHMMInputScoreImputator,
        debug: Option<&super::ResultsWriter>,
    ) -> HtsResult<Vec<Vec<f64>>> {
        let count = env.get_array_length(haplotypes)? as usize;
        let n = processedReads.len();
        if n == 0 {
            return Ok(vec![Vec::new(); count]);
        }
        let length = count
            .checked_mul(n)
            .and_then(|n| i32::try_from(n).ok())
            .ok_or_else(|| Failure(3, "java.lang.NegativeArraySizeException".into()))?;
        env.with_local_frame(12, |env| {
            let reads = env.new_object_array(n as i32, READ, JObject::null())?;
            for (i, record) in processedReads.iter().enumerate() {
                env.with_local_frame(48, |env| -> HtsResult<()> {
                    let holder = env.new_object(READ, "()V", &[])?;
                    for (field, getter) in [
                        ("readBases", "getReadBases"),
                        ("readQuals", "getBaseQualities"),
                    ] {
                        let bytes = env.call_method(record.as_obj(), getter, "()[B", &[])?.l()?;
                        env.set_field(&holder, field, "[B", (&bytes).into())?;
                    }
                    let (ins, del, gcp) = {
                        let obj = env.new_local_ref(record)?;
                        let read = adapter.read(env, obj)?;
                        let mut scores = imputator.impute(read);
                        let ins = scores.insOpenPenalties()?;
                        let del = scores.delOpenPenalties()?;
                        let gcp = scores.gapContinuationPenalties()?;
                        (ins, del, gcp)
                    };
                    for (field, data) in [
                        ("insertionGOP", ins),
                        ("deletionGOP", del),
                        ("overallGCP", gcp),
                    ] {
                        let bytes = env.byte_array_from_slice(&data)?;
                        env.set_field(&holder, field, "[B", (&bytes).into())?;
                    }
                    env.set_object_array_element(&reads, i as i32, holder)?;
                    Ok(())
                })?;
            }
            let output = env.new_double_array(length)?;
            env.call_method(
                self.pairHmm.as_obj(),
                "computeLikelihoods",
                COMPUTE,
                &[(&reads).into(), haplotypes.into(), (&output).into()],
            )?;
            let mut values = vec![0.0; length as usize];
            env.get_double_array_region(&output, 0, &mut values)?;
            let mut matrix = vec![vec![0.0; n]; count];
            for (j, row) in matrix.iter_mut().enumerate() {
                for (i, cell) in row.iter_mut().enumerate() {
                    *cell = values[i * count + j];
                }
            }
            if let Some(writer) = debug {
                for i in 0..n {
                    env.with_local_frame(16, |env| -> HtsResult<()> {
                        let holder = env.get_object_array_element(&reads, i as i32)?;
                        let mut fields = Vec::with_capacity(5);
                        for field in ["readBases", "readQuals", "insertionGOP", "deletionGOP", "overallGCP"] {
                            fields.push(env.get_field(&holder, field, "[B")?.l()?);
                        }
                        for (j, row) in matrix.iter().enumerate() {
                            env.with_local_frame(24, |env| {
                                let h = env.get_object_array_element(haplotypes, j as i32)?;
                                let hap = env.get_field(&h, "haplotypeBases", "[B")?.l()?;
                                writer.writeToResultsFileIfApplicable(env, &hap, &fields, row[i])
                            })?;
                        }
                        Ok(())
                    })?;
                }
            }
            Ok(matrix)
        })
    }

    pub(super) fn close(self, env: &mut JNIEnv) -> HtsResult<()> {
        env.call_method(self.pairHmm.as_obj(), "done", "()V", &[])?;
        Ok(())
    }
}
