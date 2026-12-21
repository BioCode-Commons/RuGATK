//! Best haplotype and two score gaps for each active read.
#![allow(non_snake_case)]
use crate::{
    allele_likelihood_writer::AlleleLikelihoodWriter,
    allele_likelihoods::SampleEvidenceLikelihoods,
    assembly_result::SharedHaplotype,
    instance_method::invoke,
    java_stack_trace::Site,
    reference_types::{exception_if, Failure, HtsResult},
};
use jni::{
    objects::{GlobalRef, JObject},
    JNIEnv,
};

pub struct ConciseAlleleLikelihoodWriter {
    writer: AlleleLikelihoodWriter,
}

impl ConciseAlleleLikelihoodWriter {
    pub fn new(env: &mut JNIEnv, outputPath: &JObject) -> HtsResult<Self> {
        Ok(Self {
            writer: AlleleLikelihoodWriter::new(env, outputPath, None)?,
        })
    }

    #[allow(clippy::too_many_arguments)]
    pub fn writeAlleleLikelihoodsAsMatrix(
        &self,
        env: &mut JNIEnv,
        haplotypes: &[SharedHaplotype],
        reads: &[Vec<GlobalRef>],
        likelihoods: &[SampleEvidenceLikelihoods],
        haplotypeToNameMap: &JObject,
        writeHeader: bool,
        _readCount: i32,
    ) -> HtsResult<()> {
        let result = (|| {
            for (s, sample) in likelihoods.iter().enumerate() {
                if writeHeader {
                    for field in [
                        "Read\t",
                        "Best_hap\t",
                        "Best_score\t",
                        "Diff_from_second\t",
                        "Diff_from_ref\n",
                    ] {
                        self.writer.label(env, field)?;
                    }
                }
                for (read, &id) in sample.evidence().iter().enumerate() {
                    env.with_local_frame(32, |env| -> HtsResult<()> {
                        let record =
                            reads.get(s).and_then(|pool| pool.get(id)).ok_or_else(|| {
                                Failure(3, "java.lang.IndexOutOfBoundsException".into())
                            })?;
                        let name = invoke!(
                            env,
                            record.as_obj(),
                            "getReadName",
                            "()Ljava/lang/String;",
                            &[]
                        )?
                        .l()?;
                        self.writer.format(env, "%s\t", &[&name])?;
                        let mut bestHap = env.auto_local(JObject::from(env.new_string("")?));
                        let mut bestScore = f64::NEG_INFINITY;
                        let mut secondBestScore = f64::NEG_INFINITY;
                        let mut refScore = f64::NEG_INFINITY;
                        for (allele, row) in sample.rows().iter().enumerate() {
                            let newScore = row[read];
                            if newScore > bestScore {
                                secondBestScore = bestScore;
                                bestScore = newScore;
                                let h = haplotypes.get(allele).ok_or_else(|| {
                                    Failure(3, "java.lang.IndexOutOfBoundsException".into())
                                })?;
                                let h = h.borrow();
                                let sequence = h.toString(env)?;
                                let key = env.auto_local(env.new_string(sequence)?);
                                let value = invoke!(
                                    env,
                                    haplotypeToNameMap,
                                    "get",
                                    "(Ljava/lang/Object;)Ljava/lang/Object;",
                                    &[(&*key).into()]
                                )?
                                .l()?;
                                bestHap = env.auto_local(value);
                                // The original updates refScore only for a new leader.
                                if h.isReference() {
                                    refScore = newScore;
                                }
                            } else if newScore > secondBestScore {
                                secondBestScore = newScore;
                            }
                        }
                        self.writer.format(env, "%s\t", &[&bestHap])?;
                        for (pattern, value) in [
                            ("%.03f\t", bestScore),
                            ("%.03f\t", bestScore - secondBestScore),
                            ("%.03f\n", bestScore - refScore),
                        ] {
                            let number = env
                                .call_static_method(
                                    "java/lang/Double",
                                    "valueOf",
                                    "(D)Ljava/lang/Double;",
                                    &[value.into()],
                                )?
                                .l()?;
                            self.writer.format(env, pattern, &[&number])?;
                        }
                        Ok(())
                    })?;
                }
            }
            self.writer.flush(env)
        })();
        if result.is_err() && exception_if(env, "java/io/IOException")?.is_some() {
            return Err(Failure(
                3,
                "java.lang.RuntimeException: Unable to write matrix to file".into(),
            )
            .at_runtime(&[Site::new(
                "org.broadinstitute.hellbender.tools.walkers.haplotypecaller.ConciseAlleleLikelihoodWriter",
                "writeAlleleLikelihoodsAsMatrix",
                "ConciseAlleleLikelihoodWriter.java",
                67,
            )]));
        }
        result
    }

    pub fn close(&self, env: &mut JNIEnv) -> HtsResult<()> {
        self.writer.close(env)
    }
}
