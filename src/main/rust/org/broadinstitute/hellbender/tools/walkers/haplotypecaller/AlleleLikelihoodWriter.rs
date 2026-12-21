//! GATK's optional HaplotypeCaller read-by-haplotype likelihood log.
#![allow(non_snake_case)]
use crate::{
    allele_likelihoods::SampleEvidenceLikelihoods,
    assembly_result::SharedHaplotype,
    genotyping_data::sampleError,
    instance_method::invoke,
    java_stack_trace::Site,
    logging_utils::formatJava,
    reference_types::{exception_if, text, Failure, HtsResult},
    sample_list::SampleList,
    simple_interval::SimpleInterval,
};
use jni::{
    objects::{GlobalRef, JObject, JObjectArray, JString},
    signature::{Primitive, ReturnType},
    sys::jvalue,
    JNIEnv,
};

const CLASS: &str =
    "org.broadinstitute.hellbender.tools.walkers.haplotypecaller.AlleleLikelihoodWriter";

pub struct AlleleLikelihoodWriter {
    outputInterval: Option<SimpleInterval>,
    output: GlobalRef,
}

fn integer<'j>(env: &mut JNIEnv<'j>, value: i32) -> HtsResult<JObject<'j>> {
    Ok(env
        .call_static_method(
            "java/lang/Integer",
            "valueOf",
            "(I)Ljava/lang/Integer;",
            &[value.into()],
        )?
        .l()?)
}
fn ioResult(
    env: &mut JNIEnv,
    result: HtsResult<()>,
    method: &'static str,
    line: i32,
    msg: &str,
) -> HtsResult<()> {
    if result.is_err() && exception_if(env, "java/io/IOException")?.is_some() {
        return Err(
            Failure(3, format!("java.lang.RuntimeException: {msg}")).at_runtime(&[Site::new(
                CLASS,
                method,
                "AlleleLikelihoodWriter.java",
                line,
            )]),
        );
    }
    result
}

impl AlleleLikelihoodWriter {
    pub fn new(
        env: &mut JNIEnv,
        outputPath: &JObject,
        outputInterval: Option<SimpleInterval>,
    ) -> HtsResult<Self> {
        env.with_local_frame(10, |env| {
            let name = invoke!(env, outputPath, "toString", "()Ljava/lang/String;", &[])?.l()?;
            let writer = match env.new_object(
                "java/io/FileWriter",
                "(Ljava/lang/String;)V",
                &[(&name).into()],
            ) {
                Ok(w) => w,
                Err(e) => {
                    if exception_if(env, "java/io/IOException")?.is_none() {
                        return Err(e.into());
                    }
                    let file = invoke!(env, outputPath, "toFile", "()Ljava/io/File;", &[])?.l()?;
                    let path = text(env, &file, "getAbsolutePath")?;
                    return Err(Failure(
                        2,
                        format!("Couldn't write file {path} because Unable to open %s for writing"),
                    ));
                }
            };
            if outputInterval.is_none() {
                crate::logging_utils::log(
                    env,
                    CLASS,
                    "info",
                    "outputInterval is null! - may cause output file to be excessively large",
                )?;
            }
            Ok(Self {
                outputInterval,
                output: env.new_global_ref(writer)?,
            })
        })
    }

    fn write(&self, env: &mut JNIEnv, value: &JObject) -> HtsResult<()> {
        invoke!(
            env,
            self.output.as_obj(),
            "write",
            "(Ljava/lang/String;)V",
            &[value.into()]
        )?;
        Ok(())
    }
    pub(crate) fn label(&self, env: &mut JNIEnv, value: &str) -> HtsResult<()> {
        let message = env.auto_local(env.new_string(value)?);
        self.write(env, &message)
    }
    pub(crate) fn format(&self, env: &mut JNIEnv, pattern: &str, args: &[&JObject]) -> HtsResult<()> {
        let value = formatJava(env, pattern, args)?;
        self.write(env, &value)
    }
    pub(crate) fn flush(&self, env: &mut JNIEnv) -> HtsResult<()> {
        invoke!(env, self.output.as_obj(), "flush", "()V", &[])?;
        Ok(())
    }

    /// Called after PairHMM and before filtering or realignment. Columns are
    /// active evidence indices into the sample's original SAMRecord pool.
    pub fn writeAlleleLikelihoods(
        &self,
        env: &mut JNIEnv,
        haplotypes: &[SharedHaplotype],
        samples: &dyn SampleList,
        reads: &[Vec<GlobalRef>],
        likelihoods: &[SampleEvidenceLikelihoods],
    ) -> HtsResult<()> {
        let first = haplotypes
            .first()
            .ok_or_else(|| {
                Failure(
                    3,
                    "java.lang.IndexOutOfBoundsException: Index 0 out of bounds for length 0"
                        .into(),
                )
            })?
            .borrow();
        let loc = first.getGenomeLocation().ok_or_else(|| {
            Failure(
                3,
                "java.lang.NullPointerException: missing haplotype location".into(),
            )
        })?;
        if self
            .outputInterval
            .as_ref()
            .is_some_and(|i| !i.contains(Some(loc)))
        {
            return Ok(());
        }
        let result = env.with_local_frame(24, |env| -> HtsResult<()> {
            let chr = env.new_string(loc.getContig())?;
            let start = integer(env, loc.getStart())?;
            let end = integer(env, loc.getEnd())?;
            self.format(env, "> Location %s:%d-%d\n", &[&chr, &start, &end])?;
            self.label(env, ">> Haplotypes\n")?;
            // The haplotype strings do not change between the summary and
            // the full matrix. Retain a single JVM string per row.
            let mut strings = Vec::with_capacity(haplotypes.len());
            for (i, h) in haplotypes.iter().enumerate() {
                let value = env.with_local_frame(10, |env| -> HtsResult<_> {
                    let index = integer(env, i as i32)?;
                    let text = h.borrow().toString(env)?;
                    let name = env.new_string(text)?;
                    self.format(env, "%04d\t%s\n", &[&index, &name])?;
                    Ok(env.new_global_ref(name)?)
                })?;
                strings.push(value);
            }
            let space = env.new_string(" ")?;
            for (s, sample) in likelihoods.iter().enumerate() {
                let pool = &reads[s];
                env.with_local_frame(48, |env| -> HtsResult<()> {
                    let units = samples.getSample(s as i32).map_err(sampleError)?;
                    let chars = env.new_char_array(units.len() as i32)?;
                    env.set_char_array_region(&chars, 0, units)?;
                    let name = env.new_object("java/lang/String", "([C)V", &[(&chars).into()])?;
                    self.format(env, ">> Sample %s\n", &[&name])?;
                    self.writeSample(env, sample, pool, &strings, &space)
                })?;
            }
            self.flush(env)
        });
        ioResult(
            env,
            result,
            "writeAlleleLikelihoods",
            92,
            "Unable to write matrix to file",
        )
    }

    // Confine all bindings, argument arrays and column references to this
    // sample's local frame. No likelihood values are retained between passes.
    fn writeSample<'j>(
        &self,
        env: &mut JNIEnv<'j>,
        sample: &SampleEvidenceLikelihoods,
        pool: &[GlobalRef],
        haplotypes: &[GlobalRef],
        space: &JString,
    ) -> HtsResult<()> {
        let evidence = sample.evidence();
        self.label(env, ">>> Reads\n")?;
        if evidence.is_empty() {
            // Empty rows still contribute a newline in each section.
            for section in [">>> Matrix\n", ">>> Read->Haplotype in Full\n"] {
                self.label(env, section)?;
                for _ in sample.rows() {
                    self.label(env, "\n")?;
                }
            }
            return Ok(());
        }
        let writer = self.output.as_obj();
        let class = env.get_object_class(writer)?;
        let write_id = env.get_method_id(&class, "write", "(Ljava/lang/String;)V")?;
        let write = |env: &mut JNIEnv, value: &JString| -> HtsResult<()> {
            // SAFETY: this live FileWriter owns write(String):void.
            unsafe {
                env.call_method_unchecked(
                    writer, write_id, ReturnType::Primitive(Primitive::Void),
                    &[jvalue { l: value.as_raw() }],
                )?;
            }
            Ok(())
        };
        let string = env.find_class("java/lang/String")?;
        let format_id = env.get_static_method_id(
            &string, "format", "(Ljava/lang/String;[Ljava/lang/Object;)Ljava/lang/String;",
        )?;
        let format = |env: &mut JNIEnv, pattern: &JString, args: &JObjectArray| -> HtsResult<()> {
            // SAFETY: both arguments and the String result match the exact
            // static overload resolved above. String.format consumes args synchronously.
            let line = unsafe {
                env.call_static_method_unchecked(
                    &string, format_id, ReturnType::Object,
                    &[jvalue { l: pattern.as_raw() }, jvalue { l: args.as_raw() }],
                )?
            }.l()?;
            let line = env.auto_local(JString::from(line));
            write(env, &line)
        };

        let int_class = env.find_class("java/lang/Integer")?;
        let value_of = env.get_static_method_id(&int_class, "valueOf", "(I)Ljava/lang/Integer;")?;
        let boxed = |env: &mut JNIEnv<'j>, i: usize| -> HtsResult<JObject<'j>> {
            // SAFETY: the retained Integer class owns valueOf(int):Integer.
            Ok(unsafe {
                env.call_static_method_unchecked(
                    &int_class, value_of, ReturnType::Object, &[jvalue { i: i as i32 }],
                )?
            }.l()?)
        };

        // Cap the retained Integer/String pairs even for unbounded depth.
        // Only standard HTSJDK records have stable names during this read-only
        // section. If any implementation is unfamiliar, keep calling its getter.
        let saved = evidence.len().min(4096);
        let columns = env.new_object_array((saved * 2) as i32, "java/lang/Object", JObject::null())?;
        let sam = env.find_class("htsjdk/samtools/SAMRecord")?;
        let bam = env.find_class("htsjdk/samtools/BAMRecord")?;
        let mut stable = true;
        let read_pattern = env.new_string("%04d\t%s\n")?;
        let pair = env.new_object_array(2, "java/lang/Object", JObject::null())?;
        for (i, &id) in evidence.iter().enumerate() {
            let index = boxed(env, i)?;
            let index = env.auto_local(index);
            let record = pool[id].as_obj();
            let name = invoke!(env, record, "getReadName", "()Ljava/lang/String;", &[])?.l()?;
            let name = env.auto_local(name);
            env.set_object_array_element(&pair, 0, &*index)?;
            env.set_object_array_element(&pair, 1, &*name)?;
            format(env, &read_pattern, &pair)?;
            if stable {
                let actual = env.auto_local(env.get_object_class(record)?);
                stable = env.is_same_object(&*actual, &sam)? || env.is_same_object(&*actual, &bam)?;
            }
            if i < saved {
                env.set_object_array_element(&columns, 2 * i as i32, &*index)?;
                if stable {
                    env.set_object_array_element(&columns, 2 * i as i32 + 1, &*name)?;
                }
            }
        }

        self.label(env, ">>> Matrix\n")?;
        let double = env.find_class("java/lang/Double")?;
        let to_string = env.get_static_method_id(&double, "toString", "(D)Ljava/lang/String;")?;
        let number = |env: &mut JNIEnv<'j>, value: f64| -> HtsResult<JString<'j>> {
            // SAFETY: Double.toString(double) returns a String; the exact
            // declaring class stays in this sample's live local frame.
            let text = unsafe {
                env.call_static_method_unchecked(
                    &double, to_string, ReturnType::Object, &[jvalue { d: value }],
                )?
            }.l()?;
            Ok(text.into())
        };
        let newline = env.new_string("\n")?;
        for row in sample.rows() {
            for &v in &row[..evidence.len()] {
                let text = number(env, v)?;
                let text = env.auto_local(text);
                write(env, &text)?;
                write(env, space)?;
            }
            write(env, &newline)?;
        }

        self.label(env, ">>> Read->Haplotype in Full\n")?;
        let pattern = env.new_string("%04d\t%s\t%s\t%04d\t%s\n")?;
        let args = env.new_object_array(5, "java/lang/Object", JObject::null())?;
        for (a, row) in sample.rows().iter().enumerate() {
            let index = boxed(env, a)?;
            let index = env.auto_local(index);
            env.set_object_array_element(&args, 3, &*index)?;
            env.set_object_array_element(&args, 4, haplotypes[a].as_obj())?;
            for (i, &id) in evidence.iter().enumerate() {
                let read = if i < saved {
                    env.get_object_array_element(&columns, 2 * i as i32)?
                } else {
                    boxed(env, i)?
                };
                let read = env.auto_local(read);
                let name = if stable && i < saved {
                    env.get_object_array_element(&columns, 2 * i as i32 + 1)?
                } else {
                    invoke!(env, pool[id].as_obj(), "getReadName", "()Ljava/lang/String;", &[])?.l()?
                };
                let name = env.auto_local(name);
                let value = number(env, row[i])?;
                let value = env.auto_local(value);
                env.set_object_array_element(&args, 0, &*read)?;
                env.set_object_array_element(&args, 1, &*name)?;
                env.set_object_array_element(&args, 2, &*value)?;
                format(env, &pattern, &args)?;
            }
            write(env, &newline)?;
        }
        Ok(())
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
        let result = env.with_local_frame(16, |env| -> HtsResult<()> {
            for (s, sample) in likelihoods.iter().enumerate() {
                if writeHeader {
                    self.label(env, "Read")?;
                    for h in haplotypes {
                        env.with_local_frame(12, |env| -> HtsResult<()> {
                            let value = h.borrow().toString(env)?;
                            let key = env.new_string(value)?;
                            let name = invoke!(
                                env,
                                haplotypeToNameMap,
                                "get",
                                "(Ljava/lang/Object;)Ljava/lang/Object;",
                                &[(&key).into()]
                            )?
                            .l()?;
                            self.format(env, "\t%s", &[&name])
                        })?;
                    }
                    self.label(env, "\n")?;
                }
                for (i, &id) in sample.evidence().iter().enumerate() {
                    env.with_local_frame(10, |env| -> HtsResult<()> {
                        let name = invoke!(
                            env,
                            reads[s][id].as_obj(),
                            "getReadName",
                            "()Ljava/lang/String;",
                            &[]
                        )?
                        .l()?;
                        self.format(env, "%s", &[&name])
                    })?;
                    for row in sample.rows() {
                        env.with_local_frame(8, |env| -> HtsResult<()> {
                            let n = env
                                .call_static_method(
                                    "java/lang/Double",
                                    "valueOf",
                                    "(D)Ljava/lang/Double;",
                                    &[row[i].into()],
                                )?
                                .l()?;
                            self.format(env, "\t%.3f", &[&n])
                        })?;
                    }
                    self.label(env, "\n")?;
                }
            }
            self.flush(env)
        });
        ioResult(
            env,
            result,
            "writeAlleleLikelihoodsAsMatrix",
            124,
            "Unable to write matrix to file",
        )
    }

    pub fn close(&self, env: &mut JNIEnv) -> HtsResult<()> {
        let result = self.flush(env).and_then(|_| {
            invoke!(env, self.output.as_obj(), "close", "()V", &[])?;
            Ok(())
        });
        ioResult(env, result, "close", 135, "Unable to close matrix file")
    }
}
