//! RemoveNearbyIndels from GATK 4.7.0.0.
use std::process::ExitCode;

#[cfg(feature = "jvm-free")]
pub fn run_cli_os(args: &[impl AsRef<std::ffi::OsStr>]) -> ExitCode {
    crate::main_program::run_named("RemoveNearbyIndels", args, crate::remove_nearby_indels_native::run_os)
}

#[cfg(not(feature = "jvm-free"))]
pub fn run_cli_os(args: &[impl AsRef<std::ffi::OsStr>]) -> ExitCode {
    match crate::htsjdk_io::variant_command().and_then(|mut worker| {
        worker
            .arg("RemoveNearbyIndels")
            .args(args)
            .status()
            .map_err(|e| e.to_string())
    }) {
        Ok(status) => ExitCode::from(
            status
                .code()
                .and_then(|code| code.try_into().ok())
                .unwrap_or(1),
        ),
        Err(error) => {
            eprintln!("{error}");
            ExitCode::FAILURE
        }
    }
}

#[cfg(feature = "htsjdk-jni")]
#[allow(non_snake_case)]
mod native {
    use crate::{
        gatk_tool::{createVCFWriter, WriterArguments},
        interval_filtering_vcf_writer::Mode,
        reference_types::HtsResult,
        sharding_vcf_writer::VariantContextWriter,
        simple_interval::SimpleInterval,
        variant_walker::VariantWalker,
    };
    use jni::{
        objects::{GlobalRef, JObject},
        JNIEnv,
    };
    use std::{collections::VecDeque, process::ExitCode};

    const OWNER: &str = "org.broadinstitute.hellbender.tools.walkers.validation.RemoveNearbyIndels";
    pub const MIN_INDEL_SPACING_NAME: &str = "min-indel-spacing";

    #[derive(Default)]
    struct VariantBuffer {
        lastIndel: Option<GlobalRef>,
        buffer: VecDeque<GlobalRef>,
        minIndelSpacing: i32,
    }
    fn isIndel(env: &mut JNIEnv, vc: &JObject) -> HtsResult<bool> {
        Ok(env.call_method(vc, "isIndel", "()Z", &[])?.z()?)
    }
    impl VariantBuffer {
        fn nearby(&self, env: &mut JNIEnv, right: &JObject) -> HtsResult<bool> {
            let Some(left) = &self.lastIndel else {
                return Ok(false);
            };
            env.with_local_frame(4, |env| {
                let contig = env
                    .call_method(left, "getContig", "()Ljava/lang/String;", &[])?
                    .l()?;
                let next = env
                    .call_method(right, "getContig", "()Ljava/lang/String;", &[])?
                    .l()?;
                if !env
                    .call_method(contig, "equals", "(Ljava/lang/Object;)Z", &[(&next).into()])?
                    .z()?
                {
                    return Ok(false);
                }
                let start = env.call_method(right, "getStart", "()I", &[])?.i()?;
                let end = env.call_method(left, "getEnd", "()I", &[])?.i()?;
                Ok(start.wrapping_sub(end) < self.minIndelSpacing)
            })
        }
        fn add(
            &mut self,
            env: &mut JNIEnv,
            vc: &JObject,
            writer: &mut dyn VariantContextWriter,
        ) -> HtsResult<()> {
            let indel = isIndel(env, vc)?;
            if self.lastIndel.is_none() && indel {
                self.buffer.push_back(env.new_global_ref(vc)?);
            } else if self.nearby(env, vc)? {
                if indel {
                    self.emitAllNonIndels(env, writer)?;
                } else {
                    self.buffer.push_back(env.new_global_ref(vc)?);
                }
            } else {
                self.emitAllVariants(env, writer)?;
                self.buffer.push_back(env.new_global_ref(vc)?);
            }
            if indel {
                self.lastIndel = Some(env.new_global_ref(vc)?);
            }
            Ok(())
        }
        fn emitAllNonIndels(
            &mut self,
            env: &mut JNIEnv,
            writer: &mut dyn VariantContextWriter,
        ) -> HtsResult<()> {
            for vc in &self.buffer {
                if !isIndel(env, vc.as_obj())? {
                    writer.add(env, vc.as_obj())?;
                }
            }
            self.buffer.clear();
            Ok(())
        }
        fn emitAllVariants(
            &mut self,
            env: &mut JNIEnv,
            writer: &mut dyn VariantContextWriter,
        ) -> HtsResult<()> {
            for vc in &self.buffer {
                writer.add(env, vc.as_obj())?;
            }
            self.buffer.clear();
            Ok(())
        }
        fn emitRemaining(
            &mut self,
            env: &mut JNIEnv,
            writer: &mut dyn VariantContextWriter,
        ) -> HtsResult<()> {
            for vc in &self.buffer {
                if !isIndel(env, vc.as_obj())? || !self.nearby(env, vc.as_obj())? {
                    writer.add(env, vc.as_obj())?;
                } else if let Some(last) = &self.lastIndel {
                    if env.is_same_object(last.as_obj(), vc.as_obj())? {
                        writer.add(env, vc.as_obj())?;
                    }
                }
            }
            self.buffer.clear();
            Ok(())
        }
    }
    struct RemoveNearbyIndels<'a> {
        userOutputVariantIntervalFilteringMode: Mode,
        intervals: &'a crate::interval_argument_collection::IntervalArgumentCollection,
        outputVcf: Option<GlobalRef>,
        progress: crate::progress_meter::ProgressMeter,
        reference: Option<&'a str>,
        variantBuffer: VariantBuffer,
        reads: Option<(GlobalRef, bool)>,
        master: Option<GlobalRef>,
        dictionary: Option<GlobalRef>,
        vcfWriter: Option<Box<dyn VariantContextWriter>>,
        options: WriterArguments,
        commandLine: String,
    }
    impl RemoveNearbyIndels<'_> {
        fn closeTool(&mut self, env: &mut JNIEnv) -> HtsResult<()> {
            if let Some(mut writer) = self.vcfWriter.take() {
                writer.close(env)?;
            }
            Ok(())
        }
        fn onTraversalSuccess(&mut self, env: &mut JNIEnv) -> HtsResult<&'static str> {
            if let Some(writer) = self.vcfWriter.as_mut() {
                self.variantBuffer.emitRemaining(env, writer.as_mut())?;
            }
            Ok("SUCCESS")
        }
    }
    impl VariantWalker for RemoveNearbyIndels<'_> {
        fn genomicsDBOptions(&self) -> Option<crate::feature_data_source::GenomicsDBOptions<'_>> {
            Some(crate::feature_data_source::GenomicsDBOptions {
                reference: self.reference,
                ..Default::default()
            })
        }
        fn needsTraversalDictionary(&self) -> bool {
            true
        }
        fn readDictionary(&self) -> Option<(GlobalRef, bool)> {
            self.reads.clone()
        }
        fn masterDictionary(&self) -> Option<GlobalRef> {
            self.master.clone()
        }
        fn setTraversalDictionary(&mut self, env: &mut JNIEnv, dict: &JObject) -> HtsResult<()> {
            self.dictionary = if dict.is_null() {
                None
            } else {
                Some(env.new_global_ref(dict)?)
            };
            Ok(())
        }
        fn onTraversalStart(&mut self, env: &mut JNIEnv, header: &JObject) -> HtsResult<()> {
            if self.userOutputVariantIntervalFilteringMode != Mode::Anywhere
                && !self.intervals.intervalsSpecified()
            {
                return Err(crate::gatk_tool::missingOutputFilteringIntervals());
            }
            crate::command_line_program::toolInfo(env, OWNER, "Done initializing engine")?;
            let lines = env
                .call_method(header, "getMetaDataInSortedOrder", "()Ljava/util/Set;", &[])?
                .l()?;
            let names = env
                .call_method(header, "getGenotypeSamples", "()Ljava/util/List;", &[])?
                .l()?;
            let output = env.new_object(
                "htsjdk/variant/vcf/VCFHeader",
                "(Ljava/util/Set;Ljava/util/List;)V",
                &[(&lines).into(), (&names).into()],
            )?;
            if self.options.addOutputVCFCommandLine {
                let extras = crate::gatk_tool::getDefaultToolVCFHeaderLines(
                    env,
                    true,
                    "RemoveNearbyIndels",
                    &self.commandLine,
                )?;
                let lines = env
                    .call_method(extras, "iterator", "()Ljava/util/Iterator;", &[])?
                    .l()?;
                while env.call_method(&lines, "hasNext", "()Z", &[])?.z()? {
                    let line = env
                        .call_method(&lines, "next", "()Ljava/lang/Object;", &[])?
                        .l()?;
                    env.call_method(
                        &output,
                        "addMetaDataLine",
                        "(Lhtsjdk/variant/vcf/VCFHeaderLine;)V",
                        &[(&line).into()],
                    )?;
                }
            }
            let out = match self.outputVcf.as_ref() {
                Some(path) => crate::gatk_path::toPath(env, path.as_obj())?,
                None => return Err(crate::gatk_tool::nullVCFWriterPath(crate::java_stack_trace::Site::new(OWNER, "onTraversalStart", "RemoveNearbyIndels.java", 71))),
            };
            let null = JObject::null();
            let dict = self
                .dictionary
                .as_ref()
                .map(GlobalRef::as_obj)
                .unwrap_or(&null);
            let writer = createVCFWriter(
                env,
                OWNER,
                &out,
                dict,
                &self.options,
                self.intervals,
                self.userOutputVariantIntervalFilteringMode,
            )?;
            self.vcfWriter.insert(writer).writeHeader(env, &output)?;
            self.progress.start(env)
        }
        fn apply(&mut self, env: &mut JNIEnv, vc: &JObject, loc: &SimpleInterval) -> HtsResult<()> {
            self.variantBuffer.add(
                env,
                vc,
                self.vcfWriter
                    .as_deref_mut()
                    .expect("the VCF writer is open"),
            )?;
            self.progress.update(env, |_| {
                Ok(Some((loc.getContig().to_owned(), loc.getStart())))
            })
        }
    }
    fn execute(
        env: &mut JNIEnv,
        args: &[impl AsRef<std::ffi::OsStr>],
        conditional: &mut bool,
    ) -> HtsResult<()> {
        use crate::variant_walker_base::writer_arguments::{self, field};
        let specific = &[
            field("output", "O", "GATKPath", false, None, None),
            field(
                MIN_INDEL_SPACING_NAME,
                MIN_INDEL_SPACING_NAME,
                "Integer",
                false,
                Some("1"),
                None,
            ),
        ];
        writer_arguments::run(
            env,
            args,
            conditional,
            "RemoveNearbyIndels",
            OWNER,
            specific,
            |env, ctx| {
                let opts = ctx.options;
                let mut tool = RemoveNearbyIndels {
                    userOutputVariantIntervalFilteringMode: ctx.mode,
                    intervals: &opts.intervals,
                    outputVcf: ctx.parsed.path(env, "output")?,
                    variantBuffer: VariantBuffer {
                        minIndelSpacing: ctx
                            .parsed
                            .integer(env, MIN_INDEL_SPACING_NAME)?
                            .unwrap_or(1),
                        ..Default::default()
                    },
                    reads: ctx.reads,
                    master: ctx.master,
                    dictionary: None,
                    vcfWriter: None,
                    options: ctx.settings,
                    commandLine: ctx.command,
                    progress: ctx.progress,
                    reference: opts.reference.as_deref(),
                };
                let result = crate::feature_data_source::iterator_with_reference(
                    env,
                    opts.input()?,
                    &opts.intervals,
                    &mut tool,
                    ctx.reference_dictionary,
                    opts.disable_validation,
                )
                .and_then(|_| tool.progress.stop(env))
                .and_then(|_| tool.onTraversalSuccess(env))
                .map_err(|e| crate::reference_types::pending(env, e));
                let close = tool.closeTool(env);
                let value = result?;
                close?;
                println!("Tool returned:\n{value}");
                Ok(())
            },
        )
    }
    pub fn run_worker_os(env: &mut JNIEnv, args: &[impl AsRef<std::ffi::OsStr>]) -> ExitCode {
        let mut conditional = true;
        match execute(env, args, &mut conditional) {
            Ok(()) => ExitCode::SUCCESS,
            Err(err) => {
                let mut failure = crate::reference_types::pending(env, err);
                let code = failure.0;
                let message = std::mem::take(&mut failure.1);
                let message = if code == 3 {
                    message
                        .strip_prefix("Java exception was thrown: ")
                        .map(str::to_owned)
                        .unwrap_or(message)
                } else {
                    message
                };
                failure.1 = message;
                crate::command_line_program::report(env, "RemoveNearbyIndels", failure, conditional)
            }
        }
    }
}
#[cfg(feature = "htsjdk-jni")]
pub use native::run_worker_os;
