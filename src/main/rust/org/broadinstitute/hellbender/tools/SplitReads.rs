//! Split reads into original-format alignment files by read group, sample and library.
#![allow(non_snake_case)]
#[path = "readersplitters/LibraryNameSplitter.rs"]
mod library_name_splitter;
#[path = "readersplitters/ReadGroupIdSplitter.rs"]
mod read_group_id_splitter;
#[path = "readersplitters/ReadGroupSplitter.rs"]
mod read_group_splitter;
#[path = "readersplitters/ReaderSplitter.rs"]
mod reader_splitter;
#[path = "readersplitters/SampleNameSplitter.rs"]
mod sample_name_splitter;
use self::reader_splitter::ReaderSplitter;
use crate::{
    command_line_program::{Argument, Cardinality},
    gatk_tool::{cli::Options, GATKTool},
    java_stack_trace::{self, AtJavaSite, CallerScope, Site},
    jexl_expression_read_tag_value_filter::{collection_frames, CollectionCallback},
    progress_meter::ProgressMeter,
    reference_types::{pending, Failure, HtsResult},
    sam_file_gatk_read_writer::SAMFileGATKReadWriter,
    sam_record_read::ReadData,
};
use jni::{
    objects::{GlobalRef, JObject, JString},
    JNIEnv,
};
use std::collections::HashMap;

pub(crate) const SUMMARY: &str =
    "Outputs reads from a SAM/BAM/CRAM by read group, sample and library name";
const OWNER: &str = "org.broadinstitute.hellbender.tools.SplitReads";
const UNKNOWN_OUT_PREFIX: &str = "unknown";
fn split_site(method: &'static str, line: i32) -> Site {
    Site::new(OWNER, method, "SplitReads.java", line)
}
fn do_work_site(line: i32) -> Site {
    Site::new(
        "org.broadinstitute.hellbender.engine.GATKTool",
        "doWork",
        "GATKTool.java",
        line,
    )
}

// The native loop takes the same path through the splitters and writers.
// Recover the intervening JDK collection frames only on exception propagation.
fn callback_exception(
    env: &mut JNIEnv,
    failure: Failure,
    callback: CollectionCallback,
    inner: &[Site],
    outer: Site,
) -> Failure {
    if !env.exception_check().unwrap_or(false) {
        return failure;
    }
    let append = (|| -> HtsResult<()> {
        let exception = env.exception_occurred()?;
        env.exception_clear()?;
        let jdk = collection_frames(env, callback)?;
        let inner = inner
            .iter()
            .map(|s| s.element(env))
            .collect::<HtsResult<Vec<_>>>()?;
        let outer = outer.element(env)?;
        env.throw(exception)?;
        for frame in inner {
            java_stack_trace::append_external(env, &frame)?;
        }
        for frame in jdk {
            java_stack_trace::append_external(env, frame.as_obj())?;
        }
        java_stack_trace::append_external(env, &outer)
    })();
    append.err().unwrap_or(failure)
}

pub(crate) const ARGUMENTS: &[Argument] = &[
    Argument {
        name: "split-sample",
        short: "SM",
        kind: "Boolean",
        cardinality: Cardinality::Bool,
        doc: "Split file by sample.",
    },
    Argument {
        name: "split-read-group",
        short: "RG",
        kind: "Boolean",
        cardinality: Cardinality::Bool,
        doc: "Split file by read group.",
    },
    Argument {
        name: "split-library-name",
        short: "LB",
        kind: "Boolean",
        cardinality: Cardinality::Bool,
        doc: "Split file by library.",
    },
];

pub(crate) fn commandLineDeclarations(
    inherited: &[(&'static str, &'static str)],
) -> Vec<(&'static str, &'static str)> {
    let mut result = vec![
        inherited[0],
        ("split-sample", "false"),
        ("split-read-group", "false"),
        ("split-library-name", "false"),
    ];
    result.extend_from_slice(&inherited[1..]);
    result
}
#[derive(Default)]
pub(crate) struct SplitOptions {
    pub(crate) sample: bool,
    pub(crate) read_group: bool,
    pub(crate) library: bool,
}

struct SplitReads<'a> {
    opt: &'a Options,
    directory: GlobalRef,
    input: GlobalRef,
    header: GlobalRef,
    splitters: Vec<Box<dyn ReaderSplitter>>,
    outs: Vec<SAMFileGATKReadWriter>,
    indices: HashMap<String, usize>,
    last_group: Option<(GlobalRef, usize)>,
}

fn as_string(env: &mut JNIEnv, text: JObject) -> HtsResult<String> {
    let v: String = env.get_string(&JString::from(text))?.into();
    Ok(v)
}

impl<'a> SplitReads<'a> {
    fn onTraversalStart<'j>(
        env: &mut JNIEnv<'j>,
        engine: &GATKTool<'j>,
        opt: &'a Options,
    ) -> HtsResult<Self> {
        let directory =
            crate::gatk_path::parse(env,"output",opt.output.as_deref().expect("validated output"),None)?;
        let directory = crate::reference_types::nio(env, &directory)?;
        env.call_static_method(
            "htsjdk/samtools/util/IOUtil",
            "assertDirectoryIsWritable",
            "(Ljava/nio/file/Path;)V",
            &[(&directory).into()],
        ).map_err(|e| {
            let mut sites=vec![crate::java_stack_trace::Site::new(OWNER,"onTraversalStart","SplitReads.java",112)];
            sites.extend(crate::gatk_tool::variantWalkerCallers(false));
            crate::java_stack_trace::diagnostic(env,e.into(),&sites)
        })?;
        if opt.inputs.len() != 1 {
            return Err(Failure(
                2,
                "This tool only accepts a single SAM/BAM/CRAM as input".into(),
            ));
        }
        let mut splitters: Vec<Box<dyn ReaderSplitter>> = Vec::new();
        if opt.split.sample {
            splitters.push(Box::new(sample_name_splitter::SampleNameSplitter::new(
                env,
            )?));
        }
        if opt.split.read_group {
            splitters.push(Box::new(read_group_id_splitter::ReadGroupIdSplitter::new(
                env,
            )?));
        }
        if opt.split.library {
            splitters.push(Box::new(library_name_splitter::LibraryNameSplitter::new(
                env,
            )?));
        }
        let header = engine.getHeaderForReads(env)?;
        let input = crate::gatk_path::parse(env,"input",&opt.inputs[0],None)?;
        let mut result = Self {
            opt,
            directory: env.new_global_ref(directory)?,
            input: env.new_global_ref(input)?,
            header: env.new_global_ref(header)?,
            splitters,
            outs: Vec::new(),
            indices: HashMap::new(),
            last_group: None,
        };
        result.createWriters(env)?;
        Ok(result)
    }

    fn createWriters(&mut self, env: &mut JNIEnv) -> HtsResult<()> {
        let keys = self
            .splitters
            .iter()
            .map(|s| s.getSplitsBy(env, self.header.as_obj()))
            .collect::<HtsResult<Vec<_>>>()?;
        Self::addKey(&keys, 0, String::new(), &mut |key| {
            let writer = env.with_local_frame(64, |env| self.prepareSAMFileWriter(env, &key))?;
            if let Some(&index) = self.indices.get(&key) {
                self.outs[index] = writer;
            } else {
                self.indices.insert(key, self.outs.len());
                self.outs.push(writer);
            }
            Ok(())
        })
    }

    fn addKey(
        keys: &[Vec<Option<String>>],
        level: usize,
        key: String,
        add: &mut impl FnMut(String) -> HtsResult<()>,
    ) -> HtsResult<()> {
        if let Some(axis) = keys.get(level) {
            for v in axis {
                Self::addKey(
                    keys,
                    level + 1,
                    format!("{key}.{}", v.as_deref().unwrap_or("null")),
                    add,
                )?;
            }
            Ok(())
        } else {
            add(key)
        }
    }

    fn prepareSAMFileWriter(
        &self,
        env: &mut JNIEnv,
        key: &str,
    ) -> HtsResult<SAMFileGATKReadWriter> {
        let base = env
            .call_method(&self.input, "getBaseName", "()Ljava/util/Optional;", &[])?
            .l()?;
        let empty = env.new_string("")?;
        let base = env
            .call_method(
                base,
                "orElse",
                "(Ljava/lang/Object;)Ljava/lang/Object;",
                &[(&empty).into()],
            )?
            .l()?;
        let base = as_string(env, base)?;
        let ext = env
            .call_method(&self.input, "getExtension", "()Ljava/util/Optional;", &[])?
            .l()?;
        let ext = env
            .call_method(ext, "get", "()Ljava/lang/Object;", &[])?
            .l()?;
        let ext = as_string(env, ext)?;
        let name = env.new_string(format!("{base}{key}{ext}"))?;
        let path = env
            .call_method(
                &self.directory,
                "resolve",
                "(Ljava/lang/String;)Ljava/nio/file/Path;",
                &[(&name).into()],
            )?
            .l()?;
        let path = crate::reference_types::text(env, &path, "toString")?;
        GATKTool::createSAMWriterAt(
            env,
            self.header.as_obj(),
            self.opt,
            &path,
            "GATK SplitReads",
            true,
        )
    }

    fn getKey(&self, read: &mut ReadData) -> HtsResult<String> {
        let mut key = String::new();
        for splitter in &self.splitters {
            let part = splitter
                .getSplitBy(read, self.header.as_obj())
                .map_err(|error| {
                    callback_exception(
                        read.env,
                        error,
                        CollectionCallback::ReadSplitKey,
                        &[split_site("lambda$getKey$3", 215)],
                        split_site("getKey", 218),
                    )
                })?;
            key.push('.');
            key.push_str(part.as_deref().unwrap_or(UNKNOWN_OUT_PREFIX));
        }
        Ok(key)
    }

    fn createUnknownOutOnDemand(
        &self,
        env: &mut JNIEnv,
        key: &str,
    ) -> HtsResult<SAMFileGATKReadWriter> {
        if key != ".unknown" {
            let message = env.new_string(format!("Unrecognized attribute value found: {key}"))?;
            return Err(java_stack_trace::wrap_native_cause(
                env,
                &JObject::null(),
                &message,
                java_stack_trace::SHOULD_NEVER_REACH_HERE,
                split_site("createUnknownOutOnDemand", 148),
            )?);
        }
        self.prepareSAMFileWriter(env, key)
    }
    fn writer_for_read(&mut self, read: &mut ReadData) -> HtsResult<usize> {
        // All enabled splitters select immutable fields of the input header's
        // SAMReadGroupRecord. A successful lookup therefore has the same writer
        // for subsequent equal RG strings, even for a lazily created .unknown.
        let have_group = if self.splitters.is_empty() {
            false
        } else {
            let present = !read.read_group_value()?.is_null();
            if let Some((previous, writer)) = &self.last_group {
                if read.same_read_group(previous.as_obj())? {
                    return Ok(*writer);
                }
            }
            present
        };
        let key = self
            .getKey(read)
            .at_pending(read.env, split_site("apply", 131))?;
        let index = match self.indices.get(&key) {
            Some(&index) => index,
            None => {
                let writer = self
                    .createUnknownOutOnDemand(read.env, &key)
                    .map_err(|error| {
                        callback_exception(
                            read.env,
                            error,
                            CollectionCallback::UnknownWriter,
                            &[],
                            split_site("apply", 131),
                        )
                    })?;
                let index = self.outs.len();
                self.outs.push(writer);
                self.indices.insert(key, index);
                index
            }
        };
        if have_group {
            self.last_group = Some((read.retain_read_group()?, index));
        }
        Ok(index)
    }
    fn apply(&mut self, read: &mut ReadData) -> HtsResult<()> {
        let index = self.writer_for_read(read)?;
        self.outs[index]
            .addRead(read)
            .at_pending(read.env, split_site("apply", 131))
    }
    fn closeTool(&self, env: &mut JNIEnv) -> HtsResult<()> {
        for writer in &self.outs {
            writer.close(env).map_err(|error| {
                callback_exception(
                    env,
                    error,
                    CollectionCallback::CloseWriter,
                    &[
                        Site::new(
                            "org.broadinstitute.hellbender.utils.read.SAMFileGATKReadWriter",
                            "close",
                            "SAMFileGATKReadWriter.java",
                            26,
                        ),
                        split_site("lambda$closeTool$0", 137),
                    ],
                    split_site("closeTool", 137),
                )
            })?;
        }
        Ok(())
    }
}
pub(crate) fn doWork<'j>(
    env: &mut JNIEnv<'j>,
    engine: &GATKTool<'j>,
    opt: &Options,
    meter: &mut ProgressMeter,
) -> HtsResult<()> {
    let mut tool = SplitReads::onTraversalStart(env, engine, opt)?;
    let header = tool.header.clone();
    let (result, primary) = java_stack_trace::capture_diagnostic(|| {
        (|| {
            meter.start(env)?;
            let _traversal = CallerScope::enter(&[do_work_site(1126)]);
            crate::read_walker::traverse(
                env,
                engine,
                opt,
                header.as_obj(),
                OWNER,
                meter,
                |read| tool.apply(read),
            )?;
            meter.stop(env)
        })()
        .map_err(|e| pending(env, e))
    });
    let close_line = if result.is_err() { 1123 } else { 1131 };
    let (closed, secondary) = java_stack_trace::capture_diagnostic(|| {
        let _close = CallerScope::enter(&[do_work_site(close_line)]);
        tool.closeTool(env).map_err(|error| {
            if env.exception_check().unwrap_or(false) {
                java_stack_trace::diagnostic(env, error, &CallerScope::frames())
            } else {
                error
            }
        })
    });
    if let (Err(body), Err(close)) = (&result, &closed) {
        if let (Some((body_object, logical_class)), Some((close_object, _))) = (primary, secondary)
        {
            env.call_method(
                &body_object,
                "addSuppressed",
                "(Ljava/lang/Throwable;)V",
                &[close_object.as_obj().into()],
            )?;
            let thrown = env.new_local_ref(&body_object)?;
            env.throw(jni::objects::JThrowable::from(thrown))?;
            return Err(java_stack_trace::diagnostic(
                env,
                Failure(body.0, logical_class),
                &[],
            ));
        }
        // Rust argument failures may have no Java throwable.
        let mut message = body.1.clone();
        message.push_str("\n\tSuppressed: ");
        message.push_str(&close.1.replace('\n', "\n\t"));
        return Err(Failure(body.0, message));
    }
    result.and(closed)
}
