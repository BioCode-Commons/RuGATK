//! Annotate each read with its original alignment and the original contig of its mate.
#![allow(non_snake_case)]
use crate::{
    gatk_tool::{
        cli::{Options, ReadTool},
        GATKTool,
    },
    reference_types::HtsResult as Result,
    sam_file_gatk_read_writer::SAMFileGATKReadWriter,
    sam_record_read::ReadData,
};
use jni::{
    objects::{JObject, JString},
    JNIEnv,
};
use std::{fmt::Write, process::ExitCode};
pub fn run_os(args: &[std::ffi::OsString]) -> ExitCode {
    crate::gatk_tool::cli::run_with_args(ReadTool::AddOriginalAlignmentTags, args)
}
pub fn run(args: &[String]) -> ExitCode {
    crate::gatk_tool::cli::run_with_args(ReadTool::AddOriginalAlignmentTags, args)
}
use crate::java_stack_trace::{AtJavaSite, Site};
pub(crate) const SUMMARY: &str = "Adds Original Alignment tag and original mate contig tag";
pub(crate) const MATE_CONTIG_TAG_NAME: &str = "XM";
pub(crate) const OA_TAG_NAME: &str = "OA";
const OA_SEPARATOR: char = ',';
const OWNER: &str = "org.broadinstitute.hellbender.tools.AddOriginalAlignmentTags";

pub(crate) struct AddOriginalAlignmentTags;
impl crate::gatk_tool::SAMWriterReadWalker for AddOriginalAlignmentTags {
    const OWNER: &'static str = OWNER;
    fn onTraversalStart<'j>(
        env: &mut JNIEnv<'j>,
        engine: &GATKTool<'j>,
        opt: &Options,
    ) -> Result<SAMFileGATKReadWriter> {
        engine
            .createSAMWriter(env, opt, "GATK AddOriginalAlignmentTags", true)
            .at_pending(
                env,
                Site::new(
                    OWNER,
                    "onTraversalStart",
                    "AddOriginalAlignmentTags.java",
                    39,
                ),
            )
    }
    fn apply(read: &mut ReadData, output: &SAMFileGATKReadWriter) -> Result<()> {
        addOATag(read).at_pending(read.env, site("apply", 43))?;
        addMateContigTag(read).at_pending(read.env, site("apply", 44))?;
        output.addRead(read).at_pending(
            read.env,
            Site::new(OWNER, "apply", "AddOriginalAlignmentTags.java", 45),
        )
    }
    fn closeTool(env: &mut JNIEnv, output: &SAMFileGATKReadWriter) -> Result<()> {
        output.close_at(env, site("closeTool", 50))
    }
}
fn site(method: &'static str, line: i32) -> Site {
    Site::new(OWNER, method, "AddOriginalAlignmentTags.java", line)
}
fn addMateContigTag(read: &mut ReadData) -> Result<()> {
    let mapped = !read
        .mateIsUnmapped()
        .at_pending(read.env, site("addMateContigTag", 55))?;
    let contig = if mapped {
        read.mappedMateContig()?
    } else {
        JObject::from(read.env.new_string("*")?)
    };
    read.setStringAttribute(MATE_CONTIG_TAG_NAME, &contig)
        .at_pending(read.env, site("addMateContigTag", 55))
}
// Copy the actual Java strings in UTF-16. The SAMRecord owns its CIGAR
// and attributes; no reference or formatted value is shared across reads.
struct AlignmentText(Vec<u16>);

impl Write for AlignmentText {
    fn write_str(&mut self, text: &str) -> std::fmt::Result {
        self.0.extend(text.encode_utf16());
        Ok(())
    }
}

impl AlignmentText {
    fn append(&mut self, env: &mut JNIEnv, value: &JString) -> Result<()> {
        use jni::errors::Error;
        if value.is_null() {
            return Err(Error::NullPtr("OA string").into());
        }
        let jni = env.get_native_interface();
        let start = self.0.len();
        // SAFETY: value is a live, non-null String. Reserve exactly its
        // length in UTF-16 code units before copying the entire region.
        unsafe {
            let len =
                (**jni)
                    .GetStringLength
                    .ok_or(Error::NullPtr("GetStringLength"))?(jni, value.as_raw());
            if len == 0 {
                return Ok(());
            }
            self.0.resize(start + len as usize, 0);
            (**jni)
                .GetStringRegion
                .ok_or(Error::NullPtr("GetStringRegion"))?(
                jni,
                value.as_raw(),
                0,
                len,
                self.0[start..].as_mut_ptr(),
            );
        }
        if env.exception_check()? {
            return Err(Error::JavaException.into());
        }
        Ok(())
    }

    fn finish<'j>(self, env: &mut JNIEnv<'j>) -> Result<JString<'j>> {
        use jni::errors::Error;
        let len = i32::try_from(self.0.len()).map_err(|_| "OA string too long")?;
        let jni = env.get_native_interface();
        // SAFETY: the slice is live for len units. NewString makes a copy
        // and returns a fresh local reference, owned here on success.
        let result = unsafe {
            (**jni).NewString.ok_or(Error::NullPtr("NewString"))?(jni, self.0.as_ptr(), len)
        };
        if env.exception_check()? {
            return Err(Error::JavaException.into());
        }
        if result.is_null() {
            return Err(Error::NullPtr("NewString result").into());
        }
        Ok(unsafe { JString::from_raw(result) })
    }
}

fn addOATag(read: &mut ReadData) -> Result<()> {
    let oa = if read.mapped()? {
        let mut value = AlignmentText(Vec::with_capacity(64));
        let contig = JString::from(read.mappedContig()?);
        value.append(read.env, &contig)?;
        for unit in &mut value.0 {
            if *unit == OA_SEPARATOR as u16 {
                *unit = u16::from(b'_');
            }
        }
        let start = read.getStart()?;
        let strand = if read.flags() & 16 == 0 { "+" } else { "-" };
        write!(value, ",{start},{strand},").expect("writing to AlignmentText");
        // Keep Cigar.toString(), not the possibly noncanonical source text.
        let cigar = read.cigarText()?;
        value.append(read.env, &cigar)?;
        let quality = read.mappingQualityValue()?;
        write!(value, ",{quality},").expect("writing to AlignmentText");
        let edits = JString::from(read.attribute_as_java_string("NM")?);
        if edits.is_null() {
            value.0.extend("null".encode_utf16());
        } else {
            value.append(read.env, &edits)?;
        }
        value.0.push(u16::from(b';'));
        value.finish(read.env)?
    } else {
        read.env.new_string("*,0,*,*,0,0;")?
    };
    read.setStringAttribute(OA_TAG_NAME, &oa)
        .at_pending(read.env, site("addOATag", 73))
}

/// Keep the attribute as a JDK String through split and comparison, including
/// any unpaired UTF-16 surrogates.
pub(crate) fn getOAContig<'j>(env: &mut JNIEnv<'j>, record: &JObject) -> Result<JObject<'j>> {
    let value =
        crate::sam_record_read::Attributes::new(env, record).getAttributeAsString(OA_TAG_NAME)?;
    let frame = site("getOAContig", 77);
    if value.is_null() {
        env.throw_new("java/lang/NullPointerException",r#"Cannot invoke "String.split(String)" because the return value of "org.broadinstitute.hellbender.utils.read.GATKRead.getAttributeAsString(String)" is null"#)?;
        return Err(frame.propagates(env, jni::errors::Error::JavaException));
    }
    let separator = env.new_string(",")?;
    let parts = env
        .call_method(
            &value,
            "split",
            "(Ljava/lang/String;)[Ljava/lang/String;",
            &[(&separator).into()],
        )
        .at_pending(env, frame)?
        .l()?;
    env.get_object_array_element(jni::objects::JObjectArray::from(parts), 0)
        .at_pending(env, frame)
}
