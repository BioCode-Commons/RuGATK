//! ENSEMBL header parsing, codec selection and feature validation from GATK 4.7.0.0.
#![allow(non_snake_case)]
use super::{feature::GencodeGtfFeature, GtfSource};
use crate::failure::HtsResult;
#[cfg(feature = "htsjdk-jni")]
use {super::gencode,crate::reference_types::text};
#[cfg(feature = "htsjdk-jni")]
use jni::{objects::JObject, JNIEnv};

pub static GTF_FILE_TYPE_STRING: std::sync::LazyLock<std::sync::RwLock<String>> =
    std::sync::LazyLock::new(|| std::sync::RwLock::new(String::from("ENSEMBL")));
const VERSION_FIELD: &str = "genome-version";
const DEFAULT_VERSION: &str = "ENSEMBL_DEFAULT_VERSION";
const COMMENT_PREFIXES: [&str; 2] = ["#!", "##"];

pub struct EnsemblGtfCodec {
    header: Vec<String>,
    currentLineNum: i32,
    version: Option<String>,
}

impl Default for EnsemblGtfCodec {
    fn default() -> Self {
        Self {
            header: Vec::new(),
            currentLineNum: 1,
            version: None,
        }
    }
}

impl EnsemblGtfCodec {
    pub fn getGtfFileType(&self) -> String {
        GTF_FILE_TYPE_STRING
            .read()
            .unwrap_or_else(|poisoned| poisoned.into_inner())
            .clone()
    }
    pub fn getDefaultLineComment(&self) -> &'static str {
        COMMENT_PREFIXES[0]
    }
    pub fn getAllLineComments(&self) -> &'static [&'static str] {
        &COMMENT_PREFIXES
    }
    pub fn getCurrentLineNumber(&self) -> i32 {
        self.currentLineNum
    }
    pub fn getHeader(&self) -> &[String] {
        &self.header
    }
    pub fn getUcscVersionNumber(&self) -> Option<&str> {
        self.version.as_deref()
    }
    pub fn incrementLineNumber(&mut self) {
        self.currentLineNum = self.currentLineNum.wrapping_add(1);
    }
    pub fn isLineCommented(&self, line: &str) -> bool {
        self.getAllLineComments()
            .iter()
            .any(|prefix| line.starts_with(prefix))
    }

    pub fn validateHeader(&self, header: &[String], throwIfInvalid: bool) -> HtsResult<bool> {
        if let Some((index, line)) = header
            .iter()
            .enumerate()
            .find(|(_, line)| !self.isLineCommented(line))
        {
            if throwIfInvalid {
                return Err(super::feature::malformed(format!(
                    "ENSEMBL GTF Header line {} is not commented: {line}",
                    index + 1
                )));
            }
            return Ok(false);
        }
        Ok(true)
    }

    fn populateVersionNumber(&mut self) {
        let mut version = DEFAULT_VERSION;
        for line in &self.header {
            for prefix in self.getAllLineComments() {
                if let Some(value) = line
                    .strip_prefix(prefix)
                    .and_then(|s| s.strip_prefix(VERSION_FIELD))
                {
                    version = value.trim_matches(|c: char| c <= ' ');
                }
            }
        }
        self.version = Some(version.to_owned());
    }

    pub(super) fn readActualHeader(
        &mut self,
        reader: &mut impl GtfSource,
    ) -> HtsResult<()> {
        while reader.peek()?.is_some_and(|line| self.isLineCommented(line)) {
            self.header.push(reader.takeLine()?);
        }
        self.validateHeader(&self.header, true)?;
        self.currentLineNum = (self.header.len() as i32).wrapping_add(1);
        self.populateVersionNumber();
        Ok(())
    }

    pub(super) fn validateFeatureSubtype(&self, feature: &GencodeGtfFeature) -> bool {
        Self::validateEnsemblGtfFeature(feature)
    }
    fn validateEnsemblGtfFeature(feature: &GencodeGtfFeature) -> bool {
        feature.kind == "gene"
            || ["transcript_id", "transcript_type", "transcript_name"]
                .iter()
                .all(|field| feature.attrs.contains_key(*field))
    }
}

#[cfg(feature = "htsjdk-jni")]
fn passesFileNameCheck(env: &mut JNIEnv, path: &JObject) -> HtsResult<bool> {
    let name = env
        .call_method(path, "getFileName", "()Ljava/nio/file/Path;", &[])?
        .l()?;
    let name = env
        .call_method(name, "toString", "()Ljava/lang/String;", &[])?
        .l()?;
    Ok(text(env, &name, "toLowerCase")?.ends_with(".gtf"))
}

#[cfg(feature = "htsjdk-jni")]
pub(crate) fn canDecode(env: &mut JNIEnv, path: &JObject) -> HtsResult<bool> {
    if gencode::canDecode(env, path)? || !passesFileNameCheck(env, path)? {
        return Ok(false);
    }
    let codec = EnsemblGtfCodec::default();
    let header = gencode::readHeaderPrefix(env, path, |line| codec.isLineCommented(line))?;
    codec.validateHeader(&header, false)
}
