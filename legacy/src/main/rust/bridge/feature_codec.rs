//! Location-bearing subset passed to HTSJDK IndexCreator.addFeature. Some GATK SV
//! feature types allow coordinates that the GATK SimpleInterval constructor rejects.
#![allow(non_snake_case)]
use crate::{
    reference_types::{Failure, HtsResult},
    simple_interval::SimpleInterval,
};
use jni::JNIEnv;
pub(crate) struct Feature {
    contig: String,
    start: i32,
    end: i32,
}
impl Feature {
    pub(crate) fn new(contig: &str, start: i32, end: i32) -> Self {
        Self {
            contig: contig.to_owned(),
            start,
            end,
        }
    }
    pub(crate) fn point(contig: &str, pos: i32) -> Self {
        Self::new(contig, pos, pos)
    }
    pub(crate) fn getContig(&self) -> &str {
        &self.contig
    }
    pub(crate) fn getStart(&self) -> i32 {
        self.start
    }
    pub(crate) fn getEnd(&self) -> i32 {
        self.end
    }
}
impl From<SimpleInterval> for Feature {
    fn from(s: SimpleInterval) -> Self {
        Self::new(s.getContig(), s.getStart(), s.getEnd())
    }
}
pub(crate) fn illegal(message: impl std::fmt::Display) -> Failure {
    Failure(3, format!("java.lang.IllegalArgumentException: {message}"))
}
pub(crate) fn columns(line: &str, n: usize) -> HtsResult<Vec<&str>> {
    let t: Vec<_> = line.split('\t').collect();
    if t.len() != n {
        return Err(illegal(format!("Invalid number of columns: {}", t.len())));
    }
    Ok(t)
}
pub(crate) fn parseUnsignedInt(env: &mut JNIEnv, value: &str) -> HtsResult<i32> {
    if let Ok(n) = value.parse::<u32>() {
        return Ok(n as i32);
    }
    let s = env.new_string(value)?;
    Ok(env
        .call_static_method(
            "java/lang/Integer",
            "parseUnsignedInt",
            "(Ljava/lang/String;)I",
            &[(&s).into()],
        )?
        .i()?)
}
pub(crate) fn parseInt(env: &mut JNIEnv, value: &str) -> HtsResult<i32> {
    if let Ok(n) = value.parse::<i32>() {
        return Ok(n);
    }
    let s = env.new_string(value)?;
    match env.call_static_method(
        "java/lang/Integer",
        "parseInt",
        "(Ljava/lang/String;)I",
        &[(&s).into()],
    ) {
        Ok(n) => Ok(n.i()?),
        Err(e) => Err(crate::reference_types::pending(
            env,
            Failure(3, e.to_string()),
        )),
    }
}
