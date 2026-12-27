//! Borrowed view of a single gatk-bwamem-jni 1.0.4 alignment.
//! These are the getters' values. Sequence and reference starts are zero based.
#![allow(non_snake_case)]
#[derive(Clone, Copy)]
pub struct BwaMemAlignment<'a> {
    pub samFlag: i32,
    pub refId: i32,
    pub refStart: i32,
    pub refEnd: i32,
    pub seqStart: i32,
    pub seqEnd: i32,
    pub mapQual: i32,
    pub nMismatches: i32,
    pub alignerScore: i32,
    pub suboptimalScore: i32,
    pub cigar: Option<&'a str>,
    pub mdTag: Option<&'a str>,
    pub xaTag: Option<&'a str>,
    pub mateRefId: i32,
    pub mateRefStart: i32,
    pub templateLen: i32,
}
