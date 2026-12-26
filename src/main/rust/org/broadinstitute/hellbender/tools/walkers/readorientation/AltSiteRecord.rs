//! Non-singleton alternate observations from CollectF1R2Counts.
#![allow(non_snake_case)]
use crate::{failure::{Failure, HtsResult}, nucleotide::Nucleotide};
#[cfg(feature="htsjdk-jni")]
use crate::{
    artifact_prior::reverseComplement,
    f1r2_filter_constants::isCanonical,
    f1r2_filter_utils::parseBase,
    java_stack_trace::Site,
    record_table::{finish, iterator_result, translate_io},
    table_reader::{DataRow, TableReader},
    table_utils::SAMPLE_METADATA_TAG,
};
#[cfg(feature="htsjdk-jni")]
use jni::{objects::JObject, JNIEnv};
#[derive(Clone)]
pub struct AltSiteRecord {
    referenceContext: String,
    refCount: i32,
    altCount: i32,
    refF1R2: i32,
    altF1R2: i32,
    altAllele: Nucleotide,
}
impl AltSiteRecord {
    pub fn new(
        referenceContext: String,
        refCount: i32,
        altCount: i32,
        refF1R2: i32,
        altF1R2: i32,
        altAllele: Nucleotide,
    ) -> HtsResult<Self> {
        if !altAllele.isStandard() {
            return Err(Failure(3,format!("java.lang.IllegalArgumentException: altAllele must be one of {{A,C,G,T}} but got {}",altAllele.encodeAsString())));
        }
        Ok(Self {
            referenceContext,
            refCount,
            altCount,
            refF1R2,
            altF1R2,
            altAllele,
        })
    }
    pub fn getReferenceContext(&self) -> &str {
        &self.referenceContext
    }
    pub fn getRefCount(&self) -> i32 {
        self.refCount
    }
    pub fn getAltCount(&self) -> i32 {
        self.altCount
    }
    pub fn getRefF1R2(&self) -> i32 {
        self.refF1R2
    }
    pub fn getAltF1R2(&self) -> i32 {
        self.altF1R2
    }
    pub fn getDepth(&self) -> i32 {
        self.refCount.wrapping_add(self.altCount)
    }
    pub fn getAltAllele(&self) -> Nucleotide {
        self.altAllele
    }
    #[cfg(all(feature="jvm-free",not(feature="htsjdk-jni")))]
    pub fn getReverseComplementOfRecord(&self) -> HtsResult<Self> {
        let rc = ruhtsjdk::htsjdk::samtools::util::SequenceUtil::reverseComplement(&self.referenceContext);
        if rc <= self.referenceContext {
            Self::new(rc, self.refCount, self.altCount, self.refCount.wrapping_sub(self.refF1R2),
                self.altCount.wrapping_sub(self.altF1R2), self.altAllele.complement())
        } else {
            Err(Failure(3,"java.lang.IllegalStateException: for consistency, don't make the revcomp record of a canonical reference context".into()))
        }
    }
}
#[cfg(feature="htsjdk-jni")]
impl AltSiteRecord {
    pub fn getReverseComplementOfRecord(&self, env: &mut JNIEnv) -> HtsResult<Self> {
        if isCanonical(env, &self.referenceContext)? {
            return Err(Failure(3,"java.lang.IllegalStateException: for consistency, don't make the revcomp record of a canonical reference context".into()));
        }
        Self::new(
            reverseComplement(env, &self.referenceContext)?,
            self.refCount,
            self.altCount,
            self.refCount.wrapping_sub(self.refF1R2),
            self.altCount.wrapping_sub(self.altF1R2),
            self.altAllele.complement(),
        )
    }
    fn createRecord(env: &mut JNIEnv, data: DataRow) -> HtsResult<Self> {
        let ctx = data.get_enum("context")?.to_owned();
        let mut num = |key: &str| -> HtsResult<i32> {
            let value = env.new_string(data.get_enum(key)?)?;
            Ok(env
                .call_static_method(
                    "java/lang/Integer",
                    "parseInt",
                    "(Ljava/lang/String;)I",
                    &[(&value).into()],
                )?
                .i()?)
        };
        let r = num("ref_count")?;
        let a = num("alt_count")?;
        let rf = num("ref_f1r2")?;
        let af = num("alt_f1r2")?;
        // Upstream parses this column even though getDepth uses refCount + altCount.
        num("depth")?;
        Self::new(ctx, r, a, rf, af, parseBase(data.get_enum("alt")?)?)
    }
    pub fn readAltSiteRecords(
        env: &mut JNIEnv,
        path: &JObject,
    ) -> HtsResult<(Option<String>, Vec<Self>)> {
        let result = (|| {
            let mut reader = TableReader::new(env, path)?;
            let sample = reader.metadata.remove(SAMPLE_METADATA_TAG);
            let rows = reader.toList(env, Self::createRecord);
            let rows = iterator_result(env, rows);
            finish(env, rows, |env| reader.close(env)).map(|v| (sample, v))
        })();
        translate_io(
            env,
            result,
            path,
            "reading from",
            Site::new(
                "org.broadinstitute.hellbender.tools.walkers.readorientation.AltSiteRecord",
                "readAltSiteRecords",
                "AltSiteRecord.java",
                147,
            ),
        )
    }
}
