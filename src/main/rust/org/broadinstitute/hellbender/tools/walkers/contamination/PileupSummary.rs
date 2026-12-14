//! The six-column pileup record and its sequencing-sample metadata.
#![allow(non_snake_case)]
use crate::{
    base_utils::simpleBaseToBaseIndex,
    reference_types::{exception_if, text, Failure, HtsResult},
    table_reader::{DataRow, TableReader},
    table_writer::TableWriter,
};
use jni::{
    objects::{JByteArray, JObject},
    JNIEnv,
};
use std::cmp::Ordering;

const COLUMNS: &[&str] = &[
    "contig",
    "position",
    "ref_count",
    "alt_count",
    "other_alt_count",
    "allele_frequency",
];
use crate::java_stack_trace::Site;
const OWNER: &str = "org.broadinstitute.hellbender.tools.walkers.contamination.PileupSummary";
fn site(method: &'static str, line: i32) -> Site {
    Site::new(OWNER, method, "PileupSummary.java", line)
}
fn table_reader_site() -> Site {
    Site::new("org.broadinstitute.hellbender.tools.walkers.contamination.PileupSummary$PileupSummaryTableReader","<init>","PileupSummary.java",189)
}
pub struct PileupSummary {
    contig: String,
    position: i32,
    refCount: i32,
    altCount: i32,
    otherAltsCount: i32,
    totalCount: i32,
    alleleFrequency: f64,
}
pub(crate) fn file<'j>(env: &mut JNIEnv<'j>, raw: &str) -> HtsResult<JObject<'j>> {
    let s = env.new_string(raw)?;
    Ok(env.new_object("java/io/File", "(Ljava/lang/String;)V", &[(&s).into()])?)
}
fn path<'j>(env: &mut JNIEnv<'j>, raw: &str) -> HtsResult<JObject<'j>> {
    let file = file(env, raw)?;
    Ok(env
        .call_method(file, "toPath", "()Ljava/nio/file/Path;", &[])?
        .l()?)
}
fn checked<T>(env: &mut JNIEnv, result: HtsResult<T>, verb: &str, file: &str) -> HtsResult<T> {
    if result.is_err() && exception_if(env, "java/io/IOException")?.is_some() {
        return Err(Failure(
            2,
            format!("Encountered an IO exception while {verb} {file}."),
        ));
    }
    result
}
impl PileupSummary {
    pub fn new(
        contig: String,
        position: i32,
        refCount: i32,
        altCount: i32,
        otherAltsCount: i32,
        alleleFrequency: f64,
    ) -> Self {
        Self {
            contig,
            position,
            refCount,
            altCount,
            otherAltsCount,
            alleleFrequency,
            totalCount: refCount.wrapping_add(altCount).wrapping_add(otherAltsCount),
        }
    }
    /// The pileup supplies its four A,C,G,T counters using ReadPileup.getBaseCounts.
    pub fn fromVariantContext<R: crate::pileup_element::PileupReadBases + ?Sized>(
        env: &mut JNIEnv,
        vc: &JObject,
        pileup: &crate::read_pileup::ReadPileup<R>,
    ) -> Result<Self, Failure> {
        let contig = text(env, vc, "getContig")?;
        let position = env.call_method(vc, "getStart", "()I", &[])?.i()?;
        let key = env.new_string("AF")?;
        let af = env
            .call_method(
                vc,
                "getAttributeAsDouble",
                "(Ljava/lang/String;D)D",
                &[(&key).into(), 0.0.into()],
            )?
            .d()?;
        let allele = env
            .call_method(
                vc,
                "getAlternateAllele",
                "(I)Lhtsjdk/variant/variantcontext/Allele;",
                &[0.into()],
            )?
            .l()?;
        let alleleIndex = |env: &mut JNIEnv, allele: &JObject| -> HtsResult<i32> {
            let bases = JByteArray::from(env.call_method(allele, "getBases", "()[B", &[])?.l()?);
            let mut b = [0];
            env.get_byte_array_region(bases, 0, &mut b)?;
            Ok(simpleBaseToBaseIndex(b[0] as u8))
        };
        let alt = alleleIndex(env, &allele)?;
        let allele = env
            .call_method(
                vc,
                "getReference",
                "()Lhtsjdk/variant/variantcontext/Allele;",
                &[],
            )?
            .l()?;
        let reference = alleleIndex(env, &allele)?;
        let baseCounts = pileup
            .getBaseCounts()
            .map_err(|e| Failure(3, format!("java.lang.ArrayIndexOutOfBoundsException: {e}")))?;
        let count = |i: i32| {
            baseCounts.get(i as usize).copied().ok_or_else(||Failure(3,format!("java.lang.ArrayIndexOutOfBoundsException: Index {i} out of bounds for length 4")))
        };
        let alt = count(alt)?;
        let reference = count(reference)?;
        let total = baseCounts.into_iter().fold(0i32, i32::wrapping_add);
        Ok(Self::new(
            contig,
            position,
            reference,
            alt,
            total.wrapping_sub(alt).wrapping_sub(reference),
            af,
        ))
    }
    pub fn getContig(&self) -> &str {
        &self.contig
    }
    pub fn getStart(&self) -> i32 {
        self.position
    }
    pub fn getEnd(&self) -> i32 {
        self.position
    }
    pub fn getRefCount(&self) -> i32 {
        self.refCount
    }
    pub fn getAltCount(&self) -> i32 {
        self.altCount
    }
    pub fn getOtherAltCount(&self) -> i32 {
        self.otherAltsCount
    }
    pub fn getTotalCount(&self) -> i32 {
        self.totalCount
    }
    pub fn getAlleleFrequency(&self) -> f64 {
        self.alleleFrequency
    }
    pub fn getRefFrequency(&self) -> f64 {
        1.0 - self.alleleFrequency
    }
    pub fn getAltFraction(&self) -> f64 {
        if self.totalCount == 0 {
            0.0
        } else {
            self.altCount as f64 / self.totalCount as f64
        }
    }
    pub fn getMinorAlleleFraction(&self, env: &mut JNIEnv) -> Result<f64, Failure> {
        let af = self.getAltFraction();
        Ok(env
            .call_static_method(
                "org/apache/commons/math3/util/FastMath",
                "min",
                "(DD)D",
                &[af.into(), (1.0 - af).into()],
            )?
            .d()?)
    }
    pub fn readFromFile(
        env: &mut JNIEnv,
        file: &str,
    ) -> Result<(Option<String>, Vec<Self>), Failure> {
        env.with_local_frame(32, |env| {
            let result = (|| {
                let path = path(env, file)?;
                let mut reader = PileupSummaryTableReader::new(env, &path)
                    .map_err(|e| e.at_runtime(&[table_reader_site(), site("readFromFile", 138)]))?;
                let rows = reader.toList(env);
                let close = reader.close(env);
                Ok((reader.0.metadata.remove("SAMPLE"), {
                    let rows = rows?;
                    close?;
                    rows
                }))
            })();
            checked(env, result, "reading from", file)
        })
    }
    pub fn writeToFile(
        env: &mut JNIEnv,
        sample: &str,
        records: &[Self],
        output: &str,
    ) -> Result<(), Failure> {
        let result = (|| {
            let path = path(env, output)?;
            let mut writer = PileupSummaryTableWriter::new(env, &path)?;
            let r = writer
                .writeMetadata(env, "SAMPLE", sample)
                .and_then(|()| writer.writeAllRecords(env, records));
            let close = writer.close(env);
            r.and(close)
        })();
        checked(env, result, "writing to", output)
    }
    pub fn writeFilesToFile(
        env: &mut JNIEnv,
        inputs: &[String],
        output: &str,
    ) -> Result<(), Failure> {
        let result = (|| {
            let out = path(env, output)?;
            let mut writer = PileupSummaryTableWriter::new(env, &out)?;
            let mut sample = None::<String>;
            let r = inputs.iter().try_for_each(|file|env.with_local_frame(32, |env|{
                let result=(||{
                    let path=path(env,file)?;
                    let mut reader=PileupSummaryTableReader::new(env,&path)?;
                    let inner=(||{
                        let this=reader.0.metadata.get("SAMPLE");
                        if sample.is_none(){
                            let value=this.ok_or_else(||{
                                let error=Failure(3,"java.lang.IllegalArgumentException: Null object is not allowed here.".into());
                                error.at_runtime(&[
                                    Site::new("org.broadinstitute.hellbender.utils.Utils","nonNull","Utils.java",643),
                                    Site::new("org.broadinstitute.hellbender.utils.Utils","nonNull","Utils.java",631),
                                    Site::new("org.broadinstitute.hellbender.utils.tsv.TableWriter","writeMetadata","TableWriter.java",183),
                                    site("writeToFile",115)])
                            })?;
                            writer.writeMetadata(env,"SAMPLE",value)?;
                            sample=Some(value.clone());
                        }
                        let this=this.ok_or_else(||{
                            let msg="java.lang.NullPointerException: Cannot invoke \"String.equals(Object)\" because \"thisSample\" is null";
                            site("writeToFile",120).native(Failure(3,msg.into()))
                        })?;
                        if let Some(first)=&sample {
                            if first!=this {
                                let msg=format!("Bad input: Combining PileupSummaryTables from different samples is not supported. Got samples {first} and {this}");
                                return Err(Failure(2,msg));
                            }
                        }
                        let rows=reader.toList(env)?;
                        writer.writeAllRecords(env,&rows)
                    })();
                    let close=reader.close(env);
                    inner.and(close)
                })();
                checked(env,result,"reading from",file)
            }));
            let close = writer.close(env);
            r.and(close)
        })();
        checked(env, result, "writing to", output)
    }
}
/// The table API used directly by GetPileupSummaries during traversal.
pub struct PileupSummaryTableWriter<'j>(TableWriter<'j>);
impl<'j> PileupSummaryTableWriter<'j> {
    pub fn new(env: &mut JNIEnv<'j>, output: &JObject) -> Result<Self, Failure> {
        Ok(Self(TableWriter::new(env, output)?))
    }
    pub fn writeMetadata(&self, env: &mut JNIEnv, key: &str, value: &str) -> Result<(), Failure> {
        self.0.writeMetadata(env, key, value)
    }
    pub fn writeComment(&self, env: &mut JNIEnv, comment: &str) -> Result<(), Failure> {
        self.0.writeComment(env, comment)
    }
    pub fn writeHeaderIfApplies(&mut self, env: &mut JNIEnv) -> Result<(), Failure> {
        self.0.writeHeaderIfApplies(env, COLUMNS)
    }
    fn composeLine(
        env: &mut JNIEnv,
        record: &PileupSummary,
        line: &mut crate::data_line::DataLine,
    ) -> HtsResult<()> {
        line.set("contig", record.getContig().to_owned())?;
        line.set_long("position", record.getStart().into())?;
        line.set_long("ref_count", record.getRefCount().into())?;
        line.set_long("alt_count", record.getAltCount().into())?;
        line.set_long("other_alt_count", record.getOtherAltCount().into())?;
        line.set_double(env, "allele_frequency", record.getAlleleFrequency())
    }
    pub fn writeRecord(&mut self, env: &mut JNIEnv, record: &PileupSummary) -> Result<(), Failure> {
        env.with_local_frame(24, |env| {
            self.0.writeRecord(env, COLUMNS, |env, line| {
                Self::composeLine(env, record, line)
            })
        })
    }
    pub fn writeAllRecords<'a>(
        &mut self,
        env: &mut JNIEnv,
        records: impl IntoIterator<Item = &'a PileupSummary>,
    ) -> Result<(), Failure> {
        for record in records {
            self.writeRecord(env, record)?;
        }
        Ok(())
    }
    pub fn flush(&mut self, env: &mut JNIEnv) -> Result<(), Failure> {
        self.0.flush(env, COLUMNS)
    }
    pub fn close(&mut self, env: &mut JNIEnv) -> Result<(), Failure> {
        self.0.close(env, COLUMNS)
    }
}
struct PileupSummaryTableReader<'j>(TableReader<'j>);
impl<'j> PileupSummaryTableReader<'j> {
    fn new(env: &mut JNIEnv<'j>, path: &JObject) -> HtsResult<Self> {
        Ok(Self(TableReader::new(env, path)?))
    }
    fn createRecord(env: &mut JNIEnv, line: DataRow) -> HtsResult<PileupSummary> {
        Ok(PileupSummary::new(
            line.get("contig")?.to_owned(),
            line.getInt(env, "position")?,
            line.getInt(env, "ref_count")?,
            line.getInt(env, "alt_count")?,
            line.getInt(env, "other_alt_count")?,
            line.getDouble(env, "allele_frequency")?,
        ))
    }
    fn toList(&mut self, env: &mut JNIEnv) -> HtsResult<Vec<PileupSummary>> {
        self.0.toList(env, Self::createRecord)
    }
    fn close(&self, env: &mut JNIEnv) -> HtsResult<()> {
        self.0.close(env)
    }
}
pub struct PileupSummaryComparator {
    contigsInOrder: Vec<String>,
}
impl PileupSummaryComparator {
    pub fn fromSequenceDictionary(env: &mut JNIEnv, dictionary: &JObject) -> Result<Self, Failure> {
        let contigs = crate::reference_types::get_sequences(env, dictionary)?
            .into_iter()
            .map(|(name, _)| name)
            .collect();
        Ok(Self::new(contigs))
    }
    pub fn new(contigsInOrder: Vec<String>) -> Self {
        Self { contigsInOrder }
    }
    pub fn compare(&self, a: &PileupSummary, b: &PileupSummary) -> Ordering {
        let index = |s: &str| self.contigsInOrder.iter().position(|name| name == s);
        index(a.getContig())
            .cmp(&index(b.getContig()))
            .then_with(|| a.position.cmp(&b.position))
    }
}
