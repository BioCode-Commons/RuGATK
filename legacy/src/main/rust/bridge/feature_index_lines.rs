//! Adapts the original HTSJDK index creator to GATK codecs ported to Rust.
//! Mirrors IndexFactory.FeatureIterator.readNextFeature's one-record lookahead,
//! cached physical position (including skipped rows), and chromosome checks.
#![allow(non_snake_case)]
use crate::{
    feature_codec::Feature,
    feature_manager::GatkCodec,
    gtf_codec::AbstractGtfCodec,
    reference_types::{text, Failure, HtsResult},
    refseq_codec,
};
use jni::{
    objects::{JObject, JString},
    JNIEnv,
};
use std::collections::HashMap;
pub(crate) struct Lines<'j> {
    source: JObject<'j>,
    next: Option<String>,
    position: i64,
}
fn positional_stream<'j>(env: &mut JNIEnv<'j>, path: &JObject) -> HtsResult<JObject<'j>> {
    Ok(env
        .call_static_method(
            "htsjdk/tribble/index/IndexFactory$FeatureIterator",
            "initIndexablePositionalStream",
            "(Ljava/nio/file/Path;)Lhtsjdk/tribble/readers/PositionalBufferedStream;",
            &[path.into()],
        )?
        .l()?)
}
impl<'j> Lines<'j> {
    fn open(env: &mut JNIEnv<'j>, path: &JObject, compressed: bool) -> HtsResult<Self> {
        let stream = if compressed {
            env.call_static_method(
                "htsjdk/tribble/index/IndexFactory$FeatureIterator",
                "initIndexableBlockCompressedStream",
                "(Ljava/nio/file/Path;)Lhtsjdk/samtools/util/BlockCompressedInputStream;",
                &[path.into()],
            )?
            .l()?
        } else {
            positional_stream(env, path)?
        };
        let ascii = env
            .call_static_method(
                "htsjdk/tribble/readers/AsciiLineReader",
                "from",
                "(Ljava/io/InputStream;)Lhtsjdk/tribble/readers/AsciiLineReader;",
                &[(&stream).into()],
            )?
            .l()?;
        let source = env.new_object(
            "htsjdk/tribble/readers/AsciiLineReaderIterator",
            "(Lhtsjdk/tribble/readers/AsciiLineReader;)V",
            &[(&ascii).into()],
        )?;
        let mut this = Self {
            source,
            next: None,
            position: 0,
        };
        this.advance(env)?;
        Ok(this)
    }
    fn advance(&mut self, env: &mut JNIEnv) -> HtsResult<()> {
        self.position = env
            .call_method(&self.source, "getPosition", "()J", &[])?
            .j()?;
        self.next = if env.call_method(&self.source, "hasNext", "()Z", &[])?.z()? {
            let value = JString::from(
                env.call_method(&self.source, "next", "()Ljava/lang/String;", &[])?
                    .l()?,
            );
            let s = env.get_string(&value)?.into();
            env.delete_local_ref(value)?;
            Some(s)
        } else {
            None
        };
        Ok(())
    }
    pub fn peek(&self) -> Option<&str> {
        self.next.as_deref()
    }
    pub fn take(&mut self, env: &mut JNIEnv) -> HtsResult<Option<String>> {
        let row = self.next.take();
        self.advance(env)?;
        Ok(row)
    }
}
enum Decoder {
    Gtf(AbstractGtfCodec),
    Xsv(crate::xsv_codec::XsvLocatableTableCodec, bool),
    Record(GatkCodec),
}
impl Decoder {
    fn open(env: &mut JNIEnv, lines: &mut Lines, codec: GatkCodec) -> HtsResult<Self> {
        use GatkCodec::*;
        match codec {
            Gtf(is_gencode) => Ok(Self::Gtf(AbstractGtfCodec::readHeader(
                env, lines, is_gencode,
            )?)),
            Xsv(config) => Ok(Self::Xsv(
                crate::xsv_codec::XsvLocatableTableCodec::readActualHeader(
                    env, lines, config, false,
                )?,
                false,
            )),
            Annotated(config) => Ok(Self::Xsv(
                crate::xsv_codec::XsvLocatableTableCodec::readActualHeader(
                    env, lines, config, true,
                )?,
                true,
            )),
            _ => {
                match codec {
                    ReadDepth => crate::rd_codec::readActualHeader(env, lines)?,
                    Table => crate::table_codec::readActualHeader(env, lines)?,
                    Count => crate::count_codec::readActualHeader(env, lines)?,
                    _ => {}
                }
                Ok(Self::Record(codec))
            }
        }
    }
    fn next_feature(
        &mut self,
        env: &mut JNIEnv,
        lines: &mut Lines,
        name: &str,
        meter: &mut crate::progress_meter::ProgressMeter,
    ) -> HtsResult<Option<(i64, Feature)>> {
        let pos = lines.position;
        while lines.peek().is_some() {
            crate::progress_reporting_delegating_codec::beforeDecode(env, meter)?;
            let found = match self {
                Self::Gtf(codec) => codec.decode(env, lines)?.map(Into::into),
                Self::Xsv(codec, annotated) => {
                    let line = lines.take(env)?.unwrap();
                    env.with_local_frame(12, |env| codec.decode(env, &line, *annotated))?
                }
                Self::Record(codec) => {
                    let line = lines.take(env)?.unwrap();
                    env.with_local_frame(12, |env| match codec {
                        GatkCodec::RefSeq => {
                            Ok(refseq_codec::decodeLoc(env, &line, name)?.map(Into::into))
                        }
                        GatkCodec::SplitRead => crate::sr_codec::decode(env, &line),
                        GatkCodec::PairedEnd => crate::pe_codec::decode(env, &line),
                        GatkCodec::SiteDepth => crate::sd_codec::decode(env, &line),
                        GatkCodec::ReadDepth => crate::rd_codec::decode(env, &line),
                        GatkCodec::Baf => crate::baf_codec::decode(env, &line),
                        GatkCodec::Table => crate::table_codec::decode(&line),
                        GatkCodec::Count => crate::count_codec::decode(env, &line),
                        GatkCodec::Pileup => crate::pileup_codec::decodeLoc(env, &line),
                        _ => unreachable!("stateful codecs have their own decoder"),
                    })?
                }
            };
            meter.update(env, |_| {
                Ok(found
                    .as_ref()
                    .map(|f| (f.getContig().to_owned(), f.getStart())))
            })?;
            if let Some(f) = found {
                return Ok(Some((pos, f)));
            }
        }
        crate::progress_reporting_delegating_codec::onEnd(env, meter)?;
        Ok(None)
    }
}
fn feature<'j>(env: &mut JNIEnv<'j>, interval: &Feature) -> HtsResult<JObject<'j>> {
    let contig = env.new_string(interval.getContig())?;
    Ok(env.new_object(
        "htsjdk/tribble/SimpleFeature",
        "(Ljava/lang/String;II)V",
        &[
            (&contig).into(),
            interval.getStart().into(),
            interval.getEnd().into(),
        ],
    )?)
}
pub(crate) fn createIndex<'j>(
    env: &mut JNIEnv<'j>,
    path: &JObject,
    codec: GatkCodec,
    input: &JObject,
    out: Option<&JObject>,
) -> HtsResult<JObject<'j>> {
    let name = text(env, path, "toString")?;
    if matches!(codec, GatkCodec::Bci(_)) {
        let input = positional_stream(env, path)?;
        return crate::bci_codec::makeIndexableSourceFromStream(&input);
    }
    let compressed = env
        .call_static_method(
            "htsjdk/samtools/util/IOUtil",
            "hasBlockCompressedExtension",
            "(Ljava/nio/file/Path;)Z",
            &[path.into()],
        )?
        .z()?;
    let creator = if compressed {
        if let Some(out) = out {
            if !text(env, out, "getURIString")?.ends_with(".tbi") {
                return Err(Failure(
                    2,
                    format!(
                        "The index for {} must be written to a file with a \".tbi\" extension",
                        text(env, input, "toString")?
                    ),
                ));
            }
        }
        let (flags, end, comment, skip): (i32, i32, u16, i32) = match codec {
            GatkCodec::ReadDepth => (65536, 3, b'#' as u16, 1),
            GatkCodec::Baf | GatkCodec::PairedEnd | GatkCodec::SiteDepth | GatkCodec::SplitRead => {
                (65536, 2, b'#' as u16, 0)
            }
            GatkCodec::Count => (0, 3, b'@' as u16, 0),
            GatkCodec::Pileup => (0, 0, b'#' as u16, 0),
            _ => unreachable!("other owned codecs accept only uncompressed suffixes"),
        };
        let format = env.new_object(
            "htsjdk/tribble/index/tabix/TabixFormat",
            "(IIIICI)V",
            &[
                flags.into(),
                1.into(),
                2.into(),
                end.into(),
                comment.into(),
                skip.into(),
            ],
        )?;
        env.new_object(
            "htsjdk/tribble/index/tabix/TabixIndexCreator",
            "(Lhtsjdk/samtools/SAMSequenceDictionary;Lhtsjdk/tribble/index/tabix/TabixFormat;)V",
            &[(&JObject::null()).into(), (&format).into()],
        )?
    } else {
        let balance = env
            .get_static_field(
                "htsjdk/tribble/index/IndexFactory$IndexBalanceApproach",
                "FOR_SEEK_TIME",
                "Lhtsjdk/tribble/index/IndexFactory$IndexBalanceApproach;",
            )?
            .l()?;
        env.new_object(
            "htsjdk/tribble/index/DynamicIndexCreator",
            "(Ljava/nio/file/Path;Lhtsjdk/tribble/index/IndexFactory$IndexBalanceApproach;)V",
            &[path.into(), (&balance).into()],
        )?
    };
    let mut lines = Lines::open(env, path, compressed)?;
    let mut decoder = Decoder::open(env, &mut lines, codec)?;
    let mut meter = crate::progress_meter::ProgressMeter::new(
        crate::progress_meter::ProgressMeter::DEFAULT_SECONDS_BETWEEN_UPDATES,
    )?;
    let mut next = decoder.next_feature(env, &mut lines, &name, &mut meter)?;
    let mut previous: Option<Feature> = None;
    let mut first = HashMap::new();
    while let Some((offset, current)) = next {
        next = decoder.next_feature(env, &mut lines, &name, &mut meter)?;
        env.with_local_frame(8,|env|->HtsResult<()>{
            let last=match &previous{Some(p)=>feature(env,p)?,None=>JObject::null()};
            let item=feature(env,&current)?;
            env.call_static_method("htsjdk/tribble/index/IndexFactory","checkSorted","(Ljava/nio/file/Path;Lhtsjdk/tribble/Feature;Lhtsjdk/tribble/Feature;)V",&[path.into(),(&last).into(),(&item).into()])?;
            if previous.as_ref().is_none_or(|p|p.getContig()!=current.getContig()){
                let fmt=|p:&Feature|format!("{}:{}-{}",p.getContig(),p.getStart(),p.getEnd());
                if let Some(seen)=first.insert(current.getContig().to_owned(),fmt(&current)){
                    let prev=fmt(previous.as_ref().unwrap());let this=fmt(&current);
                    return Err(Failure(2,format!("Error while trying to create index for {name}. Error was: htsjdk.tribble.TribbleException.MalformedFeatureFile: Input file must have contiguous chromosomes. Saw feature {seen} followed later by {prev} and then {this}, for input source: {name}")));
                }
            }
            env.call_method(&creator,"addFeature","(Lhtsjdk/tribble/Feature;J)V",&[(&item).into(),offset.into()])?;Ok(())
        })?;
        previous = Some(current);
    }
    env.call_method(&lines.source, "close", "()V", &[])?;
    Ok(env
        .call_method(
            creator,
            "finalizeIndex",
            "(J)Lhtsjdk/tribble/index/Index;",
            &[lines.position.into()],
        )?
        .l()?)
}

// FeatureDataSource can request the header of a GATK-owned ASCII codec without
// traversing its records. Return the runtime header type for Java's checked cast.
pub(crate) fn readHeaderClass(
    env: &mut JNIEnv,
    path: &JObject,
    raw: &str,
    codec: GatkCodec,
    compressed: bool,
) -> HtsResult<Option<&'static str>> {
    use GatkCodec::*;
    let class=match &codec{
        RefSeq|Baf|SiteDepth|SplitRead|PairedEnd|Pileup=>None,
        Gtf(_)|Table|Xsv(_)=>Some("java.util.ArrayList"),
        ReadDepth=>Some("org.broadinstitute.hellbender.tools.sv.SVFeaturesHeader"),
        Count=>Some("org.broadinstitute.hellbender.tools.copynumber.formats.metadata.SimpleSampleLocatableMetadata"),
        Annotated(_)=>Some("org.broadinstitute.hellbender.tools.copynumber.utils.annotatedinterval.AnnotatedIntervalHeader"),
        Bci(className)=>{crate::block_compressed_interval_stream::readFeatureHeader(env,raw,className)?;return Ok(Some("org.broadinstitute.hellbender.tools.sv.SVFeaturesHeader"));}
    };
    let mut source = Lines::open(env, path, compressed)?;
    let result = Decoder::open(env, &mut source, codec);
    let close = env
        .call_method(&source.source, "close", "()V", &[])
        .map_err(Failure::from);
    result?;
    close?;
    Ok(class)
}
