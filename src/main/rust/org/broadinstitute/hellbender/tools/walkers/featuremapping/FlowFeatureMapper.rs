//! GATK FlowFeatureMapper. Coordinate-ordered input with the same equal-position
//! priority queue tie behavior as java.util.PriorityQueue.
#![allow(non_snake_case)]
#[path = "FlowFeatureMapperArgumentCollection.rs"]
mod args;
#[path = "FeatureMapper.rs"]
mod mapper;
#[path = "SNVMapper.rs"]
mod snv;
use crate::{
    abstract_concordance_walker::getDateTimeForDisplay,
    compare_matrix::fixedDigits,
    failure::{Failure, HtsResult},
    flow_based_argument_collection_native::FlowBasedArgumentCollection,
    flow_based_key_codec::baseArrayToKey,
    flow_based_read_native::{ClippedRead, FlowBasedRead},
    flow_based_read_utils_native::{getReadGroupInfo, ReadGroupInfo},
    gvcf_block_combiner_native::GVCFBlockCombiner,
    qual_quantizer::log10,
    queryname_sam::{exception, getCommandLine},
    read_walker_native::sam::{sam_specs, traverse_sam},
    reference_context_native::ReferenceContext,
    variant_walker_base_native::{enabled, internal, writerError, VariantWalkerBase},
};
use args::FlowFeatureMapperArgumentCollection;
use mapper::{FeatureMapper, FilterStatus};
use ruhtsjdk::htsjdk::{
    samtools::{util::SequenceUtil, SAMFileHeader, SAMRecord, SAMSequenceDictionary, SortOrder},
    variant::{
        variantcontext::{writer::VariantContextWriter, Allele, VariantContextBuilder},
        vcf::{
            VCFHeader, VCFHeaderFields, VCFHeaderLine, VCFHeaderLineCount, VCFHeaderLineType as Ty,
            VCFInfoHeaderLine, VCFMetadataLine, VCFSimpleHeaderLine, VCFStandardHeaderLines,
        },
    },
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use snv::SNVMapper;
use std::{collections::HashMap, ffi::OsString, process::ExitCode, rc::Rc};

struct CopyAttrInfo {
    name: String,
    id: String,
    ty: Ty,
    desc: String,
}
impl CopyAttrInfo {
    fn new(raw: &str, prefix: &str) -> HtsResult<Self> {
        let mut tokens = raw.trim_end_matches(',').splitn(3, ',');
        let name = tokens.next().unwrap_or_default().to_owned();
        let ty = tokens
            .next()
            .map(|t| {
                Ty::valueOf(t).map_err(|_| {
                    exception(
                        "java.lang.IllegalArgumentException",
                        format!("No enum constant htsjdk.variant.vcf.VCFHeaderLineType.{t}"),
                    )
                })
            })
            .transpose()?
            .unwrap_or(Ty::String);
        let desc = tokens
            .next()
            .map(str::to_owned)
            .unwrap_or_else(|| format!("copy-attr: {name}"));
        Ok(Self {
            id: format!("{prefix}{name}"),
            name,
            ty,
            desc,
        })
    }
    fn addTo(&self, vcb: &mut VariantContextBuilder, read: &SAMRecord) -> HtsResult<()> {
        use ruhtsjdk::htsjdk::samtools::{util::FormatUtil, SAMTagValue as Tag};
        use rupicard_jdk::java::lang::{double::floatToString, integer::parseInt, j_str::JStr};
        let Some(value) = read
            .getAttribute(self.name.as_str())
            .map_err(|e| exception(e.className(), e))?
        else {
            return Ok(());
        };
        let text = || -> HtsResult<String> {
            Ok(match value {
                Tag::Byte(x) => x.to_string(),
                Tag::Short(x) => x.to_string(),
                Tag::Integer(x) => x.to_string(),
                Tag::Long(x) => x.to_string(),
                Tag::Character(x) => String::from_utf16_lossy(&[*x]),
                Tag::Float(x) => floatToString(*x),
                Tag::String(x) => x.to_owned(),
                Tag::ByteArray(x) => String::from_utf8_lossy(&x.toVec()).into_owned(),
                _ => {
                    return Err(exception(
                        "java.lang.UnsupportedOperationException",
                        "FlowFeatureMapper cannot serialize JVM array identity hashes",
                    ))
                }
            })
        };
        // The adapter reports "integer" for both failed narrow conversions.
        let invalid = || {
            exception(
                "org.broadinstitute.hellbender.exceptions.GATKException$ReadAttributeTypeMismatch",
                format!(
                    "Attribute {} not of (or convertible to) type integer",
                    self.name
                ),
            )
        };
        match self.ty {
            Ty::Integer => {
                let n = if let Tag::Integer(x) = value {
                    *x
                } else {
                    parseInt(&JStr::from(text()?.as_str())).map_err(|_| invalid())?
                };
                vcb.attribute(&self.id, n);
            }
            Ty::Float => {
                let n = if let Tag::Float(x) = value {
                    *x
                } else {
                    FormatUtil::new()
                        .parseFloat(&text()?)
                        .map_err(|_| invalid())?
                };
                vcb.attribute(&self.id, n);
            }
            _ => {
                vcb.attribute(&self.id, text()?);
            }
        }
        Ok(())
    }
}

struct ReadContext {
    read: SAMRecord,
    start: i32,
    end: i32,
    reference: Vec<u8>,
}
struct MappedFeature {
    rc: Rc<ReadContext>,
    readBasesOffset: usize,
    refBase: u8,
    start: i32,
    index: i32,
    nonIdentMBasesOnRead: i32,
    featuresOnRead: i32,
    refEditDistance: i32,
    score: f64,
    scoreForBase: Option<[f64; 4]>,
    median: Option<[i32; 2]>,
    mean: Option<[i32; 2]>,
    adjacentRefDiff: bool,
}
impl MappedFeature {
    fn before(&self, other: &Self) -> bool {
        (self.rc.read.getReferenceName(), self.start)
            < (other.rc.read.getReferenceName(), other.start)
    }
}

#[derive(Default)]
struct FeatureQueue(Vec<MappedFeature>);
impl FeatureQueue {
    fn add(&mut self, value: MappedFeature) {
        let mut k = self.0.len();
        self.0.push(value);
        while k > 0 {
            let p = (k - 1) / 2;
            if !self.0[k].before(&self.0[p]) {
                break;
            }
            self.0.swap(k, p);
            k = p;
        }
    }
    fn poll(&mut self) -> MappedFeature {
        let out = self.0.swap_remove(0);
        let mut i = 0;
        while i < self.0.len() / 2 {
            let mut j = 2 * i + 1;
            if j + 1 < self.0.len() && self.0[j + 1].before(&self.0[j]) {
                j += 1
            }
            if !self.0[j].before(&self.0[i]) {
                break;
            }
            self.0.swap(i, j);
            i = j;
        }
        out
    }
}

pub(crate) struct FlowFeatureMapper {
    fmArgs: FlowFeatureMapperArgumentCollection,
    fbargs: FlowBasedArgumentCollection,
    includeQcFailedReads: bool,
    groups: HashMap<String, ReadGroupInfo>,
    reference: Option<ReferenceContext>,
    vcfWriter: Box<dyn VariantContextWriter>,
    gvcf: Option<GVCFBlockCombiner>,
    mapper: SNVMapper,
    flow: FlowBasedRead,
    readQueue: Vec<Rc<ReadContext>>,
    featureQueue: FeatureQueue,
}
impl FlowFeatureMapper {
    pub(crate) const ARGUMENTS: &'static [(Spec<'static>, Option<&'static str>)] =
        FlowFeatureMapperArgumentCollection::ARGUMENTS;
    pub(crate) fn run_os(args: &[OsString]) -> ExitCode {
        let mut specs: Vec<_> = Self::ARGUMENTS
            .iter()
            .chain(FlowBasedArgumentCollection::ARGUMENTS.iter())
            .map(|(s, _)| *s)
            .collect();
        specs.extend([
            Spec::new("emit-ref-confidence", "ERC", false, false),
            Spec::new("gvcf-gq-bands", "GQB", false, true),
            Spec::new("floor-blocks", "", true, false),
            Spec::new("include-qc-failed-reads", "", true, false),
            Spec::new("create-output-variant-index", "OVI", true, false),
            Spec::new("create-output-variant-md5", "OVM", true, false),
            Spec::new("sites-only-vcf-output", "", true, false),
        ]);
        crate::queryname_sam::run_cli_with_level(
            args,
            &sam_specs(false, &specs),
            crate::gkl_bgzf::Level::Launcher,
            |args| {
                let mode = args.get("emit-ref-confidence").unwrap_or("NONE");
                if !matches!(mode, "NONE" | "BP_RESOLUTION" | "GVCF") {
                    return Err(Failure(1,format!("Argument emit-ref-confidence has a bad value: {mode}. '{mode}' is not a valid value for ReferenceConfidenceMode. Allowed values are Possible values: {{NONE, BP_RESOLUTION, GVCF}} ")));
                }
                let mut bands = Vec::new();
                for raw in args.values("gvcf-gq-bands") {
                    use rupicard_jdk::java::lang::{integer::parseInt, j_str::JStr};
                    bands.push(parseInt(&JStr::from(raw.as_str())).map_err(|_|Failure(1,format!("Argument gvcf-gq-bands has a bad value: {raw}. Failure constructing 'Integer' from the string '{raw}'.")))?);
                }
                if mode == "GVCF" && bands.is_empty() {
                    bands.extend((1..=60).chain([70, 80, 90, 99]));
                }
                let fmArgs = FlowFeatureMapperArgumentCollection::parse(args)?;
                let fbargs = FlowBasedArgumentCollection::parse(args)?;
                traverse_sam(
                    args,
                    &["WellformedReadFilter"],
                    |header| {
                        Self::onTraversalStart(
                            args,
                            header,
                            fmArgs,
                            fbargs,
                            (mode == "GVCF").then_some(bands),
                        )
                    },
                    Self::apply,
                    Self::closeTool,
                )
            },
        )
    }
    fn onTraversalStart(
        args: &ParsedArguments<'_>,
        header: &SAMFileHeader,
        mut fmArgs: FlowFeatureMapperArgumentCollection,
        fbargs: FlowBasedArgumentCollection,
        bands: Option<Vec<i32>>,
    ) -> HtsResult<Self> {
        if header.getSortOrder() != SortOrder::coordinate {
            return Err(exception(
                "java.lang.IllegalArgumentException",
                "input file must be coordinated sorted",
            ));
        }
        let dictionary = header.getSequenceDictionary();
        let mut writer = VariantWalkerBase::createVCFWriterWithDictionary(
            args,
            &mut Some(dictionary.clone()),
            args.get("output").unwrap(),
        )?;
        // Construct the wrapper after opening output. Invalid GQ partitions
        // therefore leave an empty output with no finalized index.
        let gvcf = bands
            .as_deref()
            .map(GVCFBlockCombiner::parsePartitions)
            .transpose()
            .map_err(|e| {
                Failure(
                    1,
                    format!("Argument GQBands has a bad value: are malformed: {e}"),
                )
            })?;
        let result = Self::makeVCFHeader(args, dictionary, &mut fmArgs).and_then(|mut header| {
            if let Some(combiner) = &gvcf {
                combiner.addRangesToHeader(&mut header)?
            }
            writer.writeHeader(&header).map_err(writerError)
        });
        if let Err(e) = result {
            writer.close().map_err(internal)?;
            return Err(e);
        }
        Ok(Self {
            gvcf,
            mapper: SNVMapper::new(&fmArgs),
            fmArgs,
            fbargs,
            vcfWriter: writer,
            includeQcFailedReads: enabled(args, "include-qc-failed-reads", false),
            groups: HashMap::new(),
            reference: args
                .get("reference")
                .map(ReferenceContext::new)
                .transpose()?,
            flow: FlowBasedRead::default(),
            readQueue: Vec::new(),
            featureQueue: FeatureQueue::default(),
        })
    }
    fn makeVCFHeader(
        args: &ParsedArguments<'_>,
        dictionary: &SAMSequenceDictionary,
        fmArgs: &mut FlowFeatureMapperArgumentCollection,
    ) -> HtsResult<VCFHeader> {
        let mut lines: Vec<VCFMetadataLine> = Vec::new();
        if enabled(args, "add-output-vcf-command-line", true) {
            let tool = "FlowFeatureMapper";
            let command = getCommandLine(tool, args);
            let mut fields = VCFHeaderFields::new();
            fields.insert("ID", tool);
            fields.insert("CommandLine", command.as_str());
            fields.insert("Version", "4.7.0.0");
            fields.insert("Date", getDateTimeForDisplay()?);
            lines.push(VCFHeaderLine::new("source", tool).map_err(internal)?.into());
            lines.push(
                VCFSimpleHeaderLine::fromFields("GATKCommandLine", fields)
                    .map_err(internal)?
                    .into(),
            );
        }
        lines.push(VCFInfoHeaderLine::new("MLEAC",VCFHeaderLineCount::A,Ty::Integer,"Maximum likelihood expectation (MLE) for the allele counts (not necessarily the same as the AC), for each ALT allele, in the same order as listed").map_err(internal)?.into());
        lines.push(VCFInfoHeaderLine::new("MLEAF",VCFHeaderLineCount::A,Ty::Float,"Maximum likelihood expectation (MLE) for the allele frequency (not necessarily the same as the AF), for each ALT allele, in the same order as listed").map_err(internal)?.into());
        for id in ["GT", "GQ", "DP", "PL"] {
            lines.push(
                VCFStandardHeaderLines::getFormatLine(id)
                    .map_err(internal)?
                    .clone()
                    .into(),
            );
        }
        for (id, ty, description) in [
            ("X_RN", Ty::String, "Read name"),
            ("X_SCORE", Ty::Float, "Mapping score"),
            ("X_FLAGS", Ty::Integer, "Read flags"),
            ("X_MAPQ", Ty::Integer, "Read mapqe"),
            ("X_CIGAR", Ty::String, "Read CIGAR"),
            (
                "X_READ_COUNT",
                Ty::Integer,
                "Number of reads containing this location",
            ),
            (
                "X_FILTERED_COUNT",
                Ty::Integer,
                "Number of reads containing this location that pass the adjacent base filter",
            ),
            (
                "X_FC1",
                Ty::Integer,
                "Number of M bases different on read from references",
            ),
            (
                "X_FC2",
                Ty::Integer,
                "Number of features before score threshold filter",
            ),
            ("X_LENGTH", Ty::Integer, "Read length"),
            (
                "X_EDIST",
                Ty::Integer,
                "Read Levenshtein edit distance from reference",
            ),
            (
                "X_INDEX",
                Ty::Integer,
                "Ordinal index, from start of the read, where the feature was found",
            ),
            (
                "X_SMQ_LEFT",
                Ty::Integer,
                "Ordinal Median quality of N bases to the left of the feature",
            ),
            (
                "X_SMQ_RIGHT",
                Ty::Integer,
                "Ordinal Median quality of N bases to the right of the feature",
            ),
            (
                "X_SMQ_LEFT_MEAN",
                Ty::Integer,
                "Ordinal Mean quality of N bases to the left of the feature",
            ),
            (
                "X_SMQ_RIGHT_MEAN",
                Ty::Integer,
                "Ordinal Mean quality of N bases to the right of the feature",
            ),
        ] {
            lines.push(
                VCFInfoHeaderLine::new(id, 1, ty, description)
                    .map_err(internal)?
                    .into(),
            );
        }
        let prefix = args.get("copy-attr-prefix").unwrap_or_default();
        for raw in args.values("copy-attr") {
            let info = CopyAttrInfo::new(raw, prefix)?;
            lines.push(
                VCFInfoHeaderLine::new(&info.id, 1, info.ty, &info.desc)
                    .map_err(internal)?
                    .into(),
            );
            fmArgs.copyAttr.push(info);
        }
        if fmArgs.reportAllAlts {
            for base in SequenceUtil::VALID_BASES_UPPER {
                lines.push(
                    VCFInfoHeaderLine::new(
                        &format!("X_SCORE_{}", base as char),
                        1,
                        Ty::Float,
                        "Base specific mapping score",
                    )
                    .map_err(internal)?
                    .into(),
                );
            }
        }
        if fmArgs.reportAllAlts || fmArgs.tagBasesWithAdjacentRefDiff {
            lines.push(VCFInfoHeaderLine::new("X_ADJACENT_REF_DIFF",1,Ty::Flag,"Adjacent base filter indication: indel in the adjacent 5 bases to the considered base on the read").map_err(internal)?.into());
        }
        let mut header = VCFHeader::fromMetaData(lines);
        header.setSequenceDictionary(dictionary).map_err(internal)?;
        Ok(header)
    }
    fn apply(&mut self, read: SAMRecord) -> HtsResult<()> {
        let flags = read.getFlags();
        if flags & 0x400 != 0 && !self.fmArgs.includeDupReads
            || flags & 0x800 != 0 && !self.fmArgs.keepSupplementaryAlignments
            || flags & 0x200 != 0 && !self.includeQcFailedReads
        {
            return Ok(());
        }
        let start = read.getAlignmentStart();
        let end = read
            .getAlignmentEnd()
            .map_err(crate::queryname_sam::sam_error)?;
        let reference = if let Some(ref mut source) = self.reference {
            source
                .getBases(read.getReferenceName(), start, end)?
                .into_owned()
        } else {
            Vec::new()
        };
        let ctx = Rc::new(ReadContext {
            read,
            start,
            end,
            reference,
        });
        self.readQueue.push(Rc::clone(&ctx));
        self.flushQueue(Some(&ctx))?;
        let features = self.mapper.forEachOnRead(&ctx)?;
        if !features.is_empty() {
            let info = getReadGroupInfo(
                &mut self.groups,
                &ctx.read,
                self.fbargs.flowMatrixMods.as_deref(),
            )?;
            self.flow
                .readFullFlowMatrix(&ctx.read, info, &self.fbargs)?;
            for mut f in features {
                let score = |fr: &MappedFeature, base| {
                    Self::scoreFeature(
                        fr,
                        base,
                        &info.flowOrder,
                        &self.flow,
                        &self.fmArgs,
                        self.mapper.spanAfter + 2,
                    )
                };
                f.score = score(&f, f.refBase)?;
                if self.fmArgs.reportAllAlts {
                    let mut scores = [f64::NAN; 4];
                    for (i, base) in SequenceUtil::VALID_BASES_UPPER.into_iter().enumerate() {
                        if base != ctx.read.getReadBases().unwrap_or_default()[f.readBasesOffset] {
                            scores[i] = if base == f.refBase {
                                f.score
                            } else {
                                score(&f, base)?
                            };
                        }
                    }
                    f.scoreForBase = Some(scores);
                }
                if Self::filterFeature(&self.fmArgs, &f) {
                    self.featureQueue.add(f)
                }
            }
        }
        Ok(())
    }
    fn flushQueue(&mut self, current: Option<&ReadContext>) -> HtsResult<()> {
        while let Some(f) = self.featureQueue.0.first() {
            if current.is_some_and(|r| {
                f.rc.read.getReferenceName() == r.read.getReferenceName() && f.start >= r.start
            }) {
                break;
            }
            let f = self.featureQueue.poll();
            let (readCount, filteredCount) = self.enrichFeature(&f)?;
            self.emitFeature(&f, readCount, filteredCount)?;
        }
        if let Some(r) = current {
            self.readQueue.retain(|c| {
                c.end >= r.start && c.read.getReferenceName() == r.read.getReferenceName()
            });
        }
        Ok(())
    }
    fn enrichFeature(&self, f: &MappedFeature) -> HtsResult<(i32, i32)> {
        let mut counts = (0, 0);
        for c in &self.readQueue {
            if (c.start..=c.end).contains(&f.start)
                && c.read.getReferenceName() == f.rc.read.getReferenceName()
            {
                counts.0 += 1;
                if self.mapper.noFeatureButFilterAt(c, f.start)? != FilterStatus::None {
                    counts.1 += 1
                }
            }
        }
        Ok(counts)
    }
    fn buildHaplotypes(
        fr: &MappedFeature,
        order: &str,
        base: u8,
    ) -> HtsResult<(usize, Vec<i32>, Vec<i32>)> {
        let bases = fr.rc.read.getReadBases().unwrap_or_default();
        let mut offset = fr.readBasesOffset.saturating_sub(1);
        while offset > 0 && bases[offset - 1] == bases[offset] {
            offset -= 1
        }
        let alt = baseArrayToKey(&bases[offset..], order)?;
        let mut reference = bases[offset..].to_vec();
        reference[fr.readBasesOffset - offset] = base;
        Ok((offset, alt, baseArrayToKey(&reference, order)?))
    }
    fn scoreFeature(
        fr: &MappedFeature,
        base: u8,
        order: &str,
        flow: &FlowBasedRead,
        args: &FlowFeatureMapperArgumentCollection,
        minimal: usize,
    ) -> HtsResult<f64> {
        let (left, alt, reference) = Self::buildHaplotypes(fr, order, base)?;
        let len = fr.rc.read.getReadLength() as usize;
        let hapStart = fr.start as i64 - (fr.readBasesOffset - left) as i64;
        let right = (fr.rc.end as i64 - (hapStart + (len - left) as i64 - 1)).max(0) as usize;
        // hapStart - readStart + offsetDelta reduces to the suffix offset.
        let Some(clipped) = flow.applyBaseClipping(len, left, right, minimal)? else {
            return Ok(-1.0);
        };
        let n = alt.len().min(reference.len());
        let likelihood =
            |key: &[i32]| Self::computeLikelihoodLocal(&clipped, key, n, order.as_bytes());
        let mut score = likelihood(&alt) - likelihood(&reference);
        if !args.limitScore.is_nan() && !score.is_nan() {
            score = score.min(args.limitScore)
        }
        if score < 0.0 && !args.keepNegatives && score != -1.0 {
            score = 0.0
        }
        Ok(score)
    }
    pub(crate) fn computeLikelihoodLocal(
        read: &ClippedRead<'_>,
        key: &[i32],
        length: usize,
        order: &[u8],
    ) -> f64 {
        let first = order[read.start % order.len()];
        Self::computeLikelihoodLocalFlows(read, key, length, order, first, read.start..read.end)
    }

    /// A reversed synthesis read visits its matrix columns in reverse.
    /// Preserve the order of additions without transposing the matrix.
    pub(crate) fn computeLikelihoodLocalFlows(
        read: &ClippedRead<'_>,
        key: &[i32],
        length: usize,
        order: &[u8],
        first: u8,
        flows: impl Iterator<Item = usize>,
    ) -> f64 {
        let start = order
            .iter()
            .take(key.len())
            .position(|&base| base == first)
            .unwrap_or(0);
        let mut result = 0.;
        for (flow, &n) in flows.zip(key.iter().take(length).skip(start)) {
            let prob = read.getProb(flow, (n & 255) as usize);
            result += log10(if prob.abs() <= f64::from_bits(1) {
                0.0001
            } else {
                prob
            });
        }
        result
    }
    fn filterFeature(args: &FlowFeatureMapperArgumentCollection, f: &MappedFeature) -> bool {
        !(args.excludeNaNScores && f.score.is_nan()
            || f.score > args.maxScore
            || f.score < args.minScore)
    }
    fn emitFeature(
        &mut self,
        f: &MappedFeature,
        readCount: i32,
        filteredCount: i32,
    ) -> HtsResult<()> {
        let read = &f.rc.read;
        let mut alt = read.getReadBases().unwrap_or_default()[f.readBasesOffset];
        if self.fmArgs.reportAllAlts && alt == f.refBase {
            alt = b'*'
        }
        let alleles = vec![
            Allele::createByte(alt, false).map_err(internal)?,
            Allele::createByte(f.refBase, true).map_err(internal)?,
        ];
        let mut vcb = VariantContextBuilder::withLocation(
            "fm",
            read.getReferenceName(),
            i64::from(f.start),
            i64::from(f.start),
            alleles,
        );
        vcb.attribute("X_RN", read.getReadName().unwrap_or("*"))
            .attribute("X_SCORE", fixedDigits(f.score, 5))
            .attribute("X_FLAGS", read.getFlags())
            .attribute("X_MAPQ", read.getMappingQuality())
            .attribute("X_CIGAR", read.getCigarString().unwrap_or("*"))
            .attribute("X_READ_COUNT", readCount)
            .attribute("X_FILTERED_COUNT", filteredCount)
            .attribute("X_FC1", f.nonIdentMBasesOnRead)
            .attribute("X_FC2", f.featuresOnRead)
            .attribute("X_LENGTH", read.getReadLength())
            .attribute("X_EDIST", f.refEditDistance)
            .attribute("X_INDEX", f.index);
        if let Some([left, right]) = f.median {
            vcb.attribute("X_SMQ_LEFT", left)
                .attribute("X_SMQ_RIGHT", right);
        }
        if let Some([left, right]) = f.mean {
            vcb.attribute("X_SMQ_LEFT_MEAN", left)
                .attribute("X_SMQ_RIGHT_MEAN", right);
        }
        for tag in &self.fmArgs.copyAttr {
            tag.addTo(&mut vcb, read)?
        }
        if let Some(scores) = f.scoreForBase {
            for (base, score) in SequenceUtil::VALID_BASES_UPPER.into_iter().zip(scores) {
                if !score.is_nan() {
                    vcb.attribute(format!("X_SCORE_{}", base as char), fixedDigits(score, 5));
                }
            }
        }
        if f.adjacentRefDiff {
            vcb.attribute("X_ADJACENT_REF_DIFF", true);
        }
        let variant = vcb.makeOwned().map_err(internal)?;
        // FlowFeatureMapper emits sites without genotypes. As in GATK, the
        // first actual variant, not construction or an empty traversal,
        // triggers the single-genotype requirement.
        if let Some(combiner) = &self.gvcf {
            combiner.validateForSubmission(&variant)?
        }
        self.vcfWriter.add(variant).map_err(writerError)
    }
    fn closeTool(&mut self) -> HtsResult<()> {
        self.flushQueue(None)?;
        self.vcfWriter.close().map_err(internal)?;
        if let Some(reference) = self.reference.take() {
            reference.close()?
        }
        Ok(())
    }
}
