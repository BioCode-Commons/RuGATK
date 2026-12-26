//! SiteDepthtoBAF.java. The SNP stream advances exactly once per locus,
//! even when all the depths at that locus are below the requested threshold.
#![allow(non_snake_case)]
use crate::{
    abstract_evidence_sort_merger::{AbstractEvidenceSortMerger, Sink},
    baf_evidence::BafEvidence,
    collect_sv_evidence::BAFSiteIterator,
    command_line_program_native::checkedTempPath,
    copy_number_argument_validation_utils::integer,
    failure::{Failure,HtsResult},
    feature_output_codec_finder, feature_walker,
    gkl_bgzf::{with_compression, Level},
    math_utils::RunningAverage,
    multi_feature_walker::MultiFeatureWalker,
    queryname_sam::exception,
    required_interval_argument_collection::checkIndex,
    site_depth::SiteDepth,
    variant_walker::native::{report,user},
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    variant::{variantcontext::VariantContext,vcf::{VCFFileReader,VCFReader}},
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec,CommandLineArgumentParser,ParsedArguments,
};
use rupicard_jdk::java::lang::{double, j_str::JStr};
use std::{ffi::OsStr,process::ExitCode};

const FIELDS: &[Spec<'static>] = &[
    Spec::new("site-depth","F",false,true).required().taggable(),
    Spec::new("baf-sites-vcf","",false,false).required(),
    Spec::new("sample-names","",false,true),
    Spec::new("baf-evidence-output","O",false,false).required(),
    Spec::new("max-std","",false,false),
    Spec::new("min-total-depth","",false,false),
    Spec::new("min-het-probability","",false,false),
    Spec::new("compression-level","",false,false),
    Spec::new("input","I",false,true).taggable(),
    Spec::new("read-index","",false,true),
    Spec::new("read-validation-stringency","VS",false,false),
    Spec::new("use-jdk-deflater","jdk-deflater",true,false),
    Spec::new("use-jdk-inflater","jdk-inflater",true,false),
];

struct SiteDepthtoBAF<'a> {
    maxStdDev: f64,
    minTotalDepth: i32,
    minHetProbability: f64,
    bafSitesIterator: BAFSiteIterator<'a>,
    writer: Sink<BafEvidence>,
    sameLocusBuffer: Vec<SiteDepth>,
    beList: Vec<BafEvidence>,
    values: Vec<f64>,
}

impl SiteDepthtoBAF<'_> {
    fn calcBAF(&self, sd:&SiteDepth, refIndex:usize, altIndex:usize) -> HtsResult<Option<f64>> {
        let totalDepth = sd.depths.iter().copied().fold(0i32,i32::wrapping_add);
        if totalDepth < self.minTotalDepth { return Ok(None); }
        let expectRefAlt=f64::from(totalDepth)/2.;
        let altDepth=f64::from(sd.depths[altIndex]);
        let refDiff=f64::from(sd.depths[refIndex])-expectRefAlt;
        let altDiff=altDepth-expectRefAlt;
        let chiSq=(refDiff*refDiff+altDiff*altDiff)/expectRefAlt;
        let fitProb=1. - commons_math::special::chi_square_one_cdf_35(chiSq)
            .map_err(|e| exception("org.apache.commons.math3.exception.ConvergenceException",e))?;
        if fitProb < self.minHetProbability {
            Ok(None)
        } else {
            Ok(Some(altDepth / f64::from(totalDepth)))
        }
    }

    fn sameLocus(&self, contig:&str, pos:i32) -> bool {
        self.sameLocusBuffer.first().is_none_or(|sd| sd.position == pos && sd.contig == contig)
    }

    fn nextSite(&mut self) -> HtsResult<VariantContext> {
        self.bafSitesIterator.advance()?.ok_or_else(|| user("baf sites vcf exhausted before site depth data"))
    }

    fn processBuffer(&mut self) -> HtsResult<()> {
        let vc=self.nextSite()?;
        if !self.sameLocus(vc.getContig(),vc.getStart()) {
            let loc=&self.sameLocusBuffer[0];
            return Err(user(format!(
                "expecting locus {}:{}, but found locus {}:{} in baf sites vcf",
                loc.contig,loc.position,vc.getContig(),vc.getStart(),
            )));
        }
        let baseIndex=|idx:usize,which:&str| -> HtsResult<usize> {
            match vc.getAlleles()[idx].getBases().first().map(u8::to_ascii_uppercase) {
                Some(b'A') => Ok(0), Some(b'C') => Ok(1),
                Some(b'G') => Ok(2), Some(b'T') => Ok(3),
                _ => Err(user(format!("{which} call is not [ACGT] in vcf at {}:{}",vc.getContig(),vc.getStart()))),
            }
        };
        let refIndex=baseIndex(0,"ref")?;
        let altIndex=baseIndex(1,"alt")?;
        self.beList.clear();
        for sd in &self.sameLocusBuffer {
            if let Some(value)=self.calcBAF(sd,refIndex,altIndex)? {
                self.beList.push(BafEvidence {
                    sample:sd.sample.clone(),contig:sd.contig.clone(),position:sd.position,value,
                });
            }
        }
        self.sameLocusBuffer.clear();
        let nBafs = self.beList.len();
        if nBafs<=1 {
            if let Some(baf)=self.beList.first_mut() {
                baf.value=0.5;
                self.writer.write(baf)?;
            }
            return Ok(());
        }
        let mut ra=RunningAverage::default();
        for baf in &self.beList { ra.add(baf.value); }
        if ra.stddev() <= self.maxStdDev {
            self.values.clear();
            self.values.extend(self.beList.iter().map(|baf|baf.value));
            self.values.sort_unstable_by(f64::total_cmp);
            let midIdx=nBafs/2;
            let median=if nBafs % 2 != 0 {
                self.values[midIdx]
            } else {
                (self.values[midIdx]+self.values[midIdx-1])/2.
            };
            let adj=0.5-median;
            for baf in &mut self.beList {
                baf.value+=adj;
                self.writer.write(baf)?;
            }
        }
        Ok(())
    }

    fn apply(&mut self, sd:SiteDepth) -> HtsResult<()> {
        if !self.sameLocus(&sd.contig,sd.position) { self.processBuffer()?; }
        self.sameLocusBuffer.push(sd);
        Ok(())
    }

    fn onTraversalSuccess(mut self) -> HtsResult<()> {
        if !self.sameLocusBuffer.is_empty() { self.processBuffer()?; }
        self.writer.close()
    }
}

fn floating(args:&ParsedArguments<'_>, name:&str, default:f64) -> HtsResult<f64> {
    let Some(s)=args.get(name) else { return Ok(default); };
    double::parseDouble(&JStr::from(s)).map_err(|_|Failure(1,format!(
        "Argument {name} has a bad value: {s}. Failure constructing 'Double' from the string '{s}'."
    )))
}

fn onTraversalStart(args:&ParsedArguments<'_>, level:i32) -> HtsResult<()> {
    let maxStdDev=floating(args,"max-std",0.2)?;
    let minTotalDepth=integer(args,"min-total-depth",10)?;
    let minHetProbability=floating(args,"min-het-probability",0.5)?;
    let inputs=args.values("site-depth");
    for input in inputs {
        let codec=feature_output_codec_finder::find(input)?;
        if codec.getFeatureType()!="SiteDepth" {
            let file=HtsPath::new(input).map_err(user)?;
            return Err(user(format!("File {} is of the wrong type. It should contain Features of type SiteDepth, but instead contains Features of type(s): [{}]",file.getURIString(),codec.getFeatureType())));
        }
    }
    let mut walker=MultiFeatureWalker::<SiteDepth>::setDictionaryAndSamples(args,inputs)?;
    let snp=args.get("baf-sites-vcf").expect("required baf-sites-vcf");
    let input=HtsPath::new(snp).map_err(user)?;
    let path=input.toPath().map_err(user)?;
    if !path.try_exists().map_err(user)? {
        return Err(user(format!("Couldn't read file {}. Error was: It doesn't exist.",input.getURIString())));
    }
    let mut source=VCFFileReader::withRequirement(path,false).map_err(user)?;
    checkIndex(snp,None,source.isQueryable().map_err(user)?)?;
    let other=source.getFileHeader().getSequenceDictionary().map_err(user)?
        .ok_or_else(|| exception("java.lang.NullPointerException","Missing sequence dictionary"))?;
    walker.dictionary.assertSameDictionary(&other).map_err(|e|exception("java.lang.AssertionError",e))?;
    let raw=args.get("baf-evidence-output").expect("required baf-evidence-output");
    let codec=feature_output_codec_finder::find(raw)?;
    if codec.getFeatureType()!="BafEvidence" {
        return Err(user(format!(
            "We're intending to write BafEvidence, but the feature type associated with the output file expects features of type {}",
            codec.getFeatureType(),
        )));
    }
    let output=HtsPath::new(raw).map_err(user)?;
    let writer=AbstractEvidenceSortMerger::<BafEvidence>::makeSink(
        output.toPath().map_err(user)?,codec.bci,walker.dictionary.clone(),
        args.values("sample-names").to_vec(),level,args.get("use-jdk-deflater")==Some("true"),
    )?;
    let mut tool=SiteDepthtoBAF {
        maxStdDev,minTotalDepth,minHetProbability,writer,
        bafSitesIterator:BAFSiteIterator::new(source.iterator().map_err(user)?),
        sameLocusBuffer:Vec::new(), beList:Vec::new(), values:Vec::new(),
    };
    walker.traverse(|sd,_| tool.apply(sd))?;
    tool.onTraversalSuccess()?;
    source.close().map_err(user)
}

fn instanceMain(args:&[impl AsRef<OsStr>]) -> HtsResult<()> {
    let raw=args.iter().map(|s| s.as_ref().to_str().map(str::to_owned)
        .ok_or("Invalid UTF-8 argument")).collect::<Result<Vec<_>,_>>()?;
    let mut specs=FIELDS.to_vec();
    specs.extend_from_slice(feature_walker::OPTIONS);
    let parsed=CommandLineArgumentParser::new(&specs).parseArguments(&raw)
        .map_err(|e|Failure(1,e.message))?;
    let level=integer(&parsed,"compression-level",4)?;
    if !(0..=9).contains(&level) {
        return Err(Failure(1,format!(
            "Argument compression-level has a bad value: {level}. allowed range [0, 9]."
        )));
    }
    if checkedTempPath(parsed.get("tmp-dir"))?.is_some_and(|dir|!dir.is_dir()) {
        return Err(exception("org.broadinstitute.hellbender.exceptions.GATKException",
            "Unable to automatically instantiate codec org.broadinstitute.hellbender.utils.codecs.AnnotatedIntervalCodec"));
    }
    with_compression(Level::Writer,parsed.get("use-jdk-deflater")==Some("true"),||onTraversalStart(&parsed,level))
}

pub fn run_os(args:&[impl AsRef<OsStr>]) -> ExitCode {
    let mut assertion = false;
    let status = report(crate::collect_sv_evidence::interceptAssertion(instanceMain(args), &mut assertion));
    if assertion { ExitCode::FAILURE } else { status }
}
