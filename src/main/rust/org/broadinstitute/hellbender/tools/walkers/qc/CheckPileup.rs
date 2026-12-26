//! CheckPileup.java for local, indexed samtools pileup inputs.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    locus_walker_context::LocusWalkerContext,
    locus_walker_contexts::LocusWalker,
    pileup_codec::native::SAMPileupCodec,
    read_pileup_native::{fixOverlaps, getPileupString},
    sam_pileup_feature::SAMPileupFeature,
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::{
    samtools::util::Locatable,
    tribble::{AbstractFeatureReader, FeatureCodec, FeatureReader},
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use std::{
    collections::VecDeque,
    ffi::OsStr,
    fs::File,
    io::{self, BufWriter, Write},
    process::ExitCode,
};

struct CheckPileup {
    mpileup: Box<dyn FeatureReader<Record = SAMPileupFeature, Header = ()>>,
    missingIndex: Option<String>,
    ignoreOverlaps: bool,
    continueAfterAnError: bool,
    out: BufWriter<Box<dyn Write>>,
    toStdout: bool,
    nLoci: i64,
    nBases: i64,
    contig: String,
    end: i32,
    window: VecDeque<SAMPileupFeature>,
    bases: Vec<u8>,
    quals: Vec<u8>,
}

fn failure(e: io::Error) -> Failure {
    Failure(3, e.to_string())
}

impl CheckPileup {
    fn getTruePileup(&mut self, contig: &str, pos: i32) -> HtsResult<()> {
        if let Some(raw) = &self.missingIndex {
            return Err(user(format!("Input {raw} must support random access to enable queries by interval. If it's a file, please index it using the bundled tool IndexFeatureFile")));
        }
        if self.contig != contig || pos > self.end {
            self.contig.clear();
            self.contig.push_str(contig);
            self.end = pos.saturating_add(1000);
            self.window.clear();
            let mut records = self.mpileup.query(contig, pos, self.end).map_err(user)?;
            for record in records.by_ref() {
                self.window.push_back(record.map_err(user)?);
            }
            records.close();
        }
        while self.window.front().is_some_and(|record| record.getStart() < pos) {
            self.window.pop_front();
        }
        Ok(())
    }

    fn pileupDiff(&self, truth: &SAMPileupFeature) -> Option<String> {
        if self.bases.len() != truth.size() {
            return Some(format!("Sizes not equal: {} vs. {}", self.bases.len(), truth.size()));
        }
        // getTruePileup admits only the exact requested point.
        if !self.bases.iter().copied().zip(truth.getBases()).all(|(a,b)| a.eq_ignore_ascii_case(&b)) {
            return Some(format!("Bases not equal: {} vs. {}",
                String::from_utf8_lossy(&self.bases), truth.getBasesString()));
        }
        if !self.quals.iter().copied().eq(truth.getBaseQuals()) {
            let observed = String::from_utf8_lossy(&self.quals);
            let expected = truth.getBaseQuals().collect::<Vec<_>>();
            let expected = String::from_utf8_lossy(&expected);
            if observed != expected {
                return Some(format!("Quals not equal: {observed} vs. {expected}"));
            }
        }
        None
    }
}

impl LocusWalker for CheckPileup {
    const REQUIRES_REFERENCE: bool = true;
    const REQUIRES_OUTPUT: bool = false;
    const ARGUMENTS: &'static [Spec<'static>] = &[
        Spec::new("pileup", "", false, false).taggable().required(),
        Spec::new("ignore-overlaps", "", true, false),
        Spec::new("continue-after-error", "", true, false),
    ];

    fn getDefaultReadFilters() -> &'static [&'static str] {
        &[
            "WellformedReadFilter",
            "MappedReadFilter",
            "NotDuplicateReadFilter",
            "PassesVendorQualityCheckReadFilter",
            "NotSecondaryAlignmentReadFilter",
        ]
    }

    fn needsReadNames(args: &ParsedArguments) -> bool {
        args.get("ignore-overlaps") != Some("true")
    }

    fn needsMateInformation(args: &ParsedArguments) -> bool {
        Self::needsReadNames(args)
    }

    fn onTraversalStart(
        args: &ParsedArguments,
        _header: &ruhtsjdk::htsjdk::samtools::SAMFileHeader,
        _dictionary: &ruhtsjdk::htsjdk::samtools::SAMSequenceDictionary,
    ) -> HtsResult<Self> {
        let pileup = args.get("pileup").ok_or("Missing pileup")?;
        use ruhtsjdk::htsjdk::io::{HtsPath, IOPath};
        let spec = HtsPath::new(pileup).map_err(user)?;
        let path = spec.toPath().map_err(user)?;
        if !path.exists() {
            return Err(user(format!("Couldn't read file {}. Error was: It doesn't exist.", spec.getURI())));
        }
        if !SAMPileupCodec.canDecode(pileup) {
            let name = path.to_string_lossy().to_ascii_lowercase();
            if name.ends_with(".vcf") || name.ends_with(".vcf.gz") || name.ends_with(".bcf") {
                return Err(user(format!(
                    "File {} is of the wrong type. It should contain Features of type SAMPileupFeature, but instead contains Features of type(s): [VariantContext]",
                    spec.getURI()
                )));
            }
            return Err(user(format!("Cannot determine the codec for {pileup}")));
        }
        let mut mpileup = AbstractFeatureReader::getFeatureReaderWithRequirement(
            pileup, SAMPileupCodec, false,
        ).map_err(user)?;
        let missingIndex = (!mpileup.isQueryable().map_err(user)?).then(|| pileup.to_owned());
        if missingIndex.is_some() && ruhtsjdk::htsjdk::samtools::util::IOUtil::hasBlockCompressedExtension(pileup) {
            return Err(user(format!("An index is required but was not found for file {pileup}. Support for unindexed block-compressed files has been temporarily disabled. Try running IndexFeatureFile on the input.")));
        }
        let output = args.get("output");
        let out: Box<dyn Write> = if let Some(name) = output {
            Box::new(File::create(name).map_err(|e| {
                let path = std::path::absolute(name).unwrap_or_else(|_| name.into());
                let message = e.to_string();
                let reason = message.split(" (os error ").next().unwrap_or(&message);
                user(format!("Couldn't write file {} because {name} ({reason})", path.display()))
            })?)
        } else {
            Box::new(io::stdout())
        };
        Ok(Self {
            mpileup, missingIndex, out: BufWriter::new(out), toStdout: output.is_none(),
            ignoreOverlaps: !Self::needsReadNames(args),
            continueAfterAnError: args.get("continue-after-error") == Some("true"),
            nLoci: 0, nBases: 0, contig: String::new(), end: 0, window: VecDeque::new(),
            bases: Vec::new(), quals: Vec::new(),
        })
    }

    fn apply(&mut self, context: LocusWalkerContext) -> HtsResult<()> {
        let rows = context.getAlignmentContext();
        let contig = context.contig;
        let pos = context.start;
        self.getTruePileup(contig, pos)?;
        self.bases.clear();
        self.bases.extend(rows.iter().map(|p| p.base));
        self.quals.clear();
        self.quals.extend(rows.iter().map(|p| p.quality));
        if !self.ignoreOverlaps {
            fixOverlaps(rows, &mut self.quals)?;
        }
        let reference = context.getReferenceContext().ok_or("Missing reference")?;
        let show = || getPileupString(contig, pos, reference, &self.bases, &self.quals);
        if let Some(truth) = self.window.front().filter(|f| f.getStart() == pos) {
            if let Some(diff) = self.pileupDiff(truth) {
                writeln!(self.out, "{} vs. {}", show(), truth.getPileupString().map_err(failure)?)
                    .map_err(failure)?;
                if !self.continueAfterAnError {
                    return Err(user(format!(
                        "Bad input: The input pileup doesn't match the GATK's internal pileup: {diff}"
                    )));
                }
            }
        } else {
            writeln!(self.out, "No truth pileup data available at {}", show()).map_err(failure)?;
            if !self.continueAfterAnError {
                return Err(user(format!(
                    "Bad input: No pileup data available at {contig}:{pos}-{pos} given GATK's output of {} -- this walker requires samtools mpileup data over all bases",
                    String::from_utf8_lossy(&self.bases)
                )));
            }
        }
        self.nLoci += 1;
        self.nBases += rows.len() as i64;
        Ok(())
    }

    fn onTraversalSuccess(&mut self) -> HtsResult<()> {
        // Java closes System.out when -O is absent, before Main prints the return value.
        if !self.toStdout {
            println!("Tool returned:\nValidated {} sites covered by {} bases\n",
                self.nLoci, self.nBases);
        }
        Ok(())
    }

    fn closeTool(mut self) -> HtsResult<()> {
        self.out.flush().map_err(failure)?;
        self.mpileup.close().map_err(failure)
    }
}

pub fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    CheckPileup::run_os(args)
}
