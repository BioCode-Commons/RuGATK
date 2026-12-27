//! FastaAlternateReferenceMaker.java, indexed variant and mask inputs.
#![allow(non_snake_case)]

use crate::{
    base_utils::basesToIUPAC,
    failure::{Failure, HtsResult},
    fasta_reference_maker::jvm_free::FastaReferenceMaker,
    gatk_tool_native::sequences,
    interval_argument_collection_native::IntervalArgumentCollection,
    reference_walker_native::{traverse, ReferenceWalker},
    sequence_dictionary_utils::validateDictionaries,
    variant_walker::native::{report, user},
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::SAMSequenceDictionary,
    variant::{
        variantcontext::{Allele, Genotype, VariantContext},
        vcf::{VCFFileReader, VCFReader},
    },
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, CommandLineArgumentParser,
};
use std::{ffi::OsStr, process::ExitCode};

struct FeatureInput<'a> {
    path: &'a str,
    reader: Option<VCFFileReader>,
}

impl<'a> FeatureInput<'a> {
    fn new(path: &'a str) -> Self {
        Self { path, reader: None }
    }

    fn open(&mut self, reference: &SAMSequenceDictionary) -> HtsResult<()> {
        let spec = HtsPath::new(self.path).map_err(user)?;
        let file = spec.toPath().map_err(user)?;
        if !file.exists() {
            return Err(user(format!(
                "Couldn't read file {}. Error was: It doesn't exist.",
                spec.getURIString()
            )));
        }
        let reader = VCFFileReader::withRequirement(file, false).map_err(user)?;
        self.reader = Some(reader);
        if let Some(dict) = self.header()?.getSequenceDictionary().map_err(user)? {
            validateDictionaries(
                "reference",
                &sequences(reference)?,
                "features",
                &sequences(&dict)?,
                false,
            )?;
        }
        Ok(())
    }

    fn header(&self) -> HtsResult<&ruhtsjdk::htsjdk::variant::vcf::VCFHeader> {
        Ok(self
            .reader
            .as_ref()
            .ok_or_else(|| user("Feature file is not open"))?
            .getHeader())
    }

    fn query(
        &mut self,
        contig: &str,
        start: i32,
        end: i32,
        mut visit: impl FnMut(VariantContext),
    ) -> HtsResult<()> {
        let reader = self
            .reader
            .as_mut()
            .ok_or_else(|| user("Feature file is not open"))?;
        if !reader.isQueryable().map_err(user)? {
            return Err(user(format!(
                "Input {} must support random access to enable queries by interval. If it's a file, please index it using the bundled tool IndexFeatureFile",
                self.path
            )));
        }
        let mut cursor = reader.query(contig, start, end).map_err(user)?;
        for result in cursor.by_ref() {
            visit(result.map_err(user)?);
        }
        cursor.close();
        Ok(())
    }

    fn close(&mut self) -> HtsResult<()> {
        if let Some(mut reader) = self.reader.take() {
            reader.close().map_err(user)?;
        }
        Ok(())
    }
}

struct FastaAlternateReferenceMaker<'a> {
    reference: FastaReferenceMaker<'a>,
    variants: FeatureInput<'a>,
    snpmask: Option<FeatureInput<'a>>,
    snpmaskPriority: bool,
    iupacSample: Option<&'a str>,
    deletionBasesRemaining: i32,
}

impl FastaAlternateReferenceMaker<'_> {
    fn getFirstConcreteAltAllele(alleles: &[Allele]) -> Option<&Allele> {
        alleles
            .iter()
            .find(|a| !a.isSymbolic() && a.isCalled() && !a.equals(&Allele::SPAN_DEL))
    }

    fn getIUPACBase(genotype: &Genotype, out: &mut Vec<u8>) -> HtsResult<()> {
        let first = genotype.getAllele(0).map_err(user)?;
        if genotype.getAlleles().contains(&Allele::SPAN_DEL) {
            if genotype.isHomVar() {
                out.push(b' ');
            } else {
                let concrete = if first.equals(&Allele::SPAN_DEL) {
                    genotype.getAllele(1).map_err(user)?
                } else {
                    first
                };
                out.extend_from_slice(concrete.getBaseString().as_bytes());
            }
        } else if !genotype.isHet() {
            out.extend_from_slice(first.getBaseString().as_bytes());
        } else {
            let second = genotype.getAllele(1).map_err(user)?;
            let base = |a: &Allele| {
                a.getBases().first().copied().ok_or_else(|| {
                Failure(3, "java.lang.ArrayIndexOutOfBoundsException: Index 0 out of bounds for length 0".into())
            })
            };
            out.push(basesToIUPAC(base(first)?, base(second)?));
        }
        Ok(())
    }

    fn handlePosition(
        &mut self,
        base: u8,
        call: Option<&VariantContext>,
        masked: bool,
        out: &mut Vec<u8>,
    ) -> HtsResult<()> {
        if self.deletionBasesRemaining > 0 {
            self.deletionBasesRemaining -= 1;
        } else if self.snpmaskPriority && masked {
            out.push(b'N');
        } else if let Some(vc) = call {
            if vc.isSimpleDeletion() {
                self.deletionBasesRemaining = vc.getReference().length() - 1;
                out.push(base);
            } else {
                let empty;
                let alt = match Self::getFirstConcreteAltAllele(vc.getAlternateAlleles()) {
                    Some(a) => a,
                    None => {
                        empty = Allele::create(b" ", false)
                            .map_err(|e| Failure(3, format!("{}: {e}", e.className())))?;
                        &empty
                    }
                };
                if let Some(name) = self.iupacSample.filter(|_| vc.isSNP()) {
                    let gt = vc.getGenotype(name).map_err(user)?.ok_or_else(|| {
                        Failure(
                            3,
                            format!(
                        "java.lang.IllegalArgumentException: The genotype is null for sample {name}"
                    ),
                        )
                    })?;
                    Self::getIUPACBase(gt, out)?;
                } else {
                    out.extend_from_slice(alt.getBases());
                }
            }
        } else {
            out.push(if masked { b'N' } else { base });
        }
        Ok(())
    }
}

impl ReferenceWalker for FastaAlternateReferenceMaker<'_> {
    fn initializeFeatures(&mut self, reference: &SAMSequenceDictionary) -> HtsResult<()> {
        self.variants.open(reference)?;
        if let Some(mask) = &mut self.snpmask {
            mask.open(reference)?;
        }
        Ok(())
    }

    fn onTraversalStart(&mut self) -> HtsResult<()> {
        self.reference.onTraversalStart()?;
        if self.snpmaskPriority && self.snpmask.is_none() {
            return Err("Cannot specify --snp-mask-priority without  --snp-mask".into());
        }
        if let Some(sample) = self.iupacSample {
            if !self
                .variants
                .header()?
                .getGenotypeSamples()
                .iter()
                .any(|name| name == sample)
            {
                return Err(user(
                    "Bad input: the IUPAC sample specified is not present in the provided VCF file",
                ));
            }
        }
        Ok(())
    }

    fn apply(&mut self, contig: &str, start: i32, bases: &[u8]) -> HtsResult<()> {
        let end = (i64::from(start) + bases.len() as i64 - 1) as i32;
        // Preserve reader order for ties, and defer genotype decoding until
        // a SNP survives both deletion and priority-mask checks.
        let mut calls = Vec::new();
        self.variants.query(contig, start, end, |vc| {
            if !vc.isFiltered()
                && vc.getStart() >= start
                && (vc.isSimpleDeletion() || vc.isSimpleInsertion() || vc.isSNP())
            {
                calls.push(vc);
            }
        })?;
        let mut masks = Vec::new();
        if let Some(mask) = &mut self.snpmask {
            mask.query(contig, start, end, |vc| {
                if vc.isSNP() {
                    masks.push((vc.getStart(), vc.getEnd()));
                }
            })?;
        }
        let mut sites = calls.iter().peekable();
        let mut masked = masks.into_iter().peekable();
        let mut out = Vec::with_capacity(bases.len());
        for (pos, &base) in (start..=end).zip(bases) {
            while sites.peek().is_some_and(|vc| vc.getStart() < pos) {
                sites.next();
            }
            while masked.peek().is_some_and(|(_, last)| *last < pos) {
                masked.next();
            }
            let call = sites.peek().copied().filter(|vc| vc.getStart() == pos);
            let isMasked = masked.peek().is_some_and(|(first, _)| *first <= pos);
            self.handlePosition(base, call, isMasked, &mut out)?;
        }
        // The description uses input coordinates even for deletions and
        // insertions, including intervals with no remaining sequence.
        self.reference.addToReference(contig, start, end, &out)
    }

    fn onTraversalSuccess(&mut self) -> HtsResult<()> {
        self.reference.onTraversalSuccess()
    }

    fn closeTool(&mut self) -> HtsResult<()> {
        self.reference
            .closeTool()
            .and(self.variants.close())
            .and(self.snpmask.as_mut().map_or(Ok(()), FeatureInput::close))
    }
}

fn instanceMain(args: &[impl AsRef<OsStr>]) -> HtsResult<()> {
    const FIELDS: &[Spec<'static>] = &[
        Spec::new("variant", "V", false, false)
            .required()
            .taggable(),
        Spec::new("snp-mask", "", false, false).taggable(),
        Spec::new("use-jdk-deflater", "jdk-deflater", true, false),
        Spec::new("snp-mask-priority", "", true, false),
        Spec::new("use-iupac-sample", "", false, false),
        Spec::new("output", "O", false, false).required(),
        Spec::new("line-width", "", false, false),
        Spec::new("reference", "R", false, false).required(),
        Spec::new("intervals", "L", false, true).suppress_file_expansion(),
        Spec::new("exclude-intervals", "XL", false, true).suppress_file_expansion(),
        Spec::new("interval-set-rule", "isr", false, false),
        Spec::new("interval-merging-rule", "imr", false, false),
        Spec::new("interval-padding", "ip", false, false),
        Spec::new("interval-exclusion-padding", "ixp", false, false),
        Spec::new("QUIET", "", true, false),
        Spec::new("verbosity", "", false, false),
    ];
    let raw = args
        .iter()
        .map(|arg| {
            arg.as_ref()
                .to_str()
                .map(String::from)
                .ok_or("Invalid UTF-8 argument")
        })
        .collect::<Result<Vec<_>, _>>()?;
    let parsed = CommandLineArgumentParser::new(FIELDS)
        .parseArguments(&raw)
        .map_err(|e| Failure(1, e.message))?;
    if parsed.get("help") == Some("true") || parsed.get("version") == Some("true") {
        return Err(Failure(
            69,
            "Requested help or version is unavailable for this invocation".into(),
        ));
    }
    let mut intervals = IntervalArgumentCollection::default();
    intervals.intervalStrings = parsed
        .values("intervals")
        .iter()
        .map(String::as_str)
        .collect();
    for name in [
        "exclude-intervals",
        "interval-set-rule",
        "interval-merging-rule",
        "interval-padding",
        "interval-exclusion-padding",
    ] {
        for value in parsed.values(name) {
            intervals.argument(name, value)?;
        }
    }
    let variant = parsed
        .get("variant")
        .ok_or("Argument variant was missing")?;
    let output = parsed.get("output").ok_or("Argument output was missing")?;
    let reference = parsed
        .get("reference")
        .ok_or("Argument reference was missing")?;
    let mut maker = FastaAlternateReferenceMaker {
        reference: FastaReferenceMaker::new(output, parsed.get("line-width"))?,
        variants: FeatureInput::new(variant),
        snpmask: parsed.get("snp-mask").map(FeatureInput::new),
        snpmaskPriority: parsed.get("snp-mask-priority") == Some("true"),
        iupacSample: parsed.get("use-iupac-sample"),
        deletionBasesRemaining: 0,
    };
    // Keep the launcher compression level active through writer close and GZI emission.
    crate::gkl_bgzf::with_compression(
        crate::gkl_bgzf::Level::Launcher,
        parsed.get("use-jdk-deflater") == Some("true"),
        || traverse(reference, &intervals, &mut maker),
    )
}

pub fn run(args: &[String]) -> Result<(), String> {
    instanceMain(args).map_err(|error| error.to_string())
}

pub fn run_cli(args: &[String]) -> ExitCode {
    run_os(args)
}

pub fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    report(instanceMain(args))
}
