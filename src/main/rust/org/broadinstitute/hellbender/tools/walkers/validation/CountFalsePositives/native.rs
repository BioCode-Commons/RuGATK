//! CountFalsePositives.java, including the reference-block and mixed-allele cases.
#![allow(non_snake_case)]
use super::false_positive_record::FalsePositiveRecord;
use crate::{
    failure::{Failure, HtsResult},
    interval_argument_collection_native::IntervalArgumentCollection,
    simple_interval::SimpleInterval,
    variant_walker::native::{arguments, report, traverse, user, VariantSite},
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    variant::vcf::VCFStreamRecord,
};
use rupicard_jdk::java::lang::double;
use std::{ffi::OsStr, io, process::ExitCode};

struct CountFalsePositives {
    id: String,
    snpFalsePositiveCount: i64,
    indelFalsePositiveCount: i64,
}

impl CountFalsePositives {
    fn onTraversalStart(input: &str) -> HtsResult<Self> {
        let path = HtsPath::new(input).map_err(user)?;
        let id = path
            .getBaseName()
            .map_err(user)?
            .ok_or_else(|| {
                Failure(
                    3,
                    "java.util.NoSuchElementException: No value present".into(),
                )
            })?
            .to_owned();
        Ok(Self {
            id,
            snpFalsePositiveCount: 0,
            indelFalsePositiveCount: 0,
        })
    }

    fn apply(&mut self, variant: VariantSite<'_>) -> io::Result<()> {
        let isIndel = match variant {
            VariantSite::Local(VCFStreamRecord::Parsed(vc)) => {
                if vc.isFiltered() {
                    return Ok(());
                }
                vc.isIndel()
            }
            // The stream codec exposes only canonical unfiltered <NON_REF> blocks.
            VariantSite::Local(VCFStreamRecord::ReferenceBlock { .. }) => false,
            #[cfg(feature = "jvm-free")]
            VariantSite::Combined(site) => {
                // The combined gVCF operator emits an unset FILTER. The ordinary
                // VariantContext.getType includes NON_REF. A symbolic alternate
                // makes this site either symbolic or mixed, never a pure indel.
                if site.includes_non_ref() {
                    false
                } else {
                    use ruhtsjdk::htsjdk::variant::variantcontext::Allele;
                    let (ref_len, alts) = site.merged_alternates()?;
                    #[allow(deprecated)]
                    alts.iter()
                        .all(|a| a.len() != ref_len && !Allele::wouldBeSymbolicAllele(a))
                }
            }
        };
        let count = if isIndel {
            &mut self.indelFalsePositiveCount
        } else {
            &mut self.snpFalsePositiveCount
        };
        *count = count.wrapping_add(1);
        Ok(())
    }

    fn onTraversalSuccess(self, intervals: &[SimpleInterval], output: &str) -> HtsResult<()> {
        let targetTerritory = intervals
            .iter()
            .map(|i| i64::from(i.getEnd()) - i64::from(i.getStart()) + 1)
            .sum();
        let row = FalsePositiveRecord::new(
            self.id,
            self.snpFalsePositiveCount,
            self.indelFalsePositiveCount,
            targetTerritory,
        );
        let path = HtsPath::new(output).map_err(user)?;
        std::fs::write(
            path.toPath().map_err(user)?,
            FalsePositiveTableWriter::composeLine(&row),
        )
        .map_err(|_| {
            user(format!(
                "Encountered an IO exception while opening {output}"
            ))
        })?;
        println!("Tool returned:\nSUCCESS");
        Ok(())
    }
}

struct FalsePositiveTableWriter;
impl FalsePositiveTableWriter {
    fn composeLine(row: &FalsePositiveRecord) -> String {
        let mut table = String::from("id\tsnp\tindel\tsnp_FPR\tindel_FPR\ttarget_territory\n");
        let id = row.getId();
        if id.contains(['\t', '\n', '\r', '\\', '"']) {
            table.push('"');
            for c in id.chars() {
                if matches!(c, '\\' | '"') {
                    table.push('\\');
                }
                table.push(c);
            }
            table.push('"');
        } else {
            table.push_str(id);
        }
        use std::fmt::Write;
        writeln!(
            table,
            "\t{}\t{}\t{}\t{}\t{}",
            row.getSnpFalsePositives(),
            row.getIndelFalsePositives(),
            double::toString(row.getSnpFalsePositiveRate()),
            double::toString(row.getIndelFalsePositiveRate()),
            row.getTargetTerritory()
        )
        .expect("write into a String");
        table
    }
}

fn execute(args: &[impl AsRef<OsStr>]) -> HtsResult<()> {
    let (mut input, mut output, mut reference) = (None, None, None);
    let mut collection = IntervalArgumentCollection::default();
    collection.intervalStrings = arguments(args, |name, value| {
        let (slot, option) = match name {
            "V" | "variant" => (&mut input, "V/variant"),
            "O" | "output" => (&mut output, "O/output"),
            "R" | "reference" => (&mut reference, "R/reference"),
            _ => return collection.argument(name, value),
        };
        if slot.replace(value).is_some() {
            return Err(format!(
                "Illegal argument value: Argument '{option}' cannot be specified more than once."
            )
            .into());
        }
        Ok(())
    })?;
    let required = |name: &str| {
        Failure(
            1,
            format!("Argument {name} was missing: Argument '{name}' is required"),
        )
    };
    let output = output.ok_or_else(|| required("output"))?;
    let input = input.ok_or_else(|| required("variant"))?;
    if collection.intervalStrings.is_empty() {
        return Err(required("intervals"));
    }
    let mut tool = CountFalsePositives::onTraversalStart(input)?;
    let intervals = traverse(input, &collection, reference, |variant| tool.apply(variant))?;
    tool.onTraversalSuccess(&intervals, output)
}

pub fn run_cli_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    report(execute(args))
}
