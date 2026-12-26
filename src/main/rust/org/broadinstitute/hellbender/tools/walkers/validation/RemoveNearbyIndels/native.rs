//! Single-pass removal of nearby indels in coordinate order.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    variant_walker_base_native::{getDefaultToolVCFHeaderLines, internal, run_cli, writerError, VariantWalkerBase},
};
use ruhtsjdk::htsjdk::variant::{
    variantcontext::{writer::VariantContextWriter, VariantContext},
    vcf::VCFHeader,
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use rupicard_jdk::java::lang::{integer::parseInt, j_str::JStr};
use std::{collections::VecDeque, ffi::OsStr, process::ExitCode};

const MIN_INDEL_SPACING_NAME: &str = "min-indel-spacing";
const OPTIONS: &[Spec<'static>] = &[
    Spec::new("output", "O", false, false).required().taggable(),
    Spec::new(MIN_INDEL_SPACING_NAME, MIN_INDEL_SPACING_NAME, false, false),
];

struct VariantBuffer<'a> {
    minIndelSpacing: i32,
    lastIndel: Option<(String, i32)>,
    buffer: VecDeque<VariantContext>,
    vcfWriter: &'a mut dyn VariantContextWriter,
}

impl VariantBuffer<'_> {
    fn add(&mut self, vc: VariantContext) -> HtsResult<()> {
        let indel = vc.isIndel();
        let nearby = self.nearby(&vc);
        let firstIndel = indel && self.lastIndel.is_none();
        // Keep the current indel as the left neighbour even when both
        // indels are dropped. A chain of three must lose all three.
        if indel {
            self.lastIndel = Some((vc.getContig().to_owned(), vc.getEnd()));
        }
        if nearby && indel {
            self.emitAllNonIndels()
        } else {
            if !firstIndel && !nearby {
                self.emitAllVariants()?;
            }
            self.buffer.push_back(vc);
            Ok(())
        }
    }

    fn nearby(&self, right: &VariantContext) -> bool {
        self.lastIndel.as_ref().is_some_and(|(contig, end)| {
            contig == right.getContig()
                && right.getStart().wrapping_sub(*end) < self.minIndelSpacing
        })
    }

    fn emitAllNonIndels(&mut self) -> HtsResult<()> {
        for vc in self.buffer.drain(..) {
            if !vc.isIndel() {
                self.vcfWriter.add(vc).map_err(writerError)?;
            }
        }
        Ok(())
    }

    fn emitAllVariants(&mut self) -> HtsResult<()> {
        for vc in self.buffer.drain(..) {
            self.vcfWriter.add(vc).map_err(writerError)?;
        }
        Ok(())
    }

    fn emitRemaining(&mut self) -> HtsResult<()> {
        // Every new indel flushes or removes the previous one. If an
        // indel remains, it is the very object retained by Java's
        // "vc == lastIndel" clause, including when it overlaps itself.
        self.emitAllVariants()
    }
}

fn execute(args: &ParsedArguments<'_>) -> HtsResult<()> {
    let minIndelSpacing = match args.get(MIN_INDEL_SPACING_NAME) {
        Some(s) => parseInt(&JStr::from(s)).map_err(|_| Failure(1, format!(
            "Argument {MIN_INDEL_SPACING_NAME} has a bad value: {s}. Failure constructing 'Integer' from the string '{s}'."
        )))?,
        None => 1,
    };
    let mut source = VariantWalkerBase::new(args, &mut Vec::new())?;
    let input = source.getHeaderForVariants();
    let mut header = VCFHeader::fromMetaDataAndSamples(
        input.getMetaDataInSortedOrder().map_err(internal)?,
        input.getGenotypeSamples().to_vec(),
    ).map_err(internal)?;
    let mut lines = Vec::new();
    getDefaultToolVCFHeaderLines(&mut lines, args, "RemoveNearbyIndels", &[
        ("output", None), (MIN_INDEL_SPACING_NAME, Some("1")),
    ])?;
    for line in lines {
        header.addMetaDataLine(line);
    }

    let mut writer = source.createVCFWriter(args)?;
    let status = writer.writeHeader(&header).map_err(internal).and_then(|()| {
        let mut variantBuffer = VariantBuffer {
            minIndelSpacing,
            lastIndel: None,
            buffer: VecDeque::new(),
            vcfWriter: &mut *writer,
        };
        source.traverse(|vc| variantBuffer.add(vc))?;
        variantBuffer.emitRemaining()
    });
    let closed = writer.close().map_err(internal);
    status?;
    closed?;
    source.close()?;
    println!("Tool returned:\nSUCCESS");
    Ok(())
}

pub fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    run_cli(args, OPTIONS, execute)
}
