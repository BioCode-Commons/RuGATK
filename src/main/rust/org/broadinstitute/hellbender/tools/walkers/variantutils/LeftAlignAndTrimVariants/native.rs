//! LeftAlignAndTrimVariants without a Java runtime.
#![allow(non_snake_case)]
use crate::{
    copy_number_argument_validation_utils::integer,
    failure::HtsResult,
    gatk_variant_context_utils_native::{leftAlignAndTrim,splitSomaticVariantContextToBiallelics,splitVariantContextToBiallelics},
    gatk_vcf_constants::{ALLELE_FRACTION_KEY,ORIGINAL_AC_KEY,ORIGINAL_AF_KEY,ORIGINAL_AN_KEY},
    genotype_assignment_method::GenotypeAssignmentMethod::BEST_MATCH_TO_ORIGINAL,
    reference_context_native::ReferenceContext,
    variant_walker::native::user,
    variant_walker_base_native::{
        enabled,getDefaultToolVCFHeaderLines,internal,run_cli,writerError,VariantWalkerBase,
    },
    vcf_utils_native::updateHeaderContigLines,
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath,IOPath},
    variant::{
        variantcontext::VariantContext,
        vcf::{VCFHeader,VCFHeaderLineCount,VCFHeaderLineType,VCFInfoHeaderLine,VCFMetadataLine,VCFStandardHeaderLines,VCFUtils},
    },
};
use rupicard_barclay::argparser::command_line_argument_parser::{ArgumentSpec as Spec,ParsedArguments};
use std::{ffi::OsStr,process::ExitCode};

const OPTIONS:&[Spec<'static>]=&[
    Spec::new("output","O",false,false).required().taggable(),
    Spec::new("dont-trim-alleles","no-trim",true,false),
    Spec::new("split-multi-allelics","",true,false),
    Spec::new("keep-original-ac","",true,false),
    Spec::new("max-indel-length","",false,false),
    Spec::new("max-leading-bases","",false,false),
    Spec::new("suppress-reference-path","",true,false),
    Spec::new("reference","R",false,false).required().taggable(),
    Spec::new("sequence-dictionary","",false,false).taggable(),
];

fn createVCFHeaderLineList(input:&VCFHeader,args:&ParsedArguments<'_>)->HtsResult<Vec<VCFMetadataLine>> {
    let mut lines=VCFUtils::smartMergeHeaders(&mut [input.clone()],true).map_err(internal)?;
    getDefaultToolVCFHeaderLines(&mut lines,args,"LeftAlignAndTrimVariants",&[
        ("output",None),("dont-trim-alleles",Some("false")),("split-multi-allelics",Some("false")),
        ("keep-original-ac",Some("false")),("max-indel-length",Some("200")),
        ("max-leading-bases",Some("1000")),("suppress-reference-path",Some("false")),
    ])?;
    if enabled(args,"split-multi-allelics",false) {
        for key in ["AC","AN","AF"] {
            let line=VCFStandardHeaderLines::getInfoLine(key).map_err(internal)?.clone().into();
            if !lines.contains(&line) {lines.push(line);}
        }
    }
    if enabled(args,"keep-original-ac",false) {
        use VCFHeaderLineType::{Integer,Float};
        for line in [
            VCFInfoHeaderLine::new(ORIGINAL_AC_KEY,VCFHeaderLineCount::A,Integer,"Original AC"),
            VCFInfoHeaderLine::new(ORIGINAL_AF_KEY,VCFHeaderLineCount::A,Float,"Original AF"),
            VCFInfoHeaderLine::new(ORIGINAL_AN_KEY,1,Integer,"Original AN"),
        ] {
            lines.push(line.map_err(internal)?.into());
        }
    }
    Ok(lines)
}

struct LeftAlignAndTrimVariants {
    maxIndelSize:i32,
    maxLeadingBases:i32,
    trim:bool,
    lastContig:String,
    lastEnd:i32,
}

impl LeftAlignAndTrimVariants {
    fn apply(&mut self,vc:VariantContext,reference:&mut ReferenceContext)->HtsResult<VariantContext> {
        let length=vc.getIndelLengths().into_iter().flatten().map(i32::wrapping_abs).max().unwrap_or(0);
        let output=if length>self.maxIndelSize {vc} else {
            let distance=if vc.getContig()==self.lastContig {
                vc.getStart().wrapping_sub(self.lastEnd)
            } else {i32::MAX};
            leftAlignAndTrim(vc,reference,self.maxLeadingBases.min(distance.wrapping_sub(1)),self.trim)?
        };
        if self.lastContig!=output.getContig() {
            self.lastContig.clear();
            self.lastContig.push_str(output.getContig());
        }
        self.lastEnd=output.getEnd();
        Ok(output)
    }
}

fn execute(args:&ParsedArguments<'_>)->HtsResult<()> {
    let mut tool=LeftAlignAndTrimVariants{
        maxIndelSize:integer(args,"max-indel-length",200)?,
        maxLeadingBases:integer(args,"max-leading-bases",1000)?,
        trim:!enabled(args,"dont-trim-alleles",false),
        lastContig:String::new(),lastEnd:0,
    };
    let split=enabled(args,"split-multi-allelics",false);
    let keepOriginal=enabled(args,"keep-original-ac",false);
    let reference=HtsPath::new(args.get("reference").unwrap()).map_err(user)?;
    let mut bases=ReferenceContext::new(reference.toPath().map_err(user)?)?;
    let mut walker=if let Some(name)=args.get("sequence-dictionary") {
        let master=crate::update_vcf_sequence_dictionary_native::getMasterSequenceDictionary(name)?;
        VariantWalkerBase::newWithDictionary(args,&mut Vec::new(),Some(&master),
            |_,_|Ok(Some(master.clone())))?
    } else {
        VariantWalkerBase::new(args,&mut Vec::new())?
    };
    let input=walker.getHeaderForVariants();
    let mut samples=input.getGenotypeSamples().to_vec();
    samples.sort_by(|left,right|left.encode_utf16().cmp(right.encode_utf16()));
    let lines=updateHeaderContigLines(createVCFHeaderLineList(input,args)?,&reference,
        bases.getSequenceDictionary()?,enabled(args,"suppress-reference-path",false))?;
    let header=VCFHeader::fromMetaDataAndSamples(lines,samples).map_err(internal)?;
    let mut writer=walker.createVCFWriter(args)?;
    let status=writer.writeHeader(&header).map_err(writerError).and_then(|()|walker.traverse(|vc|{
        if split {
            let somatic=vc.getGenotypes().iterator().map_err(internal)?
                .any(|g|g.hasAnyAttribute(ALLELE_FRACTION_KEY));
            let parts=if somatic {
                splitSomaticVariantContextToBiallelics(vc,false,&header)?
            } else {
                splitVariantContextToBiallelics(vc,false,BEST_MATCH_TO_ORIGINAL,keepOriginal)?
            };
            for part in parts {
                writer.add(tool.apply(part,&mut bases)?).map_err(writerError)?;
            }
            return Ok(());
        }
        writer.add(tool.apply(vc,&mut bases)?).map_err(writerError)
    }));
    let closed=writer.close().map_err(internal);
    status?;
    closed?;
    walker.close()?;
    bases.close()?;
    println!("Tool returned:\nSUCCESS");
    Ok(())
}
pub fn run_os(args:&[impl AsRef<OsStr>])->ExitCode {
    run_cli(args,OPTIONS,execute)
}
