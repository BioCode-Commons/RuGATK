//! BwaMemIndexImageCreator.java, GATK 4.7.0.0.
#![allow(non_snake_case)]
use crate::{
    bwa_mem_index::BwaMemIndex,
    failure::HtsResult,
    queryname_sam::run_cli_with_temp,
};
use rupicard_barclay::argparser::command_line_argument_parser::ArgumentSpec as Spec;
use std::{ffi::OsStr, path::Path, process::ExitCode};

struct BwaMemIndexImageCreator<'a> {
    referenceFastaLoc: &'a str,
    referenceIndexImageOutputLoc: Option<&'a str>,
}

impl BwaMemIndexImageCreator<'_> {
    fn doWork(&self, tmp: &Path) -> HtsResult<()> {
        let default;
        let image = if let Some(output) = self.referenceIndexImageOutputLoc {
            output
        } else {
            default = format!("{}.img", self.referenceFastaLoc);
            &default
        };
        BwaMemIndex::createIndexImageFromFastaFile(self.referenceFastaLoc, image, tmp)
    }
}

pub fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    let fields = [
        Spec::new("input", "I", false, false).required(),
        Spec::new("output", "O", false, false),
        Spec::new("tmp-dir", "", false, false),
        Spec::new("QUIET", "", true, false),
        Spec::new("verbosity", "", false, false),
        Spec::new("use-jdk-inflater", "", true, false),
        Spec::new("use-jdk-deflater", "", true, false),
    ];
    run_cli_with_temp(args, &fields, crate::gkl_bgzf::Level::Writer, |args, tmp| {
        BwaMemIndexImageCreator {
            referenceFastaLoc: args.get("input").expect("required input"),
            referenceIndexImageOutputLoc: args.get("output"),
        }.doWork(tmp.unwrap_or(Path::new("/tmp")))
    })
}
