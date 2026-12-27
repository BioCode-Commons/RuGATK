//! Local RampedHaplotypeCaller assembly snapshots.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    haplotype_bam_writer_native::{HaplotypeBAMWriter, WriterType},
    haplotype_native::Haplotype,
    off_ramp_base::{Info, OffRampBase},
    queryname_sam::exception,
    ramp_base::RampBase,
    sam_file_destination_native::SAMFileDestination,
    simple_interval::SimpleInterval,
};
use ruhtsjdk::htsjdk::samtools::SAMFileHeader;
use std::{
    fs::{self, File},
    io,
    path::{Path, PathBuf},
    sync::atomic::{AtomicU64, Ordering},
};

#[derive(Clone, Copy)]
pub struct Region<'a> {
    pub activeSpan: &'a SimpleInterval,
    pub paddedSpan: &'a SimpleInterval,
}
impl Region<'_> {
    fn getJson(self) -> Info {
        Info::Object(vec![
            ("activeSpan".into(), Info::Text(self.activeSpan.toString())),
            ("paddedSpan".into(), Info::Text(self.paddedSpan.toString())),
        ])
    }
}
pub struct Assembly<'a> {
    pub paddedReferenceLoc: &'a SimpleInterval,
    /// Properties of the original checkpoint region, before trimming.
    pub isActive: bool,
    pub readCount: usize,
    pub regionForGenotyping: Region<'a>,
    pub haplotypes: &'a [&'a Haplotype],
    pub header: &'a SAMFileHeader,
}

fn ioError(error: io::Error) -> crate::failure::Failure {
    exception("java.io.IOException", error)
}

/// Only the two known files inside this exclusively created directory
/// are owned here. They are intermediate inputs to the zip writer.
pub(crate) struct StagedBam(PathBuf);
impl StagedBam {
    pub(crate) fn new(root: &Path) -> io::Result<Self> {
        static NEXT: AtomicU64 = AtomicU64::new(0);
        let mut create = fs::DirBuilder::new();
        #[cfg(unix)]
        {
            use std::os::unix::fs::DirBuilderExt;
            create.mode(0o700);
        }
        loop {
            let id = NEXT.fetch_add(1, Ordering::Relaxed);
            let dir = root.join(format!("haplotypes_{}_{id}", std::process::id()));
            match create.create(&dir) {
                Err(e) if e.kind() == io::ErrorKind::AlreadyExists => continue,
                Err(e) => return Err(e),
                Ok(()) => return Ok(Self(dir)),
            }
        }
    }
    pub(crate) fn bam(&self) -> PathBuf {
        self.0.join("haplotypes.bam")
    }
    pub(crate) fn bai(&self) -> PathBuf {
        self.0.join("haplotypes.bai")
    }
}
impl Drop for StagedBam {
    fn drop(&mut self) {
        let _ = fs::remove_file(self.bam());
        let _ = fs::remove_file(self.bai());
        let _ = fs::remove_dir(&self.0);
    }
}

pub struct AssemblerOffRamp {
    output: OffRampBase,
    temp: PathBuf,
    bam: Option<(HaplotypeBAMWriter<SAMFileDestination>, StagedBam)>,
    regions: Vec<Info>,
}
impl AssemblerOffRamp {
    pub fn new(filename: &Path, tmpDir: &Path) -> HtsResult<Self> {
        Self::open(filename, tmpDir).map_err(ioError)
    }
    pub(crate) fn open(filename: &Path, tmpDir: &Path) -> io::Result<Self> {
        Ok(Self {
            output: OffRampBase::new(filename)?,

            temp: tmpDir.to_owned(),
            bam: None,
            regions: Vec::new(),
        })
    }

    /// The only name used by the two assembly checkpoints is assemblyResult.
    pub fn add(
        &mut self,
        loc: &SimpleInterval,
        value: Option<Assembly<'_>>,
        nonVariantLeftFlankRegion: Option<Region<'_>>,
        nonVariantRightFlankRegion: Option<Region<'_>>,
    ) -> HtsResult<()> {
        let mut region = vec![
            ("contig".into(), Info::Text(loc.getContig().to_owned())),
            ("start".into(), Info::Number(loc.getStart())),
            ("end".into(), Info::Number(loc.getEnd())),
        ];
        let mut assembly = Vec::new();
        if let Some(v) = &value {
            assembly.push((
                "paddedReferenceLoc".into(),
                Info::Text(v.paddedReferenceLoc.toString()),
            ));
            assembly.push((
                "regionForGenotyping".into(),
                v.regionForGenotyping.getJson(),
            ));
        }
        if let Some(left) = nonVariantLeftFlankRegion {
            assembly.push(("nonVariantLeftFlankRegion".into(), left.getJson()));
        }
        if let Some(right) = nonVariantRightFlankRegion {
            assembly.push(("nonVariantRightFlankRegion".into(), right.getJson()));
        }
        if let Some(v) = value {
            self.writeHaplotypes(loc, v)?;
        }
        if !assembly.is_empty() {
            region.push(("assemblyResult".into(), Info::Object(assembly)));
        }
        self.regions.push(Info::Object(region));
        Ok(())
    }

    fn writeHaplotypes(&mut self, loc: &SimpleInterval, value: Assembly<'_>) -> HtsResult<()> {
        if self.bam.is_none() {
            let files = StagedBam::new(&self.temp).map_err(ioError)?;
            let mut writer = HaplotypeBAMWriter::new(
                WriterType::ALL_POSSIBLE_HAPLOTYPES,
                &files.bam(),
                true,
                false,
                value.header,
            )?;
            writer.setAddSpecialTag(true);
            self.bam = Some((writer, files));
        }
        let (writer, _) = self.bam.as_mut().expect("opened above");
        writer.writeAssemblyRegion(
            value.haplotypes,
            value.paddedReferenceLoc,
            loc,
            value.isActive,
            value.readCount,
        )
    }

    pub fn close(self) -> HtsResult<()> {
        self.closeWith(ioError)
    }
    pub(crate) fn closeWith(
        mut self,
        onError: impl Fn(io::Error) -> crate::failure::Failure,
    ) -> HtsResult<()> {
        if let Some((mut writer, files)) = self.bam.take() {
            writer.close()?;
            drop(writer);
            self.output
                .addEntry(
                    None,
                    "haplotypes.bam",
                    File::open(files.bam()).map_err(&onError)?,
                )
                .map_err(&onError)?;
            let index = RampBase::getBamIndexPath(&files.bam()).map_err(&onError)?;
            if index != std::path::absolute(files.bai()).map_err(&onError)? {
                return Err(onError(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "Temporary parent directory contains .bam",
                )));
            }
            self.output
                .addEntry(None, "haplotypes.bai", File::open(index).map_err(&onError)?)
                .map_err(&onError)?;
        }
        let info = Info::Object(vec![("regions".into(), Info::Array(self.regions))])
            .toString2()
            .map_err(&onError)?;
        self.output.close(&info).map_err(&onError)
    }
}
