//! Per-reference BWA-MEM alignment for SV contigs. The native index is
//! private to this aligner, unlike BwaMemIndexCache's shared Spark indices.
#![allow(non_snake_case)]
use crate::{
    bwa_mem_aligner::{Alignment, BwaMemAligner},
    bwa_mem_alignment::BwaMemAlignment,
    bwa_mem_index::BwaMemIndex,
    failure::{Failure, HtsResult},
    sv_aligned_contig::AlignedContig,
    sv_alignment_interval::AlignmentInterval,
};
use ruhtsjdk::htsjdk::samtools::reference::{FastaReferenceWriter, FastaReferenceWriterError};
use rupicard_jdk::java::{
    lang::object::{JavaEq, JavaHash},
    util::linked_hash_map::LinkedHashMap,
};
use std::{
    borrow::Cow,
    fs::{self, DirBuilder, File},
    io::{self, Read},
    os::unix::fs::DirBuilderExt,
    path::PathBuf,
    rc::Rc,
};

pub type BasesOf<'a, T> = dyn for<'t> Fn(&'t T) -> Vec<Cow<'t, [u8]>> + 'a;
pub type TriFunction<'a, T, U> = dyn Fn(&T, &[Vec<Alignment>], &[String]) -> HtsResult<U> + 'a;
pub type AlignmentFilter<'a> = Option<Box<dyn Fn(&BwaMemAlignment<'_>) -> bool + 'a>>;
pub const NO_FILTER: AlignmentFilter<'static> = None;

struct IndexFiles {
    directory: PathBuf,
    fasta: PathBuf,
    image: PathBuf,
}

fn temporaryFileError(e: io::Error) -> Failure {
    let text = e.to_string();
    let message = text.split(" (os error ").next().unwrap_or(&text);
    Failure(3, format!("org.broadinstitute.hellbender.exceptions.GATKException: Cannot create temp file: {message}"))
}

fn fastaError(e: FastaReferenceWriterError) -> Failure {
    if matches!(e, FastaReferenceWriterError::Io(_)) {
        Failure(
            3,
            "org.broadinstitute.hellbender.exceptions.GATKException: could not create index files"
                .into(),
        )
    } else {
        Failure(3, format!("{}: {e}", e.className()))
    }
}

impl IndexFiles {
    fn new() -> HtsResult<Self> {
        // The image parser trusts the mapping. Create both files inside a
        // fresh private directory, never in a pre-existing pair of paths.
        let mut random = File::open("/dev/urandom").map_err(temporaryFileError)?;
        loop {
            let mut bytes = [0; 8];
            random.read_exact(&mut bytes).map_err(temporaryFileError)?;
            let name = format!("ssvh-temp{}", u64::from_ne_bytes(bytes));
            let directory = std::env::temp_dir().join(&name);
            match DirBuilder::new().mode(0o700).create(&directory) {
                Err(e) if e.kind() == io::ErrorKind::AlreadyExists => continue,
                Err(e) => return Err(temporaryFileError(e)),
                Ok(()) => {
                    return Ok(Self {
                        fasta: directory.join(format!("{name}.fasta")),
                        image: directory.join(format!("{name}.img")),
                        directory,
                    });
                }
            }
        }
    }

    fn build(&self, name: &str, bases: &[u8]) -> HtsResult<BwaMemIndex> {
        FastaReferenceWriter::writeSingleSequenceReference(
            &self.fasta,
            false,
            false,
            name,
            None,
            bases,
        )
        .map_err(fastaError)?;
        let pathError = || Failure(69, "BWA paths require BMP characters".into());
        let fasta = self.fasta.to_str().ok_or_else(pathError)?;
        let image = self.image.to_str().ok_or_else(pathError)?;
        BwaMemIndex::createIndexImageFromFastaFile(fasta, image, &self.directory)?;
        let _ = fs::remove_file(&self.fasta);
        // SAFETY: the pinned BWA library produced this image in a directory
        // owned exclusively by this instance. We never modify it, and release
        // the mapping before removing the image.
        unsafe { BwaMemIndex::openImage(image) }
    }
}

impl Drop for IndexFiles {
    fn drop(&mut self) {
        let _ = fs::remove_file(&self.fasta);
        let _ = fs::remove_file(&self.image);
        let _ = fs::remove_dir(&self.directory);
    }
}

pub struct SingleSequenceReferenceAligner<'a, T, U> {
    aligner: BwaMemAligner<'static>,
    files: Option<IndexFiles>,
    refNames: [String; 1],
    basesOf: Box<BasesOf<'a, T>>,
    alignmentOf: Box<TriFunction<'a, T, U>>,
    alignmentFilter: AlignmentFilter<'a>,
}

impl<'a, T, U> SingleSequenceReferenceAligner<'a, T, U> {
    pub fn new(
        name: &str,
        bases: &[u8],
        basesOf: impl for<'t> Fn(&'t T) -> Vec<Cow<'t, [u8]>> + 'a,
        alignmentOf: impl Fn(&T, &[Vec<Alignment>], &[String]) -> HtsResult<U> + 'a,
    ) -> HtsResult<Self> {
        Self::withFilter(name, bases, basesOf, alignmentOf, NO_FILTER)
    }

    pub fn withFilter(
        name: &str,
        bases: &[u8],
        basesOf: impl for<'t> Fn(&'t T) -> Vec<Cow<'t, [u8]>> + 'a,
        alignmentOf: impl Fn(&T, &[Vec<Alignment>], &[String]) -> HtsResult<U> + 'a,
        alignmentFilter: AlignmentFilter<'a>,
    ) -> HtsResult<Self> {
        if bases.is_empty() {
            return Err(Failure(3, "java.lang.IllegalStateException: the reference contig bases sequence must have at least one base".into()));
        }
        let files = IndexFiles::new()?;
        let index = files.build(name, bases)?;
        Ok(Self {
            aligner: BwaMemAligner::withOwnedIndex(index)?,
            files: Some(files),
            refNames: [name.to_owned()],
            basesOf: Box::new(basesOf),
            alignmentOf: Box::new(alignmentOf),
            alignmentFilter,
        })
    }

    pub fn getAligner(&mut self) -> &mut BwaMemAligner<'static> {
        &mut self.aligner
    }

    pub fn alignIterable(&self, inputs: impl IntoIterator<Item = T>) -> HtsResult<Vec<U>> {
        self.align(&inputs.into_iter().collect::<Vec<_>>())
    }

    pub fn align(&self, inputs: &[T]) -> HtsResult<Vec<U>> {
        self.checkNotClosed()?;
        let seqs: Vec<_> = inputs.iter().map(&self.basesOf).collect();
        // One BWA call per batch. Pairing, sequence ordinals, and tie breaking
        // depend on the position within this exact flattened list.
        let flattenSeqs: Vec<&[u8]> = seqs.iter().flatten().map(Cow::as_ref).collect();
        let mut alignments = self.aligner.alignSeqs(&flattenSeqs)?;
        if alignments.len() != flattenSeqs.len() {
            return Err(Failure(3, format!(
                "java.lang.IllegalStateException: something went terribly wrong and the number of returned alignment list does not correspond to the number of input sequences: {} != {}",
                alignments.len(), flattenSeqs.len()
            )));
        }
        let mut result = Vec::with_capacity(inputs.len());
        let mut nextAlignmentIndex = 0;
        for (input, sequences) in inputs.iter().zip(&seqs) {
            let start = nextAlignmentIndex;
            nextAlignmentIndex += sequences.len();
            let relevant = &mut alignments[start..nextAlignmentIndex];
            if let Some(filter) = &self.alignmentFilter {
                for hits in relevant.iter_mut() {
                    hits.retain(|hit| filter(&hit.asAlignment()));
                }
            }
            result.push((self.alignmentOf)(input, relevant, &self.refNames)?);
        }
        Ok(result)
    }

    pub fn alignMap<V: JavaEq + JavaHash>(
        &self,
        inputs: &[T],
        keyOf: impl Fn(&T, &U) -> V,
    ) -> HtsResult<LinkedHashMap<V, U>> {
        let outs = self.align(inputs)?;
        let mut result = LinkedHashMap::new();
        for (input, output) in inputs.iter().zip(outs) {
            let key = keyOf(input, &output);
            result.computeIfAbsent(key, |_| Some(output));
        }
        Ok(result)
    }

    fn checkNotClosed(&self) -> HtsResult<()> {
        if self.files.is_none() {
            Err(Failure(
                3,
                "java.lang.IllegalStateException: operation not allowed once the aligner is closed"
                    .into(),
            ))
        } else {
            Ok(())
        }
    }

    pub fn close(&mut self) -> HtsResult<()> {
        if let Some(files) = self.files.take() {
            self.aligner.close();
            let result = self.aligner.closeOwnedIndex();
            drop(files);
            result?;
        }
        Ok(())
    }
}

impl<'a, T> SingleSequenceReferenceAligner<'a, T, AlignedContig> {
    pub fn contigsAligner(
        refName: &str,
        refBases: &[u8],
        nameOf: impl Fn(&T) -> String + 'a,
        basesOf: impl for<'t> Fn(&'t T) -> Cow<'t, [u8]> + 'a,
    ) -> HtsResult<Self> {
        // The original obtains the bases twice, before BWA and again after
        // nameOf. Preserve callback order, even for nontrivial providers.
        let basesOf = Rc::new(basesOf);
        let extract = Rc::clone(&basesOf);
        Self::withFilter(
            refName,
            refBases,
            move |t| vec![extract(t)],
            move |t, groups, refNames| {
                let name = nameOf(t);
                let bases = basesOf(t);
                let length = i32::try_from(bases.len())
                    .map_err(|_| Failure(69, "Contig exceeds Java array length".into()))?;
                let intervals = groups[0]
                    .iter()
                    .map(|hit| {
                        AlignmentInterval::fromBwaMemAlignment(hit.asAlignment(), refNames, length)
                    })
                    .collect::<HtsResult<_>>()?;
                AlignedContig::new(name, bases.into_owned(), Some(intervals))
            },
            // The upstream predicate rejects secondary (0x100), not
            // supplementary (0x800), alignments.
            Some(Box::new(|bma| bma.refId >= 0 && bma.samFlag & 0x100 == 0)),
        )
    }
}

impl<T, U> Drop for SingleSequenceReferenceAligner<'_, T, U> {
    fn drop(&mut self) {
        let _ = self.close();
    }
}
