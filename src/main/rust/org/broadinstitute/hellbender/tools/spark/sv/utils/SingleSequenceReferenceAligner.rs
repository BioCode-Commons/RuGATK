//! A real, privately owned single-reference BWA aligner.
//!
//! The callbacks preserve original input order and grouping. All reference
//! writing uses RuHTSJDK; indexing/alignment uses the already pinned plain-C
//! BWA library. There is no Java/JNI build or runtime dependency.
#![allow(non_snake_case)]
use crate::{
    bwa_mem_aligner::{Alignment, BwaMemAligner},
    bwa_mem_index::BwaMemIndex,
    failure::{Failure, HtsResult},
    sv_aligned_contig::AlignedContig,
    sv_alignment_interval::AlignmentInterval,
};
use ruhtsjdk::htsjdk::samtools::reference::FastaReferenceWriter;
use std::{
    fs::{self, DirBuilder, File},
    io::Read,
    os::unix::fs::DirBuilderExt,
    path::PathBuf,
    rc::Rc,
};

fn illegal(message: impl std::fmt::Display) -> Failure {
    Failure(3, format!("java.lang.IllegalArgumentException: {message}"))
}
fn state(message: impl std::fmt::Display) -> Failure {
    Failure(3, format!("java.lang.IllegalStateException: {message}"))
}
fn indexFiles() -> Failure {
    Failure(
        3,
        "org.broadinstitute.hellbender.exceptions.GATKException: could not create index files"
            .into(),
    )
}

struct TemporaryReference {
    directory: PathBuf,
    fasta: PathBuf,
    image: PathBuf,
}
impl TemporaryReference {
    fn create() -> HtsResult<Self> {
        let mut random = [0u8; 16];
        File::open("/dev/urandom")
            .and_then(|mut f| f.read_exact(&mut random))
            .map_err(|_| indexFiles())?;
        let suffix = random
            .iter()
            .map(|b| format!("{b:02x}"))
            .collect::<String>();
        let directory = std::env::temp_dir().join(format!("ssvh-temp-{suffix}"));
        DirBuilder::new()
            .mode(0o700)
            .create(&directory)
            .map_err(|_| indexFiles())?;
        Ok(Self {
            fasta: directory.join("reference.fasta"),
            image: directory.join("reference.img"),
            directory,
        })
    }
}
impl Drop for TemporaryReference {
    fn drop(&mut self) {
        // Delete only files owned by this object; never recurse over a supplied
        // reference directory. The index is closed before its image is removed.
        let _ = fs::remove_file(&self.fasta);
        let _ = fs::remove_file(&self.image);
        let _ = fs::remove_dir(&self.directory);
    }
}

type BasesOf<'a, T> = Box<dyn Fn(&T) -> HtsResult<Vec<Vec<u8>>> + 'a>;
type AlignmentOf<'a, T, U> = Box<dyn Fn(&T, Vec<Vec<Alignment>>, &[String]) -> HtsResult<U> + 'a>;
type AlignmentFilter<'a> = Box<dyn Fn(&Alignment) -> bool + 'a>;

fn putIfAbsent<K, U, E, N>(
    entries: &mut Vec<(K, U)>,
    key: K,
    value: U,
    equals: &mut E,
    isNull: &mut N,
) where
    E: FnMut(&K, &K) -> bool,
    N: FnMut(&U) -> bool,
{
    // LinkedHashMap.putIfAbsent retains the original key and insertion position
    // but replaces a null value, including when the replacement is also null.
    if let Some((_, previous)) = entries.iter_mut().find(|(k, _)| equals(&key, k)) {
        if isNull(previous) {
            *previous = value;
        }
    } else {
        entries.push((key, value));
    }
}

pub struct SingleSequenceReferenceAligner<'a, T, U> {
    aligner: BwaMemAligner<'static>,
    temporary: TemporaryReference,
    refNames: Vec<String>,
    basesOf: BasesOf<'a, T>,
    alignmentOf: AlignmentOf<'a, T, U>,
    alignmentFilter: Option<AlignmentFilter<'a>>,
    closed: bool,
}

impl<'a, T, U> SingleSequenceReferenceAligner<'a, T, U> {
    pub fn new<B, A>(
        name: Option<&str>,
        bases: Option<&[u8]>,
        basesOf: B,
        alignmentOf: A,
    ) -> HtsResult<Self>
    where
        B: Fn(&T) -> HtsResult<Vec<Vec<u8>>> + 'a,
        A: Fn(&T, Vec<Vec<Alignment>>, &[String]) -> HtsResult<U> + 'a,
    {
        Self::create(name, bases, Box::new(basesOf), Box::new(alignmentOf), None)
    }

    pub fn newWithFilter<B, A, F>(
        name: Option<&str>,
        bases: Option<&[u8]>,
        basesOf: B,
        alignmentOf: A,
        filter: F,
    ) -> HtsResult<Self>
    where
        B: Fn(&T) -> HtsResult<Vec<Vec<u8>>> + 'a,
        A: Fn(&T, Vec<Vec<Alignment>>, &[String]) -> HtsResult<U> + 'a,
        F: Fn(&Alignment) -> bool + 'a,
    {
        Self::create(
            name,
            bases,
            Box::new(basesOf),
            Box::new(alignmentOf),
            Some(Box::new(filter)),
        )
    }

    fn create(
        name: Option<&str>,
        bases: Option<&[u8]>,
        basesOf: BasesOf<'a, T>,
        alignmentOf: AlignmentOf<'a, T, U>,
        alignmentFilter: Option<AlignmentFilter<'a>>,
    ) -> HtsResult<Self> {
        let name = name.ok_or_else(|| illegal("the input reference name cannot be null"))?;
        let bases = bases.ok_or_else(|| illegal("the input bases cannot be null"))?;
        if bases.is_empty() {
            return Err(state(
                "the reference contig bases sequence must have at least one base",
            ));
        }
        let temporary = TemporaryReference::create()?;
        FastaReferenceWriter::writeSingleSequenceReference(
            &temporary.fasta,
            false,
            false,
            name,
            None,
            bases,
        )
        .map_err(|e| {
            let class = e.className();
            if class.starts_with("java.io.") || class.starts_with("java.nio.file.") {
                indexFiles()
            } else {
                Failure(3, format!("{class}: {e}"))
            }
        })?;
        let fasta = temporary.fasta.to_str().ok_or_else(indexFiles)?;
        let image = temporary.image.to_str().ok_or_else(indexFiles)?;
        BwaMemIndex::createIndexImageFromFastaFile(fasta, image, &temporary.directory)?;
        let _ = fs::remove_file(&temporary.fasta);
        // SAFETY: this image was just generated by the pinned BWA release in
        // this object's private directory, and remains owned until close.
        let index = unsafe { BwaMemIndex::openImage(image)? };
        let aligner = BwaMemAligner::withOwnedIndex(index)?;
        Ok(Self {
            aligner,
            temporary,
            refNames: vec![name.to_owned()],
            basesOf,
            alignmentOf,
            alignmentFilter,
            closed: false,
        })
    }

    pub fn getAligner(&mut self) -> &mut BwaMemAligner<'static> {
        &mut self.aligner
    }

    pub fn align(&self, inputs: &[T]) -> HtsResult<Vec<U>> {
        self.alignOptional(Some(inputs))
    }

    pub fn alignOptional(&self, inputs: Option<&[T]>) -> HtsResult<Vec<U>> {
        if self.closed {
            return Err(state("operation not allowed once the aligner is closed"));
        }
        let inputs = inputs.ok_or_else(|| illegal("the input sequence array cannot be null"))?;
        let sequences = inputs
            .iter()
            .map(|input| (self.basesOf)(input))
            .collect::<HtsResult<Vec<_>>>()?;
        let flattened = sequences
            .iter()
            .flat_map(|group| group.iter().map(Vec::as_slice))
            .collect::<Vec<_>>();
        let alignments = self.aligner.alignSeqs(&flattened)?;
        if alignments.len() != flattened.len() {
            return Err(state(format!("something went terribly wrong and the number of returned alignment list does not correspond to the number of input sequences: {} != {}", alignments.len(), flattened.len())));
        }
        let mut alignments = alignments.into_iter();
        inputs
            .iter()
            .zip(sequences)
            .map(|(input, sequences)| {
                let relevant = alignments
                    .by_ref()
                    .take(sequences.len())
                    .map(|mut group| {
                        if let Some(filter) = &self.alignmentFilter {
                            group.retain(|alignment| filter(alignment));
                        }
                        group
                    })
                    .collect();
                (self.alignmentOf)(input, relevant, &self.refNames)
            })
            .collect()
    }

    pub fn alignIterable<I>(&self, inputs: I) -> HtsResult<Vec<U>>
    where
        I: IntoIterator<Item = T>,
    {
        self.align(&inputs.into_iter().collect::<Vec<_>>())
    }

    /// Insertion-ordered entries for non-null outputs and keys with matching Eq
    /// semantics. Use crate::kv::JavaDouble/JavaFloat for Java boxed floating
    /// keys: raw Rust floating equality does not match NaN or signed zero.
    /// Nullable outputs use alignByKeyNullable or the explicit policy form.
    pub fn alignByKey<K: Eq, F>(&self, inputs: &[T], keyOf: F) -> HtsResult<Vec<(K, U)>>
    where
        F: FnMut(&T, &U) -> HtsResult<K>,
    {
        self.alignByKeyWithPolicy(inputs, keyOf, |a, b| a == b, |_| false)
    }

    /// The original LinkedHashMap operation with explicit key equality and
    /// output-null policies. All output callbacks run before key callbacks.
    /// A later value replaces an existing null without moving the key.
    pub fn alignByKeyWithPolicy<K, F, E, N>(
        &self,
        inputs: &[T],
        mut keyOf: F,
        mut keyEquals: E,
        mut outputIsNull: N,
    ) -> HtsResult<Vec<(K, U)>>
    where
        F: FnMut(&T, &U) -> HtsResult<K>,
        E: FnMut(&K, &K) -> bool,
        N: FnMut(&U) -> bool,
    {
        let outputs = self.align(inputs)?;
        let mut result = Vec::with_capacity(outputs.len());
        for (input, output) in inputs.iter().zip(outputs) {
            let key = keyOf(input, &output)?;
            putIfAbsent(&mut result, key, output, &mut keyEquals, &mut outputIsNull);
        }
        Ok(result)
    }

    pub fn close(&mut self) -> HtsResult<()> {
        if self.closed {
            return Ok(());
        }
        self.aligner.close();
        self.closed = true;
        let result = self.aligner.closeOwnedIndex();
        let _ = fs::remove_file(&self.temporary.image);
        let _ = fs::remove_dir(&self.temporary.directory);
        result
    }
}

impl<T, U> SingleSequenceReferenceAligner<'_, T, Option<U>> {
    /// Java null outputs are represented by None. A null key can independently
    /// be represented by Option<K>; its first insertion position is retained.
    pub fn alignByKeyNullable<K: Eq, F>(
        &self,
        inputs: &[T],
        keyOf: F,
    ) -> HtsResult<Vec<(K, Option<U>)>>
    where
        F: FnMut(&T, &Option<U>) -> HtsResult<K>,
    {
        self.alignByKeyWithPolicy(inputs, keyOf, |a, b| a == b, Option::is_none)
    }
}

#[cfg(test)]
mod tests {
    use super::putIfAbsent;
    use crate::kv::JavaDouble;

    #[test]
    fn single_sequence_key_policy_new_key_is_equality_receiver() {
        let mut entries = Vec::new();
        let mut calls = Vec::new();
        for (key, value) in [("a-first", 1), ("b-second", 2), ("a-third", 3)] {
            putIfAbsent(
                &mut entries,
                key,
                value,
                &mut |new: &&str, old: &&str| {
                    calls.push(((*new).to_owned(), (*old).to_owned()));
                    new.as_bytes()[0] == old.as_bytes()[0]
                },
                &mut |_| false,
            );
        }
        assert_eq!(entries, vec![("a-first", 1), ("b-second", 2)]);
        assert_eq!(
            calls,
            vec![
                ("b-second".into(), "a-first".into()),
                ("a-third".into(), "a-first".into())
            ]
        );
    }

    #[test]
    fn single_sequence_nullable_key_replaces_value_without_reordering() {
        let mut entries = Vec::new();
        for (key, value) in [
            (None, None),
            (Some("b"), Some(2)),
            (None, None),
            (None, Some(3)),
            (None, Some(4)),
        ] {
            putIfAbsent(
                &mut entries,
                key,
                value,
                &mut |a, b| a == b,
                &mut Option::is_none,
            );
        }
        assert_eq!(entries, vec![(None, Some(3)), (Some("b"), Some(2))]);
    }

    #[test]
    fn single_sequence_java_double_keys_keep_signed_zero_and_merge_nan() {
        let mut entries = Vec::new();
        for (key, value) in [
            (f64::NAN, 1),
            (0.0, 2),
            (-0.0, 3),
            (f64::from_bits(0x7ff8_0000_0000_0042), 4),
        ] {
            putIfAbsent(
                &mut entries,
                JavaDouble(key),
                value,
                &mut |a, b| a == b,
                &mut |_| false,
            );
        }
        assert_eq!(
            entries.iter().map(|(_, v)| *v).collect::<Vec<_>>(),
            vec![1, 2, 3]
        );
        assert_eq!(entries[1].0 .0.to_bits(), 0);
        assert_eq!(entries[2].0 .0.to_bits(), 1 << 63);
    }
}

impl<T, U> Drop for SingleSequenceReferenceAligner<'_, T, U> {
    fn drop(&mut self) {
        let _ = self.close();
    }
}

pub fn contigsAligner<'a, T: 'a, N, B>(
    refName: Option<&str>,
    refBases: Option<&[u8]>,
    nameOf: N,
    basesOf: B,
) -> HtsResult<SingleSequenceReferenceAligner<'a, T, AlignedContig>>
where
    N: Fn(&T) -> HtsResult<String> + 'a,
    B: Fn(&T) -> HtsResult<Vec<u8>> + 'a,
{
    let basesOf = Rc::new(basesOf);
    let inputBases = Rc::clone(&basesOf);
    SingleSequenceReferenceAligner::newWithFilter(
        refName,
        refBases,
        move |input| Ok(vec![inputBases(input)?]),
        move |input, alignments, names| {
            let name = nameOf(input)?;
            // The original invokes basesOf again during output conversion.
            let bases = basesOf(input)?;
            let intervals = alignments[0]
                .iter()
                .map(|alignment| {
                    AlignmentInterval::fromBwaMemAlignment(
                        &alignment.asAlignment(),
                        names,
                        bases.len() as i32,
                    )
                })
                .collect::<HtsResult<Vec<_>>>()?;
            AlignedContig::new(name, bases, Some(intervals))
        },
        // Preserve the actual predicate: secondary, not supplementary, is
        // excluded, despite the original method's misleading prose comment.
        |alignment| {
            let a = alignment.asAlignment();
            a.refId >= 0 && a.samFlag & 0x100 == 0
        },
    )
}
