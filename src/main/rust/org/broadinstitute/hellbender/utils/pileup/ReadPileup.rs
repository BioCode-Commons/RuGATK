//! Base counting for the mapped reads overlapping a locus.
#![allow(non_snake_case)]
use crate::{
    base_utils::simpleBaseToBaseIndex,
    pileup_element::{CigarIndexError, PileupElement, PileupReadBases},
};

/// Accumulate one non-deletion base using the pinned unsigned-byte GATK mapping.
pub fn countBase(counts: &mut [i32; 4], base: u8) {
    let index = simpleBaseToBaseIndex(base);
    if index != -1 {
        counts[index as usize] = counts[index as usize].wrapping_add(1);
    }
}

pub struct ReadPileup<'a, R: PileupReadBases + ?Sized> {
    elements: &'a [PileupElement<'a, R>],
}
impl<'a, R: PileupReadBases + ?Sized> ReadPileup<'a, R> {
    pub fn new(elements: &'a [PileupElement<'a, R>]) -> Self {
        Self { elements }
    }
    pub fn getBaseCounts(&self) -> Result<[i32; 4], CigarIndexError> {
        let mut counts = [0i32; 4];
        for pile in self.elements {
            if !pile.isDeletion() {
                countBase(&mut counts, pile.getBase()?);
            }
        }
        Ok(counts)
    }
}
impl<'a, R: PileupReadBases + ?Sized> ReadPileup<'a, R> {
    pub fn elements(&self) -> &'a [PileupElement<'a, R>] {
        self.elements
    }
    pub fn makeFilteredPileup(
        &self,
        mut filter: impl FnMut(&PileupElement<R>) -> Result<bool, CigarIndexError>,
    ) -> Result<Vec<PileupElement<'a, R>>, CigarIndexError> {
        let mut result = Vec::new();
        for pe in self.elements {
            if filter(pe)? {
                result.push(*pe);
            }
        }
        Ok(result)
    }
    pub fn getNumberOfElements(
        &self,
        mut filter: impl FnMut(&PileupElement<R>) -> Result<bool, CigarIndexError>,
    ) -> Result<i32, CigarIndexError> {
        let mut total = 0i32;
        for pe in self.elements {
            if filter(pe)? {
                total = total.wrapping_add(1);
            }
        }
        Ok(total)
    }
}

#[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
pub trait SampleRead: PileupReadBases {
    /// Resolved against the same reads header that supplied the locus.
    fn getSampleName(&self) -> Option<&str>;
    fn getName(&self) -> &str;
}

#[cfg(feature = "htsjdk-jni")]
impl SampleRead for crate::locus_iterator_by_state::LocusRead {
    fn getSampleName(&self) -> Option<&str> {
        self.getSampleName()
    }
    fn getName(&self) -> &str {
        self.getName()
    }
}

#[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
pub struct SamplePileup<'a, R: SampleRead + ?Sized> {
    pub name: &'a str,
    pub elements: std::borrow::Cow<'a, [PileupElement<'a, R>]>,
}

#[cfg(feature = "htsjdk-jni")]
impl<'a, R: SampleRead + ?Sized> ReadPileup<'a, R> {
    /// Preserve the first encounter order of unique names for Collectors.toSet,
    /// followed by the JDK HashMap iteration order used by splitBySample.
    pub fn splitBySample(
        &self,
        env: &mut jni::JNIEnv,
        unknownSampleName: Option<&'a str>,
    ) -> crate::reference_types::HtsResult<Vec<SamplePileup<'a, R>>> {
        use crate::{
            instance_method::invoke,
            reference_types::{Failure, HtsResult},
        };
        use jni::objects::{JObject, JObjectArray, JString};
        use std::{borrow::Cow, collections::HashMap};
        let mut indices = HashMap::new();
        let mut groups: Vec<(Option<&str>, Vec<_>)> = Vec::new();
        for pe in self.elements {
            let name = pe.getRead().getSampleName();
            let index = *indices.entry(name).or_insert_with(|| {
                groups.push((name, Vec::new()));
                groups.len() - 1
            });
            groups[index].1.push(*pe);
        }
        let missing = |pe: &PileupElement<R>| {
            Failure(2, format!("SAM/BAM/CRAM file (unknown) is malformed: Read {} is missing the read group (RG) tag, which is required by the GATK.  Please use http://gatkforums.broadinstitute.org/discussion/59/companion-utilities-replacereadgroups to fix this problem",pe.getRead().getName()))
        };
        if groups.len() == 1 {
            let (name, elements) = groups.pop().unwrap();
            let name = name
                .or(unknownSampleName)
                .ok_or_else(|| missing(&elements[0]))?;
            return Ok(vec![SamplePileup {
                name,
                elements: Cow::Owned(elements),
            }]);
        }
        env.with_local_frame(24, |env| -> HtsResult<_> {
            let set = env.new_object("java/util/HashSet", "()V", &[])?;
            let map = env.new_object("java/util/HashMap", "()V", &[])?;
            for (name, _) in &groups {
                let key = env.auto_local(match name {
                    Some(s) => JObject::from(env.new_string(s)?),
                    None => JObject::null(),
                });
                invoke!(env, &set, "add", "(Ljava/lang/Object;)Z", &[(&*key).into()])?;
            }
            let names = JObjectArray::from(
                invoke!(env, &set, "toArray", "()[Ljava/lang/Object;", &[])?.l()?,
            );
            for i in 0..groups.len() as i32 {
                env.with_local_frame(8, |env| -> HtsResult<()> {
                    let name = env.get_object_array_element(&names, i)?;
                    let key = if name.is_null() {
                        let idx = indices[&None];
                        let s = unknownSampleName.ok_or_else(|| missing(&groups[idx].1[0]))?;
                        JObject::from(env.new_string(s)?)
                    } else {
                        env.new_local_ref(&name)?
                    };
                    invoke!(
                        env,
                        &map,
                        "put",
                        "(Ljava/lang/Object;Ljava/lang/Object;)Ljava/lang/Object;",
                        &[(&key).into(), (&name).into()]
                    )?;
                    Ok(())
                })?;
            }
            let values = invoke!(env, &map, "values", "()Ljava/util/Collection;", &[])?.l()?;
            let order = JObjectArray::from(
                invoke!(env, &values, "toArray", "()[Ljava/lang/Object;", &[])?.l()?,
            );
            let mut result = Vec::new();
            for i in 0..env.get_array_length(&order)? {
                let object = env.get_object_array_element(&order, i)?;
                let key = env.auto_local(JString::from(object));
                let name: Option<String> = if key.is_null() {
                    None
                } else {
                    Some(env.get_string(&key)?.into())
                };
                let (name, els) = &mut groups[indices[&name.as_deref()]];
                result.push(SamplePileup {
                    name: name.or(unknownSampleName).unwrap(),
                    elements: Cow::Owned(std::mem::take(els)),
                });
            }
            Ok(result)
        })
    }
}

/// A single location from ReadPileup(Locatable, Iterable<GATKRead>).
/// It is deliberately not the LIBS traversal: it does not clip adaptors,
/// downsample, or drop reads with a deletion at the requested position.
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
pub(crate) mod variant {
    use crate::{
        cigar_utils::CigarElement, failure::HtsResult, pileup_element::PileupElement,
        queryname_sam::exception, variant_walker::native::user,
        variant_walker_base_native::internal,
    };
    use ruhtsjdk::htsjdk::samtools::SAMRecord;

    #[derive(Clone, Copy)]
    pub(crate) struct Element<'a> {
        pub bases: &'a [u8],
        pub qualities: &'a [u8],
        pub offset: usize,
        pub mapq: i32,
        pub isDeletion: bool,
        pub beforeInsertion: bool,
        pub beforeDeletion: bool,
        pub indelLength: usize,
    }

    impl<'a> Element<'a> {
        pub fn getQual(&self) -> HtsResult<i8> {
            if self.isDeletion {
                return Ok(16);
            }
            self.qualities
                .get(self.offset)
                .map(|q| *q as i8)
                .ok_or_else(|| {
                    exception(
                        "java.lang.ArrayIndexOutOfBoundsException",
                        format!(
                            "Index {} out of bounds for length {}",
                            self.offset,
                            self.qualities.len()
                        ),
                    )
                })
        }

        pub fn new(
            read: &'a SAMRecord,
            position: i32,
            cigar: &mut Vec<CigarElement>,
        ) -> HtsResult<Option<Self>> {
            let mut genome = read.getAlignmentStart();
            if genome > position
                || read.getReadFailsVendorQualityCheckFlag()
                || read.getDuplicateReadFlag()
            {
                return Ok(None);
            }
            let raw = read.getCigar().map_err(internal)?;
            cigar.clear();
            for op in raw {
                let operator = op.getOperator();
                cigar.push(CigarElement {
                    length: op.getLength(),
                    operator: operator.enumToCharacter(),
                    consumes_read_bases: operator.consumesReadBases(),
                    consumes_reference_bases: operator.consumesReferenceBases(),
                });
            }
            // AlignmentStateMachine tracks the preceding read offset on D/N.
            let mut offset = -1i32;
            for (idx, op) in cigar.iter().enumerate() {
                let next = genome.wrapping_add(if op.consumes_reference_bases {
                    op.length
                } else {
                    0
                });
                if op.operator == b'D' && offset < 0 {
                    return Err(user(format!("Read {} {}:{}-{} is malformed: read starts with deletion. Cigar: {raw}. Although the SAM spec technically permits such reads, this is often indicative of malformed files.",
                        read.getReadName().unwrap_or("*"),read.getReferenceName(),read.getAlignmentStart(),read.getAlignmentEnd().map_err(internal)?)));
                }
                if position < next {
                    let within = position - genome;
                    if op.consumes_read_bases {
                        offset = offset.wrapping_add(within + 1);
                    }
                    let bases = read.getReadBases().unwrap_or_default();
                    if offset == -1 || offset as usize == bases.len() {
                        return Err(exception(
                            "java.lang.IllegalStateException",
                            "Cannot make a pileup element from an edge alignment state",
                        ));
                    }
                    let p = PileupElement::new(cigar.as_slice(), offset, op, idx as i32, within);
                    let beforeInsertion = p.isBeforeInsertion().map_err(internal)?;
                    let beforeDeletion = p.isBeforeDeletionStart().map_err(internal)?;
                    let indelLength = if beforeDeletion {
                        p.getNextOnGenomeCigarElement()
                            .map_err(internal)?
                            .map_or(0, |e| e.length)
                    } else if beforeInsertion {
                        cigar[idx + 1].length
                    } else {
                        0
                    };
                    return Ok(Some(Self {
                        bases,
                        qualities: read.getBaseQualities().unwrap_or_default(),
                        offset: offset as usize,
                        mapq: read.getMappingQuality(),
                        isDeletion: p.isDeletion(),
                        beforeInsertion,
                        beforeDeletion,
                        indelLength: indelLength as usize,
                    }));
                }
                if op.consumes_read_bases {
                    offset = offset.wrapping_add(op.length);
                }
                genome = next;
            }
            Ok(None)
        }
    }
}

#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
impl<'a, R: SampleRead + ?Sized> ReadPileup<'a, R> {
    /// Collectors.toSet followed by HashMap.put. Rust's lookup table is used
    /// solely to group borrowed pileup elements. Both iterations over names
    /// use the JDK String bucket order, including a null read-group sample.
    pub fn splitBySample(
        &self,
        unknownSampleName: Option<&'a str>,
    ) -> crate::failure::HtsResult<Vec<SamplePileup<'a, R>>> {
        use crate::failure::Failure;
        use rupicard_jdk::java::{lang::j_str::JStr, util::hash_map::StringValueMap};
        use std::{borrow::Cow, collections::HashMap};

        let resolve = |sample: Option<&'a str>, pe: &PileupElement<R>| {
            sample.or(unknownSampleName).ok_or_else(|| {
                Failure(2, format!(
                    "SAM/BAM/CRAM file (unknown) is malformed: Read {} is missing the read group (RG) tag, which is required by the GATK.  Please use http://gatkforums.broadinstitute.org/discussion/59/companion-utilities-replacereadgroups to fix this problem",
                    pe.getRead().getName(),
                ))
            })
        };
        let Some(first) = self.elements.first() else {
            return Ok(Vec::new());
        };
        let first_name = first.getRead().getSampleName();
        let mut groups: Vec<(Option<&str>, Vec<_>)> = Vec::new();
        let mut indices = HashMap::new();
        for (n, pe) in self.elements.iter().enumerate().skip(1) {
            let name = pe.getRead().getSampleName();
            if groups.is_empty() {
                if name == first_name {
                    continue;
                }
                // Defer copying the initial run until a second sample appears.
                groups.push((first_name, self.elements[..n].to_vec()));
                indices.insert(first_name, 0);
            }
            let index = *indices.entry(name).or_insert_with(|| {
                groups.push((name, Vec::new()));
                groups.len() - 1
            });
            groups[index].1.push(*pe);
        }
        if groups.is_empty() {
            return Ok(vec![SamplePileup {
                name: resolve(first_name, first)?,
                elements: Cow::Borrowed(self.elements),
            }]);
        }

        let mut samples = StringValueMap::default();
        for (i, &(sample, _)) in groups.iter().enumerate() {
            samples.put(sample.map(JStr::from), i);
        }
        let mut pileups = StringValueMap::default();
        for &i in samples.values() {
            let name = resolve(groups[i].0, &groups[i].1[0])?;
            // A replacement for null can collide with a real sample name.
            // The last put wins, without concatenating the two read lists.
            pileups.put(Some(JStr::from(name)), (name, i));
        }
        Ok(pileups
            .values()
            .map(|&(name, i)| SamplePileup {
                name,
                elements: Cow::Owned(std::mem::take(&mut groups[i].1)),
            })
            .collect())
    }
}
