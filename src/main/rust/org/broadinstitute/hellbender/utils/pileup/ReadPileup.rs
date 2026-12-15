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

#[cfg(feature = "htsjdk-jni")]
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

#[cfg(feature = "htsjdk-jni")]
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
