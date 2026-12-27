//! Assembly events ordered by their one-based start on one contig.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    haplotype_event_native::{argument, Event},
};
use ruhtsjdk::htsjdk::variant::variantcontext::Allele;
use std::collections::{btree_map::Entry, BTreeMap, BTreeSet};

#[derive(Default)]
pub struct EventMap {
    events: BTreeMap<i32, Event>,
}
impl EventMap {
    pub fn of(events: impl IntoIterator<Item = Event>) -> HtsResult<Self> {
        let mut map = Self::default();
        for event in events {
            map.addEvent(event)?;
        }
        Ok(map)
    }
    fn addEvent(&mut self, event: Event) -> HtsResult<()> {
        match self.events.entry(event.getStart()) {
            Entry::Vacant(slot) => {
                slot.insert(event);
            }
            Entry::Occupied(mut slot) => {
                let compound = Self::makeCompoundEvents(slot.get(), &event)?;
                slot.insert(compound);
            }
        }
        Ok(())
    }

    pub fn makeCompoundEvents(e1: &Event, e2: &Event) -> HtsResult<Event> {
        if e1.getStart() != e2.getStart() {
            return Err(argument("e1 and e2 must have the same start"));
        }
        if e1.isSNP() || e2.isSNP() {
            if e1.isSNP() && e2.isSNP() {
                return Err(argument("Trying to put two overlapping SNPs in one EventMap.  This could be a CIGAR bug."));
            }
            let (snp, indel) = if e1.isSNP() { (e1, e2) } else { (e2, e1) };
            if snp.refAllele() == indel.refAllele() {
                let mut bases = snp.altAllele().getDisplayBases().to_vec();
                bases.extend_from_slice(&indel.altAllele().getDisplayBases()[1..]);
                let alt = Allele::create(&bases, false)
                    .map_err(|e| Failure(3, format!("{}: {e}", e.className())))?;
                return Event::new(snp.getContig(), snp.getStart(), snp.refAllele(), &alt);
            }
            return Event::new(
                snp.getContig(),
                snp.getStart(),
                indel.refAllele(),
                snp.altAllele(),
            );
        }
        let (insertion, deletion) = if e1.isSimpleInsertion() && e2.isSimpleDeletion() {
            (e1, e2)
        } else if e2.isSimpleInsertion() && e1.isSimpleDeletion() {
            (e2, e1)
        } else {
            return Err(argument(
                "Can only merge single insertion with deletion (or vice versa)",
            ));
        };
        Event::new(
            e1.getContig(),
            e1.getStart(),
            deletion.refAllele(),
            insertion.altAllele(),
        )
    }

    pub fn getStartPositions(&self) -> impl Iterator<Item = i32> + '_ {
        self.events.keys().copied()
    }
    pub fn getEvents(&self) -> impl ExactSizeIterator<Item = &Event> {
        self.events.values()
    }
    pub fn getNumberOfEvents(&self) -> usize {
        self.events.len()
    }

    pub fn getEventStartPositions<'a>(
        maps: impl IntoIterator<Item = &'a EventMap>,
    ) -> BTreeSet<i32> {
        maps.into_iter()
            .flat_map(EventMap::getStartPositions)
            .collect()
    }

    pub fn getOverlappingEvents(&self, loc: i32) -> Vec<&Event> {
        let mut overlapping: Vec<_> = self
            .events
            .range(..=loc)
            .map(|(_, e)| e)
            .filter(|e| e.getEnd() >= loc)
            .collect();
        if overlapping.iter().any(|e| e.isSimpleInsertion()) {
            overlapping.retain(|e| !(e.isSimpleDeletion() && e.getEnd() == loc));
        }
        overlapping
    }
}

use crate::{
    assembly_based_caller_utils_native::EXT_COLLAPSED_TAG,
    base_utils::{isAllRegularBases, isRegularBase},
    cigar_utils::CigarElement,
    simple_interval::SimpleInterval,
};
use std::{cell::OnceCell, sync::Arc};

/// Borrow the same alignment fields used by EventMap.getEvents.
#[derive(Clone, Copy)]
pub struct HaplotypeAlignment<'a> {
    pub bases: &'a [u8],
    pub cigar: &'a [CigarElement],
    pub alignmentStartHapwrtRef: i32,
    pub collapsed: bool,
}

fn indexError(index: i32, length: usize) -> Failure {
    Failure(3,format!("java.lang.ArrayIndexOutOfBoundsException: Index {index} out of bounds for length {length}"))
}
fn anchor(seq: &[u8], n: i32) -> HtsResult<u8> {
    seq.get(n as usize)
        .copied()
        .ok_or_else(|| indexError(n, seq.len()))
}

/// A Java Arrays.copyOfRange tail is zero-filled. Any such tail rules out
/// an all-regular allele, so no allocation is needed for that case.
fn regularRange(seq: &[u8], start: i32, end: i32) -> HtsResult<Option<&[u8]>> {
    let n = end.wrapping_sub(start);
    if n < 0 {
        return Err(argument(&format!("{start} > {end}")));
    }
    if start < 0 {
        return Err(Failure(3,format!("java.lang.ArrayIndexOutOfBoundsException: arraycopy: source index {start} out of bounds for byte[{}]",seq.len())));
    }
    if start as usize > seq.len() {
        return Err(Failure(
            3,
            format!(
                "java.lang.ArrayIndexOutOfBoundsException: arraycopy: length {} is negative",
                seq.len() as i64 - i64::from(start)
            ),
        ));
    }
    Ok(seq
        .get(start as usize..end as usize)
        .filter(|b| isAllRegularBases(b)))
}

impl EventMap {
    pub fn fromHaplotype(
        haplotype: HaplotypeAlignment<'_>,
        reference: &[u8],
        refLoc: &SimpleInterval,
        maxMnpDistance: i32,
    ) -> HtsResult<Self> {
        Self::of(Self::extractEvents(
            haplotype,
            reference,
            refLoc,
            maxMnpDistance,
        )?)
    }
    pub fn extractEvents(
        haplotype: HaplotypeAlignment<'_>,
        reference: &[u8],
        refLoc: &SimpleInterval,
        maxMnpDistance: i32,
    ) -> HtsResult<Vec<Event>> {
        if maxMnpDistance < 0 {
            return Err(argument("maxMnpDistance may not be negative."));
        }
        let mut refPos = haplotype.alignmentStartHapwrtRef;
        let mut proposed = Vec::new();
        if refPos < 0 {
            return Ok(proposed);
        }
        let name = OnceCell::<Arc<str>>::new();
        let event = |offset: i32, r: &[u8], a: &[u8]| {
            let contig = name.get_or_init(|| refLoc.getContig().into()).clone();
            let make = |b: &[u8], isRef| {
                Allele::create(b, isRef).map_err(|e| Failure(3, format!("{}: {e}", e.className())))
            };
            Event::new(
                contig,
                refLoc.getStart().wrapping_add(offset),
                &make(r, true)?,
                &make(a, false)?,
            )
        };
        let alignment = haplotype.bases;
        let mut alignmentPos = 0i32;
        for (index, element) in haplotype.cigar.iter().enumerate() {
            let n = element.length;
            if n < 0 {
                return Err(argument("Cigar element length must be >= 0"));
            }
            let rb = refPos.wrapping_add(n);
            let ab = alignmentPos.wrapping_add(n);
            match element.operator{
               b'I'=>{
                   if refPos>0&&index>0&&index+1<haplotype.cigar.len(){
                       let pad=anchor(reference,refPos-1)?;
                       if let Some(ins)=regularRange(alignment,alignmentPos,ab)?{
                           if isRegularBase(pad){
                               let mut alternate=Vec::with_capacity(ins.len()+1);
                               alternate.push(pad);
                               alternate.extend_from_slice(ins);
                               proposed.push(event(refPos-1,&[pad],&alternate)?);
                           }
                       }
                   }
                   alignmentPos=ab;
               }
               b'S'=>alignmentPos=ab,
               b'D'=>{
                   if refPos>0{
                       let deletion=regularRange(reference,refPos-1,rb)?;
                       let pad=anchor(reference,refPos-1)?;
                       if let Some(del)=deletion{
                           proposed.push(event(refPos-1,del,&[pad])?);
                       }
                   }
                   refPos=rb;
               }
               b'M'|b'='|b'X'=>{
                   if n==0{continue;}
                   let r=reference.get(refPos as usize..rb as usize);
                   let a=alignment.get(alignmentPos as usize..ab as usize);
                   let (Some(r),Some(a))=(r,a) else{
                       // Java examines reference first at every offset.
                       let available=|offset:i32,len:usize|if offset<0{0}else{len.saturating_sub(offset as usize)};
                       let nr=available(refPos,reference.len());
                       let na=available(alignmentPos,alignment.len());
                       return Err(if nr<=na{
                           indexError(refPos.wrapping_add(nr as i32),reference.len())
                       }else{
                           indexError(alignmentPos.wrapping_add(na as i32),alignment.len())
                       });
                   };
                   let mut mismatches=(0..r.len()).filter(|&i|r[i]!=a[i]&&isRegularBase(r[i])&&isRegularBase(a[i])).peekable();
                   while let Some(first)=mismatches.next(){
                       let mut last=first;
                       while let Some(next)=mismatches.next_if(|&i|i-last<=maxMnpDistance as usize){last=next;}
                       let mut change=event(refPos.wrapping_add(first as i32),&r[first..=last],&a[first..=last])?;
                       if haplotype.collapsed{change.setVariantAttribute(EXT_COLLAPSED_TAG.into(),"1".into());}
                       proposed.push(change);
                   }
                   refPos=rb;
                   alignmentPos=ab;
               }
               op=>return Err(Failure(3,format!("org.broadinstitute.hellbender.exceptions.GATKException: Unsupported cigar operator created during SW alignment: {}",op as char))),
           }
        }
        Ok(proposed)
    }
}
