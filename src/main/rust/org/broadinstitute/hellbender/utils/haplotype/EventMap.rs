//! Reference-coordinate event construction for ordinary assembled haplotypes.
#![allow(non_snake_case)]
use crate::{
    assembly_based_caller_utils::EXT_COLLAPSED_TAG,
    base_utils::{isAllRegularBases, isRegularBase},
    haplotype::Haplotype,
    haplotype_event::{invalid, same, Event},
    reference_types::{text, Failure, HtsResult},
    simple_interval::SimpleInterval,
};
use jni::JNIEnv;
use std::collections::{BTreeMap, BTreeSet};
use std::rc::Rc;
#[derive(Default)]
pub struct EventMap {
    events: BTreeMap<i32, Rc<Event>>,
}
fn range(seq: &[u8], start: usize, len: usize) -> HtsResult<&[u8]> {
    let end = start.saturating_add(len);
    seq.get(start..end).ok_or_else(|| {
        Failure(
            3,
            format!(
                "java.lang.ArrayIndexOutOfBoundsException: Index {} out of bounds for length {}",
                start.max(seq.len()),
                seq.len()
            ),
        )
    })
}
impl EventMap {
    pub fn new(env: &mut JNIEnv, events: impl IntoIterator<Item = Event>) -> HtsResult<Self> {
        let mut map = Self::default();
        for event in events {
            map.addEvent(env, event)?;
        }
        Ok(map)
    }
    pub fn fromHaplotype(
        env: &mut JNIEnv,
        haplotype: &Haplotype,
        reference: &[u8],
        refLoc: &SimpleInterval,
        maxMnpDistance: i32,
    ) -> HtsResult<Self> {
        if maxMnpDistance < 0 {
            return Err(invalid("maxMnpDistance may not be negative."));
        }
        let events =
            Self::extractEvents(env, haplotype, reference, refLoc, maxMnpDistance as usize)?;
        Self::new(env, events)
    }
    pub fn fromHaplotypeAtOwnLocation(
        env: &mut JNIEnv,
        haplotype: &Haplotype,
        reference: &[u8],
        maxMnpDistance: i32,
    ) -> HtsResult<Self> {
        let loc = haplotype
            .getGenomeLocation()
            .ok_or_else(|| Failure(3, "java.lang.NullPointerException".into()))?;
        Self::fromHaplotype(env, haplotype, reference, loc, maxMnpDistance)
    }
    fn extractEvents(
        env: &mut JNIEnv,
        haplotype: &Haplotype,
        reference: &[u8],
        refLoc: &SimpleInterval,
        distance: usize,
    ) -> HtsResult<Vec<Event>> {
        let mut proposed = Vec::new();
        let Ok(mut refPos) = usize::try_from(haplotype.getAlignmentStartHapwrtRef()) else {
            return Ok(proposed);
        };
        let cigar = haplotype
            .getCigar()
            .ok_or_else(|| Failure(3, "java.lang.NullPointerException".into()))?;
        let alignment = haplotype.getBases();
        let mut readPos = 0usize;
        let contig = refLoc.getContig();
        let pos = |offset: usize| refLoc.getStart().wrapping_add(offset as i32);
        for (index, element) in cigar.iter().enumerate() {
            let n = usize::try_from(element.length)
                .map_err(|_| invalid("Cigar element length must be >= 0"))?;
            match element.operator{
    b'I'=>{
     if refPos>0 && index>0 && index+1<cigar.len(){
      let anchor=range(reference,refPos-1,1)?;
      // Arrays.copyOfRange pads a short tail with zero, which is not a regular base.
      if let Some(ins)=alignment.get(readPos..readPos+n){
       if isRegularBase(anchor[0]) && isAllRegularBases(ins){
        let mut alt=Vec::with_capacity(n+1);
        alt.push(anchor[0]);alt.extend_from_slice(ins);
        proposed.push(Event::fromBases(env,contig,pos(refPos-1),anchor,&alt)?);
       }
      }else if readPos>alignment.len(){range(alignment,readPos,n)?;}
     }
     readPos+=n;
    }
    b'S'=>readPos+=n,
    b'D'=>{
     if refPos>0{
      let anchor=range(reference,refPos-1,1)?;
      if let Some(del)=reference.get(refPos-1..refPos+n){
       if isRegularBase(anchor[0]) && isAllRegularBases(del){
        proposed.push(Event::fromBases(env,contig,pos(refPos-1),del,anchor)?);
       }
      }
     }
     refPos+=n;
    }
    b'M'|b'='|b'X'=>{
     let r=range(reference,refPos,n)?;
     let a=range(alignment,readPos,n)?;
     // Mismatches are coalesced within this CIGAR element only. Distance
     // is measured from the last included mismatch, not the first one.
     let mut mismatches=(0..n).filter(|&i|r[i]!=a[i] && isRegularBase(r[i]) && isRegularBase(a[i])).peekable();
     while let Some(first)=mismatches.next(){
      let mut last=first;
      while let Some(next)=mismatches.next_if(|&i|i-last<=distance){last=next;}
      let mut event=Event::fromBases(env,contig,pos(refPos+first),&r[first..=last],&a[first..=last])?;
      if haplotype.isCollapsed(){event.setVariantAttribute(env,EXT_COLLAPSED_TAG,"1")?;}
      proposed.push(event);
     }
     refPos+=n;readPos+=n;
    }
    op=>return Err(Failure(3,format!("org.broadinstitute.hellbender.exceptions.GATKException: Unsupported cigar operator created during SW alignment: {}",op as char))),
   }
        }
        Ok(proposed)
    }

    fn addEvent(&mut self, env: &mut JNIEnv, event: Event) -> HtsResult<()> {
        use std::collections::btree_map::Entry;
        match self.events.entry(event.getStart()) {
            Entry::Vacant(slot) => {
                slot.insert(Rc::new(event));
            }
            Entry::Occupied(mut slot) => {
                let merged = Self::makeCompoundEvents(env, slot.get(), &event)?;
                slot.insert(Rc::new(merged));
            }
        }
        Ok(())
    }
    pub fn makeCompoundEvents(env: &mut JNIEnv, e1: &Event, e2: &Event) -> HtsResult<Event> {
        if e1.getStart() != e2.getStart() {
            return Err(invalid("e1 and e2 must have the same start"));
        }
        if e1.isSNP() || e2.isSNP() {
            if e1.isSNP() && e2.isSNP() {
                return Err(invalid("Trying to put two overlapping SNPs in one EventMap.  This could be a CIGAR bug."));
            }
            let (snp, indel) = if e1.isSNP() { (e1, e2) } else { (e2, e1) };
            if same(env, snp.refAllele(), indel.refAllele())? {
                return env.with_local_frame(10, |env| {
                    let mut bases = text(env, snp.altAllele(), "getDisplayString")?;
                    let insertion = text(env, indel.altAllele(), "getDisplayString")?;
                    bases.push_str(insertion.get(1..).ok_or_else(|| {
                        Failure(3, "java.lang.StringIndexOutOfBoundsException".into())
                    })?);
                    let s = env.new_string(bases)?;
                    let alt = env
                        .call_static_method(
                            "htsjdk/variant/variantcontext/Allele",
                            "create",
                            "(Ljava/lang/String;)Lhtsjdk/variant/variantcontext/Allele;",
                            &[(&s).into()],
                        )?
                        .l()?;
                    Event::new(env, snp.getContig(), snp.getStart(), snp.refAllele(), &alt)
                });
            }
            return Event::new(
                env,
                snp.getContig(),
                snp.getStart(),
                indel.refAllele(),
                snp.altAllele(),
            );
        }
        let (insertion, deletion) = if e1.isSimpleDeletion() && e2.isSimpleInsertion() {
            (e2, e1)
        } else if e1.isSimpleInsertion() && e2.isSimpleDeletion() {
            (e1, e2)
        } else {
            return Err(invalid(
                "Can only merge single insertion with deletion (or vice versa)",
            ));
        };
        Event::new(
            env,
            e1.getContig(),
            e1.getStart(),
            deletion.refAllele(),
            insertion.altAllele(),
        )
    }
    pub fn getStartPositions(&self) -> impl Iterator<Item = i32> + '_ {
        self.events.keys().copied()
    }
    pub fn getEvents(&self) -> impl Iterator<Item = &Event> {
        self.events.values().map(Rc::as_ref)
    }
    pub(crate) fn sharedEvents(&self) -> impl Iterator<Item = &Rc<Event>> {
        self.events.values()
    }
    pub fn getNumberOfEvents(&self) -> usize {
        self.events.len()
    }
    pub fn toString(&self, env: &mut JNIEnv) -> HtsResult<String> {
        use std::fmt::Write;
        let mut result = String::from("EventMap{");
        for event in self.getEvents() {
            env.with_local_frame(4, |env| -> HtsResult<()> {
                let r = text(env, event.refAllele(), "toString")?;
                let a = text(env, event.altAllele(), "toString")?;
                write!(
                    result,
                    "{}:{}-{} [{r}, {a}],",
                    event.getContig(),
                    event.getStart(),
                    event.getEnd()
                )
                .expect("writing to a String");
                Ok(())
            })?;
        }
        result.push('}');
        Ok(result)
    }
    /// This overload accepts the ordinary Haplotype class only.
    pub fn buildEventMapsForHaplotypes(
        env: &mut JNIEnv,
        haplotypes: impl IntoIterator<Item = impl std::ops::DerefMut<Target = Haplotype>>,
        reference: &[u8],
        refLoc: &SimpleInterval,
        debug: bool,
        maxMnpDistance: i32,
    ) -> HtsResult<()> {
        use crate::logging_utils::log;
        const OWNER: &str = "org.broadinstitute.hellbender.utils.haplotype.EventMap";
        if maxMnpDistance < 0 {
            return Err(invalid("maxMnpDistance may not be negative."));
        }
        if debug {
            log(env, OWNER, "info", "=== Best Haplotypes ===")?;
        }
        for mut h in haplotypes {
            let events = Self::fromHaplotype(env, &h, reference, refLoc, maxMnpDistance)?;
            h.setEventMap(Some(events));
            if debug {
                let sequence = h.toString(env)?;
                log(env, OWNER, "info", &sequence)?;
                let cigar = h.getCigar().map_or_else(
                    || "null".to_owned(),
                    |v| {
                        v.iter()
                            .map(|e| format!("{}{}", e.length, e.operator as char))
                            .collect::<String>()
                    },
                );
                log(env, OWNER, "info", &format!("> Cigar = {cigar}"))?;
                let map = h.getEventMap().expect("map just set").toString(env)?;
                log(env, OWNER, "info", &format!(">> Events = {map}"))?;
            }
        }
        Ok(())
    }
    pub fn getEventStartPositions(haplotypes: &[Haplotype]) -> HtsResult<BTreeSet<i32>> {
        Self::getEventStartPositionsFrom(haplotypes)
    }

    pub(crate) fn getEventStartPositionsFrom(
        haplotypes: impl IntoIterator<Item = impl std::ops::Deref<Target = Haplotype>>,
    ) -> HtsResult<BTreeSet<i32>> {
        let mut result = BTreeSet::new();
        for h in haplotypes {
            result.extend(
                h.getEventMap()
                    .ok_or_else(|| invalid("Haplotype event map has not been set"))?
                    .getStartPositions(),
            );
        }
        Ok(result)
    }
    pub fn getOverlappingEvents(&self, loc: i32) -> Vec<&Event> {
        let mut overlapping: Vec<_> = self
            .events
            .range(..=loc)
            .map(|(_, e)| e.as_ref())
            .filter(|e| e.getEnd() >= loc)
            .collect();
        if overlapping.iter().any(|e| e.isSimpleInsertion()) {
            overlapping.retain(|e| !(e.isSimpleDeletion() && e.getEnd() == loc));
        }
        overlapping
    }
}
