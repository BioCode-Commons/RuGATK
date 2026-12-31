//! PedigreeAnnotation for local INFO annotations in VariantAnnotator.
#![allow(non_snake_case)]
use crate::{
    command_line_program_native::warnEnabled,
    failure::HtsResult,
    sample_db::{SampleDB, Trio},
    variant_walker_base_native::internal,
};
use ruhtsjdk::htsjdk::variant::variantcontext::{Genotype, VariantContext};

pub(crate) struct PedigreeAnnotation {
    pedigreeFile: Option<String>,
    trios: Option<Vec<Trio>>,
}

impl PedigreeAnnotation {
    /// getFounderGenotypes passes new HashSet<>(founderIds) to HTSJDK.
    /// Resolve that iteration order once per immutable command-line list.
    /// Summation over PLs must not depend on the Rust hash seed or on the
    /// order of arguments in a VCF header.
    pub(crate) fn orderedFounderIds(names: &[String]) -> HtsResult<Vec<String>> {
        use rupicard_jdk::java::util::hash_set::HashSet;
        if names.is_empty() { return Ok(Vec::new()); }
        let unsupported = || crate::failure::Failure(69,
            "Unsupported Java hash set tree for founder IDs".into());
        let set = HashSet::fromCollection(names.iter().cloned()).map_err(|_| unsupported())?;
        let ordered = set.iter().map_err(|_| unsupported())?.cloned().collect();
        Ok(ordered)
    }

    pub(crate) fn initializeSampleDBAndSetFounders(&self, ids: &mut Vec<String>) -> HtsResult<()> {
        let db = SampleDB::createSampleDBFromPedigree(self.pedigreeFile.as_deref())?;
        ids.extend(db.getFounderIds().map(str::to_owned));
        *ids = Self::orderedFounderIds(ids)?;
        Ok(())
    }

    pub fn new(pedigreeFile: Option<&str>) -> Self {
        Self { pedigreeFile: pedigreeFile.map(str::to_owned), trios: None }
    }

    pub fn validateArgumentsWhenPedigreeRequired(&self, name: &str, founders: bool) {
        if !warnEnabled() { return; }
        let message = match (self.pedigreeFile.as_deref(), founders) {
            (None, true) => "PossibleDenovo annotation will not be calculated, must provide a valid PED file (-ped). Founder-id arguments cannot be used for this annotation",
            (None, false) => "PossibleDenovo Annotation will not be calculated, must provide a valid PED file (-ped) from the command line.",
            (Some(_), true) => "PossibleDenovo annotation does not take founder-id arguments, trio information will be extracted only from the provided PED file",
            _ => return,
        };
        eprintln!("WARN  {name} - {message}");
    }

    pub fn getTrios(&mut self, singletons: bool) -> HtsResult<&[Trio]> {
        if self.trios.is_none() {
            let db = SampleDB::createSampleDBFromPedigree(self.pedigreeFile.as_deref())?;
            let trios = db.getTrios()?;
            if singletons && warnEnabled() {
                if trios.is_empty() {
                    eprintln!("WARN  TransmittedSingleton - Submitted pedigree has no trios. TransmittedSingleton annotation will not be calculated.");
                } else if db.getFamilies(None).into_values().any(|family| {
                    family.into_iter().filter(|child| db.getParents(child).is_some()).nth(1).is_some()
                }) {
                    // Like the original, only issue a warning. Do not discard children.
                    eprintln!("WARN  TransmittedSingleton - Submitted pedigree has non-trio families. TransmittedSingleton annotation is only valid for trios. Non-trio families (such as quads) will be ignored.");
                }
            }
            self.trios = Some(trios);
        }
        Ok(self.trios.as_deref().unwrap_or_default())
    }
}

pub(crate) fn contextHasTrioGQs<'a>(
    vc: &'a VariantContext,
    trio: &Trio,
) -> HtsResult<Option<[&'a Genotype; 3]>> {
    let lookup = |name: &str| -> HtsResult<Option<&'a Genotype>> {
        if name.is_empty() { return Ok(None); }
        Ok(vc.getGenotype(name).map_err(internal)?.filter(|g| g.hasGQ()).map(|g| g.as_ref()))
    };
    let Some(mom) = lookup(trio.getMaternalID())? else { return Ok(None) };
    let Some(dad) = lookup(trio.getPaternalID())? else { return Ok(None) };
    let Some(child) = lookup(trio.getChildID())? else { return Ok(None) };
    Ok(Some([mom, dad, child]))
}
