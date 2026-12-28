//! DB and named comparison INFO flags for VariantAnnotator.
use super::{internal, user, Builder, HtsResult, Line, ParsedArguments, VC};
use crate::{
    feature_data_source_native::variant_track::FeatureDataSource,
    gatk_variant_context_utils_native::splitVariantContextToBiallelics,
    genotype_assignment_method::GenotypeAssignmentMethod,
    queryname_sam::exception,
    simple_interval::SimpleInterval,
    variant_walker_base_native::{featureTagName, DEFAULT_DRIVING_VARIANTS_LOOKAHEAD_BASES},
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    variant::vcf::{VCFHeaderLineType, VCFInfoHeaderLine, VCFReader, VCFStandardHeaderLines},
};
use rupicard_barclay::argparser::tagged_argument_parser::ParsedArgument;

use crate::haplotype_event_native::EventKey as Event;

pub(crate) struct VariantOverlapAnnotator<S = FeatureDataSource> {
    tracks: Vec<(String, S)>,
    dbIndex: Option<usize>,
    target: Vec<Event>,
    source: Vec<Event>,
    matches: Vec<usize>,
    rsID: String,
}

const DB: &str = "DB";
const COMP: &str = "comparison";

impl VariantOverlapAnnotator {
    pub(super) fn tracks(args: &ParsedArguments) -> HtsResult<Vec<FeatureDataSource>> {
        let mut inputs = Vec::new();
        for (raw, tag) in args.values(COMP).iter().zip(args.tags(COMP)) {
            inputs.push(FeatureDataSource::new(raw, tag.as_deref().map(featureTagName))?);
        }
        Ok(inputs)
    }

    pub(crate) fn new(args: &ParsedArguments, inputs: Vec<FeatureDataSource>) -> HtsResult<Self> {
        let mut names = Vec::new();
        for (raw, tag) in args.values(COMP).iter().zip(args.tags(COMP)) {
            let name = if let Some(t) = tag {
                ParsedArgument::of(COMP, t).map_err(user)?.name
            } else {
                let hts = HtsPath::new(raw).map_err(user)?;
                let path = hts.toPath().map_err(user)?;
                std::path::absolute(&path).map_err(user)?.to_string_lossy().into_owned()
            };
            if name == DB {
                return Err(exception("org.broadinstitute.hellbender.exceptions.GATKException",
                    "The map of overlaps must not contain DB"));
            }
            names.push(name);
        }
        if args.has("dbsnp") { names.push(DB.to_owned()); }
        if names.len() != inputs.len() {
            return Err(internal("Incorrect number of comparison VCF tracks"));
        }
        Ok(Self::fromTracks(names.into_iter().zip(inputs).collect()))
    }

    pub(crate) fn annotateOverlaps(&mut self, vc: VC) -> HtsResult<VC> {
        self.annotateWithSources(vc, None, None, |track| Some(track))
    }

    pub(crate) fn close(&mut self) -> HtsResult<()> {
        for (_, track) in &mut self.tracks { track.reader.close().map_err(user)?; }
        Ok(())
    }
}

// In HaplotypeCaller a missing reader denotes the population callset.
// Its cached records have already been borrowed for this padded region.
// Ordinary variant walkers always own all readers and keep their old type.
impl VariantOverlapAnnotator<Option<FeatureDataSource>> {
    pub(crate) fn sources(&self) -> impl Iterator<Item = &FeatureDataSource> {
        self.tracks.iter().filter_map(|(_, track)| track.as_ref())
    }

    pub(crate) fn annotateInContext(
        &mut self, vc: VC, span: &SimpleInterval, lookahead: i32, priors: Option<&[&VC]>,
    ) -> HtsResult<VC> {
        self.annotateWithSources(vc, Some((span, lookahead)), priors, Option::as_mut)
    }

    pub(crate) fn close(&mut self) -> HtsResult<()> {
        for track in self.tracks.iter_mut().filter_map(|(_, track)| track.as_mut()) {
            track.reader.close().map_err(user)?;
        }
        Ok(())
    }
}

impl<S> VariantOverlapAnnotator<S> {
    pub(crate) fn fromTracks(tracks: Vec<(String, S)>) -> Self {
        let dbIndex = tracks.iter().position(|(name, _)| name == DB);
        Self {
            tracks, dbIndex, target: Vec::new(), source: Vec::new(),
            matches: Vec::new(), rsID: String::new(),
        }
    }

    /// A Spark assembly task has no backing FeatureManager. Preserve only
    /// the ordered names, excluding all reader state and cached variants.
    pub(crate) fn intoHeaderOnly(self) -> VariantOverlapAnnotator<()> {
        let tracks = self.tracks.into_iter().map(|(name, _)| (name, ())).collect();
        VariantOverlapAnnotator::fromTracks(tracks)
    }

    pub(crate) fn getOverlapNames(&self, lines: &mut Vec<Line>) -> HtsResult<()> {
        for (name, _) in &self.tracks {
            let line = if let Some(standard) = VCFStandardHeaderLines::getInfoLineWithPolicy(name, false)
                .map_err(internal)? {
                standard.clone()
            } else {
                VCFInfoHeaderLine::new(name, 0, VCFHeaderLineType::Flag, &format!("{name} Membership"))
                    .map_err(internal)?
            };
            lines.push(line.into());
        }
        Ok(())
    }

    /// Variant walkers query the variant span. AssemblyRegionWalker supplies
    /// a FeatureContext over the padded region, then selects the exact start.
    fn annotateWithSources(
        &mut self, vc: VC, context: Option<(&SimpleInterval, i32)>, priors: Option<&[&VC]>,
        reader: impl Fn(&mut S) -> Option<&mut FeatureDataSource>,
    ) -> HtsResult<VC> {
        if self.tracks.is_empty() { return Ok(vc); }
        let (contig, start, end, lookahead) = if let Some((span, lookahead)) = context {
            (span.getContig(), span.getStart(), span.getEnd(), lookahead)
        } else {
            Self::splitVariantContextToEvents(&vc, &mut self.target)?;
            (vc.getContig(), vc.getStart(), vc.getEnd(), DEFAULT_DRIVING_VARIANTS_LOOKAHEAD_BASES)
        };
        // Reuse the DB lookup for annotateRsID and the DB overlap flag.
        // No ID change can affect matching, which only uses start and alleles.
        self.matches.clear();
        self.rsID.clear();
        let db = self.dbIndex;
        let n = self.tracks.len();
        let before = 0..db.unwrap_or(n);
        let after = db.map_or(n, |i| i + 1)..n;
        for (ordinal, index) in db.into_iter().chain(before).chain(after).enumerate() {
            let values = reader(&mut self.tracks[index].1)
                .map(|track| track.getValues(contig, start, end, lookahead)).transpose()?;
            // In HC, a failed first lookup precedes any attempt to split
            // the called alleles. Reuse the resulting event list thereafter.
            if context.is_some() && ordinal == 0 {
                Self::splitVariantContextToEvents(&vc, &mut self.target)?;
            }
            // FeatureContext.getValues(input, start) filters the original
            // region query by the feature's start. There is no second query
            // for a shifted call, even if it lies outside the padded span.
            let mut matches = false;
            let mut inspect = |other: &VC| -> HtsResult<()> {
                if other.getStart() != vc.getStart() || other.isFiltered() { return Ok(()); }
                Self::splitVariantContextToEvents(other, &mut self.source)?;
                if self.source.iter().any(|candidate| self.target.contains(candidate)) {
                    if db == Some(index) {
                        if matches { self.rsID.push(';'); }
                        self.rsID.push_str(other.getID());
                    }
                    matches = true;
                }
                Ok(())
            };
            if let Some(values) = values {
                for other in values { inspect(other)?; }
            } else {
                // Identical FeatureInputs share a source, not a set of
                // records. Repeated matching IDs must stay in file order.
                let records = priors.ok_or_else(|| internal("Missing region population callset"))?;
                for &other in records { inspect(other)?; }
            }
            if matches { self.matches.push(index); }
        }
        if self.matches.is_empty() { return Ok(vc); }
        let newID = if self.matches.first().copied() == db {
            Self::annotateRsID(&vc, &self.rsID)
        } else { None };
        let mut builder = Builder::fromOwnedVariant(vc);
        if let Some(id) = &newID { builder.id(id.as_str()); }
        for &index in &self.matches {
            builder.attribute(self.tracks[index].0.as_str(), true);
        }
        builder.makeOwned().map_err(internal)
    }

    fn annotateRsID(vc: &VC, rsID: &str) -> Option<String> {
        if !vc.hasID() {
            Some(rsID.to_owned())
        } else if !vc.getID().contains(rsID) {
            Some(format!("{};{}", vc.getID(), rsID))
        } else { None }
    }

    fn splitVariantContextToEvents(vc: &VC, events: &mut Vec<Event>) -> HtsResult<()> {
        events.clear();
        if vc.isBiallelic() {
            events.push(Event::ofWithoutAttributes(vc)?);
        } else if vc.isVariant() {
            let split = splitVariantContextToBiallelics(
                vc.clone(), true, GenotypeAssignmentMethod::SET_TO_NO_CALL_NO_ANNOTATIONS, true,
            )?;
            for record in &split {
                events.push(Event::ofWithoutAttributes(record)?);
            }
        }
        Ok(())
    }
}
