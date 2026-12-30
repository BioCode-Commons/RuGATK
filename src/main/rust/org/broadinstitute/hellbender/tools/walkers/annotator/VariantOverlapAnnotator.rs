//! DB and named comparison INFO flags shared by variant and read-backed callers.
use crate::{
    failure::HtsResult,
    feature_data_source_native::variant_track::FeatureDataSource,
    gatk_variant_context_utils_native::splitVariantContextToBiallelics,
    genotype_assignment_method::GenotypeAssignmentMethod,
    queryname_sam::exception,
    variant_walker::native::user,
    variant_walker_base_native::{internal, featureTagName, DEFAULT_DRIVING_VARIANTS_LOOKAHEAD_BASES},
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    variant::{
        variantcontext::{VariantContext as VC, VariantContextBuilder as Builder},
        vcf::{VCFMetadataLine as Line, VCFHeaderLineType, VCFInfoHeaderLine, VCFReader, VCFStandardHeaderLines},
    },
};
use rupicard_barclay::argparser::{command_line_argument_parser::ParsedArguments, tagged_argument_parser::ParsedArgument};

use crate::haplotype_event_native::EventKey as Event;

pub(crate) struct VariantOverlapAnnotator {
    tracks: Vec<(String, FeatureDataSource)>,
    target: Vec<Event>,
    source: Vec<Event>,
    matches: Vec<usize>,
    rsID: String,
    queryLookahead: i32,
}

const DB: &str = "DB";
const COMP: &str = "comparison";

impl VariantOverlapAnnotator {
    pub(crate) fn tracks(args: &ParsedArguments) -> HtsResult<Vec<FeatureDataSource>> {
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
        if args.get("dbsnp").is_some_and(|raw| raw != "null" || args.tags("dbsnp").first().is_some_and(Option::is_some)) {
            names.push(DB.to_owned());
        }
        if names.len() != inputs.len() {
            return Err(internal("Incorrect number of comparison VCF tracks"));
        }
        Ok(Self { tracks: names.into_iter().zip(inputs).collect(), target: Vec::new(), source: Vec::new(), matches: Vec::new(), rsID: String::new(), queryLookahead: DEFAULT_DRIVING_VARIANTS_LOOKAHEAD_BASES })
    }

    pub(crate) fn withQueryLookahead(mut self, bases: i32) -> Self {
        self.queryLookahead = bases;
        self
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

    pub(crate) fn annotateOverlaps(&mut self, vc: VC) -> HtsResult<VC> {
        if self.tracks.is_empty() { return Ok(vc); }
        Self::splitVariantContextToEvents(&vc, &mut self.target)?;
        // Reuse the DB lookup for annotateRsID and the DB overlap flag.
        // No ID change can affect matching, which only uses start and alleles.
        self.matches.clear();
        self.rsID.clear();
        let count = self.tracks.len();
        let db = self.tracks.last().is_some_and(|(key, _)| key == DB);
        for index in db.then_some(count - 1).into_iter().chain(0..count - usize::from(db)) {
            let (key, track) = &mut self.tracks[index];
            let mut matches = false;
            for other in track.getValues(vc.getContig(), vc.getStart(), vc.getEnd(), self.queryLookahead)? {
                if other.getStart() != vc.getStart() || other.isFiltered() { continue; }
                Self::splitVariantContextToEvents(other, &mut self.source)?;
                if self.source.iter().any(|candidate| self.target.contains(candidate)) {
                    if key == DB {
                        if matches { self.rsID.push(';'); }
                        self.rsID.push_str(other.getID());
                    }
                    matches = true;
                }
            }
            if matches { self.matches.push(index); }
        }
        if self.matches.is_empty() { return Ok(vc); }
        let newID = if db && self.matches.first() == Some(&(count - 1)) {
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

    pub(crate) fn close(&mut self) -> HtsResult<()> {
        for (_, track) in &mut self.tracks { track.reader.close().map_err(user)?; }
        Ok(())
    }
}
