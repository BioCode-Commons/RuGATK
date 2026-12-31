//! Transcript projection used by the region-indexed annotation engine.
//! Arrays retain the original exon and leaf order while attaching features.
//! Coordinate lookup sorts exons only after their children are attached.
use super::{
    cds::GencodeGtfCDSFeature, exon::GencodeGtfExonFeature,
    selenocysteine::GencodeGtfSelenocysteineFeature, start::GencodeGtfStartCodonFeature,
    stop::GencodeGtfStopCodonFeature, utr::GencodeGtfUTRFeature, GencodeGtfFeature,
};
use crate::failure::HtsResult;

pub(crate) enum Leaf {
    Cds(GencodeGtfCDSFeature),
    Start(GencodeGtfStartCodonFeature),
    Stop(GencodeGtfStopCodonFeature),
    Utr(GencodeGtfUTRFeature),
    Selenocysteine(GencodeGtfSelenocysteineFeature),
}
impl Leaf {
    pub(crate) fn create(row: &GencodeGtfFeature) -> Self {
        match row.kind.as_str() {
            "cds" => Self::Cds(GencodeGtfCDSFeature::create(row)),
            "start_codon" => Self::Start(GencodeGtfStartCodonFeature::create(row)),
            "stop_codon" => Self::Stop(GencodeGtfStopCodonFeature::create(row)),
            "utr" => Self::Utr(GencodeGtfUTRFeature::create(row)),
            "selenocysteine" => Self::Selenocysteine(GencodeGtfSelenocysteineFeature::create(row)),
            _ => unreachable!("only leaf features enter the child list"),
        }
    }
    fn interval(&self) -> (i32, i32) {
        match self {
            Self::Cds(x) => x.interval,
            Self::Start(x) => x.interval,
            Self::Stop(x) => x.interval,
            Self::Utr(x) => x.interval,
            Self::Selenocysteine(x) => x.interval,
        }
    }
}

pub(crate) struct GencodeGtfTranscriptFeature {
    pub(crate) id: String,
    pub(crate) name: String,
    pub(crate) start: i32,
    pub(crate) end: i32,
    pub(crate) reverse: bool,
    pub(crate) exons: Vec<GencodeGtfExonFeature>,
    pub(crate) level: i32,
    pub(crate) coding: bool,
    pub(crate) length: i32,
    pub(crate) appris: usize,
    pub(crate) basic: bool,
    pub(crate) mane: bool,
    pub(crate) gene_coding: bool,
    pub(crate) lincrna: bool,
    utrs: Vec<GencodeGtfUTRFeature>,
    selenocysteines: Vec<GencodeGtfSelenocysteineFeature>,
    pub(crate) first_start_codon: Option<(i32, i32)>,
}

impl GencodeGtfTranscriptFeature {
    pub(crate) fn create(row: &GencodeGtfFeature, id: &str, appris: usize) -> Self {
        let attr = |name: &str| row.attrs.get(name).map(String::as_str).unwrap_or_default();
        Self {
            id: id.to_owned(),
            name: attr("gene_name").to_owned(),
            start: row.pos.getStart(),
            end: row.pos.getEnd(),
            reverse: row.reverse,
            exons: Vec::new(),
            level: attr("level").parse().unwrap_or(0),
            coding: attr("transcript_type") == "protein_coding",
            gene_coding: attr("gene_type") == "protein_coding",
            lincrna: matches!(attr("gene_type"), "lincRNA" | "macro_lncRNA"),
            length: 0,
            appris,
            basic: row.hasBasicTag,
            mane: row.line.contains("tag \"MANE_Select\"")
                || row.line.contains("tag \"MANE_Plus_Clinical\""),
            utrs: Vec::new(),
            selenocysteines: Vec::new(),
            first_start_codon: None,
        }
    }
    pub(crate) fn addExon(&mut self, row: &GencodeGtfFeature, number: usize) {
        let exon = GencodeGtfExonFeature::create(row, number);
        self.length += exon.end - exon.start + 1;
        self.exons.push(exon);
    }
    pub(crate) fn getExons(&self) -> &[GencodeGtfExonFeature] {
        &self.exons
    }
    fn addUtr(&mut self, utr: GencodeGtfUTRFeature) {
        self.utrs.push(utr);
    }
    fn addSelenocysteine(&mut self, sec: GencodeGtfSelenocysteineFeature) {
        self.selenocysteines.push(sec);
    }
    pub(crate) fn getUtrs(&self) -> impl DoubleEndedIterator<Item = &(i32, i32)> {
        self.utrs.iter().map(|utr| &utr.interval)
    }
    pub(crate) fn cds(&self) -> impl Iterator<Item = &(i32, i32)> {
        self.getExons()
            .iter()
            .filter_map(|e| e.getCds().map(|f| &f.interval))
    }
    pub(crate) fn start_codons(&self) -> impl Iterator<Item = &(i32, i32)> {
        self.getExons()
            .iter()
            .filter_map(|e| e.getStartCodon().map(|f| &f.interval))
    }
    pub(crate) fn stop_codons(&self) -> impl Iterator<Item = &(i32, i32)> {
        self.getExons()
            .iter()
            .filter_map(|e| e.getStopCodon().map(|f| &f.interval))
    }

    pub(crate) fn attach(&mut self, leaves: &mut Vec<Leaf>) -> HtsResult<()> {
        // Match AbstractGtfCodec: the first containing exon owns the leaf.
        // Unmatched leaves are discarded rather than transferred to the next transcript.
        for exon in 0..self.exons.len() {
            let (begin, end) = (self.exons[exon].start, self.exons[exon].end);
            for item in leaves.extract_if(.., |v| {
                let (lo, hi) = v.interval();
                begin <= lo && hi <= end
            }) {
                match item {
                    Leaf::Cds(value) => self.exons[exon].setCds(value)?,
                    Leaf::Start(value) => {
                        self.first_start_codon.get_or_insert(value.interval);
                        self.exons[exon].setStartCodon(value)?;
                    }
                    Leaf::Stop(value) => self.exons[exon].setStopCodon(value)?,
                    Leaf::Utr(value) => self.addUtr(value),
                    Leaf::Selenocysteine(value) => self.addSelenocysteine(value),
                }
            }
        }
        leaves.clear();
        self.exons.sort_by_key(|e| e.start);
        Ok(())
    }
}
