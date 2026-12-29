//! COSMIC annotations for human variants in a local Funcotator release.
use super::{
    exception,
    table::{Format, TableFuncotation},
    unsupported, user, GencodeFuncotation, HtsResult, VC,
};
use rupicard_jdk::java::io::file::path_uri;
use std::{
    collections::{BTreeMap, HashMap, HashSet},
    fmt::Write,
    io,
    path::PathBuf,
};

#[path = "CosmicFuncotationFactory/sqlite.rs"]
mod sqlite;

const FIELD: &str = "Cosmic_overlapping_mutations";
const NAME: &str = "Cosmic";

pub(in crate::funcotate_segments) struct Config {
    pub file: PathBuf,
    pub version: String,
}

#[derive(Clone, Copy)]
struct Span {
    start: i32,
    end: i32,
}

impl Span {
    fn new(start: i32, end: i32) -> Option<Self> {
        (start > 0 && start <= end).then_some(Self { start, end })
    }

    fn overlaps(self, other: Self) -> bool {
        self.start <= other.end && other.start <= self.end
    }
}

fn digits(s: &str) -> bool {
    !s.is_empty() && s.as_bytes().iter().all(u8::is_ascii_digit)
}

// The genome expression accepts only decimal contigs. In particular, the
// optional-looking "chr" prefix is added AFTER the match by the Java code.
fn getGenomePositionFromResults(raw: &str) -> io::Result<Option<(&str, Span)>> {
    let Some((chromosome, range)) = raw.split_once(':') else { return Ok(None); };
    let Some((start, end)) = range.split_once('-') else { return Ok(None); };
    if !digits(chromosome) || !digits(start) || !digits(end) { return Ok(None); }
    let parse = |s: &str| s.parse::<i32>().map_err(|_| {
        io::Error::new(io::ErrorKind::InvalidData, "COSMIC position outside Java int range")
    });
    let span = Span::new(parse(start)?, parse(end)?);
    if span.is_none() {
        eprintln!("WARN  CosmicFuncotationFactory - Warning - unable to parse genome position string due to invalid position information.  Ignoring potential COSMIC match with genome position: {raw}");
    }
    Ok(span.map(|interval| (chromosome, interval)))
}

fn stripAminoAcid(s: &str) -> Option<&str> {
    s.as_bytes().first().filter(|b| b.is_ascii_uppercase()).map(|_| &s[1..])
}

fn decimalPrefix(s: &str) -> (&str, &str) {
    let count = s.bytes().take_while(u8::is_ascii_digit).count();
    s.split_at(count)
}

fn parseProteinString(raw: &str) -> Option<Span> {
    let s = raw.strip_prefix("p.").or_else(|| raw.strip_prefix("P."))?;
    let s = stripAminoAcid(s.strip_prefix('(').unwrap_or(s))?;
    let (left, s) = decimalPrefix(s);
    if left.is_empty() || s.contains(['\r', '\n', '\u{85}', '\u{2028}', '\u{2029}']) {
        return None;
    }
    let s = s.strip_prefix(')').unwrap_or(s);
    let s = stripAminoAcid(s).unwrap_or(s);
    let s = s.strip_prefix('_').unwrap_or(s);
    let (right, _) = decimalPrefix(stripAminoAcid(s).unwrap_or(s));
    let range = left.parse::<i32>().ok().and_then(|first| {
        let last = if right.is_empty() { first } else { right.parse().ok()? };
        Span::new(first, last)
    });
    if range.is_none() {
        eprintln!("WARN  CosmicFuncotationFactory - Warning - unable to parse protein string due to invalid position information.  Ignoring potential COSMIC match with protein sequence: {raw}");
    }
    range
}

struct Probe {
    transcript: usize,
    order: usize,
    protein: Option<Span>,
}

#[derive(Default)]
struct Counts {
    // The SQL scan is shared across transcripts at the same locus. Retain
    // LinkedHashMap order from the original outer GENCODE, inner row loop.
    byChange: HashMap<String, (i32, (usize, usize))>,
}

impl Counts {
    fn updateProteinChangeCountMap(&mut self, change: &str, order: (usize, usize)) {
        if change.is_empty() { return; }
        if let Some((count, first)) = self.byChange.get_mut(change) {
            *count = count.wrapping_add(1);
            *first = order.min(*first);
        } else {
            self.byChange.insert(change.to_owned(), (1, order));
        }
    }

    fn render(self) -> String {
        let mut entries: Vec<_> = self.byChange.into_iter().collect();
        entries.sort_unstable_by_key(|(_, (_, first))| *first);
        let mut result = String::new();
        for (change, (count, _)) in entries {
            if !result.is_empty() { result.push('|'); }
            let _ = write!(result, "{change}({count})");
        }
        result
    }
}

pub(in crate::funcotate_segments) struct CosmicFuncotationFactory {
    info: String,
    supportedFields: [String; 1],
    dbConnection: sqlite::Database,
    format: Format,
    overrides: BTreeMap<String, String>,
    excluded: bool,
    transcriptIds: HashMap<String, usize>,
    genes: Vec<(String, Vec<Probe>)>,
    annotations: Vec<TableFuncotation>,
    ordinal: usize,
}

impl CosmicFuncotationFactory {
    pub(super) fn new(
        config: Config,
        overrides: &BTreeMap<String, String>,
        exclude: &HashSet<&str>,
        format: Format,
    ) -> HtsResult<Self> {
        let dbConnection = sqlite::Database::open(&config.file).map_err(|e| {
            if e.kind() == io::ErrorKind::Unsupported {
                unsupported("expected a static UTF-8 Cosmic.db with a GeneIndex on Gene name")
            } else {
                let path = path_uri(&config.file)
                    .unwrap_or_else(|_| config.file.display().to_string());
                user(format!("Unable to open SQLite DB for COSMIC at: {path}"))
            }
        })?;
        Ok(Self {
            info: format!("{NAME} {}", config.version),
            supportedFields: [FIELD.to_string()],
            dbConnection,
            format,
            overrides: overrides.get(FIELD).map(|s| (FIELD.to_owned(), s.clone()))
                .into_iter().collect(),
            excluded: exclude.contains(FIELD),
            transcriptIds: HashMap::new(),
            genes: Vec::new(),
            annotations: Vec::new(),
            ordinal: 0,
        })
    }

    pub(super) fn getInfoString(&self) -> &str { &self.info }
    pub(super) fn getSupportedFuncotationFields(&self) -> &[String] { &self.supportedFields }

    pub(super) fn beginVariant(&mut self) {
        self.genes.clear();
        self.transcriptIds.clear();
        self.annotations.clear();
        self.ordinal = 0;
    }

    pub(in crate::funcotate_segments) fn addGencode(&mut self, row: &GencodeFuncotation<'_>) {
        let id = row.id();
        let transcript = self.transcriptIds.get(id).copied().unwrap_or_else(|| {
            let index = self.transcriptIds.len();
            self.transcriptIds.insert(id.to_owned(), index);
            index
        });
        let gene = row.gene();
        let index = self.genes.iter().position(|(symbol, _)| symbol == gene).unwrap_or_else(|| {
            self.genes.push((gene.to_owned(), Vec::new()));
            self.genes.len() - 1
        });
        self.genes[index].1.push(Probe {
            transcript,
            order: self.ordinal,
            protein: row.protein.as_deref().and_then(parseProteinString),
        });
        self.ordinal += 1;
    }

    pub(in crate::funcotate_segments) fn createFuncotationsOnVariant(
        &mut self, variant: &VC,
    ) -> HtsResult<()> {
        let chromosome = variant.getContig().strip_prefix("chr");
        let genomic = Span { start: variant.getStart(), end: variant.getEnd() };
        let mut counts: Vec<Counts> = (0..self.transcriptIds.len()).map(|_| Counts::default()).collect();
        for (gene, probes) in &self.genes {
            // A quoted identifier cannot be represented verbatim in the
            // original statement if it contains a quote or NUL.
            if gene.contains('"') || gene.contains('\0') {
                return Err(unsupported("ambiguous COSMIC gene name"));
            }
            let mut position = 0;
            self.dbConnection.for_gene(gene, |location, change| {
                let genomeMatch = getGenomePositionFromResults(location)?
                    .is_some_and(|(chr, span)| Some(chr) == chromosome && span.overlaps(genomic));
                let protein = if genomeMatch { None } else { parseProteinString(change) };
                for probe in probes {
                    // A genomic hit skips the protein check for this row.
                    if genomeMatch || protein.zip(probe.protein).is_some_and(|(a, b)| a.overlaps(b)) {
                        counts[probe.transcript].updateProteinChangeCountMap(change, (probe.order, position));
                    }
                }
                position += 1;
                Ok(())
            }).map_err(|e| {
                if e.kind() == io::ErrorKind::Unsupported {
                    unsupported("unsupported COSMIC row or gene index")
                } else {
                    exception("org.broadinstitute.hellbender.exceptions.GATKException",
                        format!("Unable to query the database for geneName: {gene}"))
                }
            })?;
        }
        let excluded = if self.excluded { HashSet::from([FIELD]) } else { HashSet::new() };
        for count in counts {
            let value = count.render();
            self.annotations.push(TableFuncotation::create(
                &self.supportedFields, &[&value], &self.overrides, &excluded, self.format,
            ));
        }
        Ok(())
    }

    // Each ALT gets the same transcript-specific aggregate in the Java factory.
    pub(super) fn annotation(&self, id: &str) -> &TableFuncotation {
        &self.annotations[self.transcriptIds[id]]
    }
}
