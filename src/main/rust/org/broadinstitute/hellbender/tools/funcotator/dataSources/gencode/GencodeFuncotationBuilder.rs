use super::{
    flank::FlankSettings,
    gencode::{TranscriptFasta, Tx},
    protein::ProteinChangeInfo,
    sequence::SequenceComparison,
    strand::getBaseString,
    unsupported, GencodeFuncotation, HtsResult, Site,
};
use crate::filter_funcotations::funcotator_utils::variants::createSpliceSiteCodonChange;

fn overlaps(range: (i32, i32), start: i32, end: i32) -> bool {
    range.0 <= end && range.1 >= start
}
fn distance(pos: i32, lo: i32, hi: i32) -> i32 {
    (pos - lo).abs().min((pos - hi).abs())
}
fn startInTranscript(tx: &Tx, pos: i32) -> i32 {
    let mut offset = 1;
    for exon in &tx.exons {
        if exon.start <= pos && pos <= exon.end {
            return offset + pos - exon.start;
        }
        offset += exon.end - exon.start + 1;
    }
    -1
}

impl<'a> GencodeFuncotation<'a> {
    pub(super) fn createGencodeFuncotationOnSingleTranscript(
        tx: &'a Tx,
        site: &Site<'_>,
        fasta: &mut TranscriptFasta,
        flanks: FlankSettings,
        window: i32,
    ) -> HtsResult<Option<Self>> {
        let mut result = Self {
            tx: Some(tx),
            ..Default::default()
        };
        if site.end < tx.start || site.start > tx.end {
            let Some(label) = flanks.classify(tx, site.start, site.end) else {
                return Ok(None);
            };
            result.classification = label;
        } else if site.kind == "NA" || site.start < tx.start || site.end > tx.end {
            if site.kind != "NA" {
                site.transcriptError(&tx.id, &format!(
                    "Variant overlaps transcript but is not completely contained within it. Funcotator cannot currently handle this case. Transcript: {}  Variant: {}",
                    tx.id, site.source,
                ));
            }
            result.classification = "COULD_NOT_DETERMINE";
        } else if tx
            .cds
            .iter()
            .any(|&(s, e)| s <= site.start && e >= site.end)
            || tx
                .start_codon
                .iter()
                .chain(&tx.stop_codon)
                .any(|&x| overlaps(x, site.start, site.end))
        {
            result.createExonFuncotation(tx, site, fasta, window)?;
        } else if let Some(&utr) = tx
            .utr
            .iter()
            .rev()
            .find(|&&x| overlaps(x, site.start, site.end))
        {
            result.createUtrFuncotation(tx, site, utr, fasta)?;
        } else {
            result.createIntronFuncotation(tx, site, window);
        }
        Ok(Some(result))
    }

    fn createIntronFuncotation(&mut self, tx: &Tx, site: &Site<'_>, window: i32) {
        self.classification = if tx.gene_coding {
            "INTRON"
        } else if tx.lincrna {
            "LINCRNA"
        } else {
            "RNA"
        };
        let (lo, hi) = site.changed();
        let adjust = |v: i32| {
            if site.kind == "INS" && v > lo {
                v + (hi - lo + 1)
            } else {
                v
            }
        };
        let exon_iter = || {
            (0..tx.exons.len()).map(|n| {
                &tx.exons[if tx.reverse {
                    tx.exons.len() - n - 1
                } else {
                    n
                }]
            })
        };
        for exon in exon_iter() {
            if [exon.start, exon.end]
                .into_iter()
                .map(adjust)
                .any(|p| p >= lo - window && p <= hi + window)
            {
                self.classification = "SPLICE_SITE";
                self.secondary = "INTRON";
                self.codon = createSpliceSiteCodonChange(
                    site.start,
                    exon.number,
                    exon.start,
                    exon.end,
                    tx.reverse,
                    site.kind == "DEL",
                );
                break;
            }
        }
        self.cdna =
            if let Some(exon) = exon_iter().min_by_key(|e| distance(site.start, e.start, e.end)) {
                let a = site.start - exon.start;
                let b = site.start - exon.end;
                let offset = if a.abs() <= b.abs() { a } else { b };
                format!(
                    "c.e{}{:+}{}>{}",
                    exon.number,
                    offset,
                    getBaseString(site.reference, tx.reverse),
                    getBaseString(site.alt, tx.reverse)
                )
            } else {
                "NA".to_owned()
            };
    }
    fn createUtrFuncotation(
        &mut self,
        tx: &Tx,
        site: &Site<'_>,
        utr: (i32, i32),
        fasta: &TranscriptFasta,
    ) -> HtsResult<()> {
        if let Some(e) = tx.exons.iter().find(|e| e.start <= utr.0 && e.end >= utr.1) {
            self.exon = e.number.to_string()
        }
        let five =
            tx.start_codon
                .first()
                .is_some_and(|&(s, e)| if tx.reverse { utr.0 > e } else { utr.1 < s });
        self.classification = if five {
            "FIVE_PRIME_UTR"
        } else {
            "THREE_PRIME_UTR"
        };
        if !five {
            return Ok(());
        }
        let n = site.reference.len();
        let extra = if n < 3 { 3 } else { n + 1 };
        if let Some(utr_size) = fasta.utrLength(&tx.id, extra) {
            let bases = getBaseString(&site.context, tx.reverse);
            let front = usize::from(!tx.reverse && site.alt.len() != n);
            let back = usize::from(tx.reverse && site.alt.len() != n);
            let fragment = format!(
                "{}{}{}",
                bases
                    .get((8 + front)..10)
                    .ok_or_else(|| unsupported("UTR at contig boundary"))?,
                getBaseString(site.alt, tx.reverse),
                bases
                    .get(10 + n..10 + extra + back)
                    .ok_or_else(|| unsupported("UTR at contig boundary"))?
            );
            if let Some(i) = fragment
                .as_bytes()
                .windows(3)
                .take(fragment.len().saturating_sub(3))
                .position(|v| v == b"ATG")
            {
                let mut pos = startInTranscript(tx, if tx.reverse { site.end } else { site.start });
                if tx.reverse && pos > 0 {
                    pos = tx.length - pos + 1
                }
                let start = pos + front as i32 - 2 + i as i32;
                let in_frame = (utr_size as i32 - start + i32::from(start > 0)) % 3 == 0;
                self.classification = if in_frame {
                    "DE_NOVO_START_IN_FRAME"
                } else {
                    "DE_NOVO_START_OUT_FRAME"
                };
            }
        }
        Ok(())
    }
    fn createExonFuncotation(
        &mut self,
        tx: &Tx,
        site: &Site<'_>,
        fasta: &mut TranscriptFasta,
        window: i32,
    ) -> HtsResult<()> {
        if matches!(site.chromosome, "chrM" | "MT") {
            return Err(unsupported("mitochondrial coding allele"));
        }
        // A genomic change can intersect a start codon even when its
        // transcript-facing anchor lies outside every coding interval.
        let anchor = if tx.reverse { site.end } else { site.start };
        if !tx
            .cds
            .iter()
            .chain(&tx.start_codon)
            .chain(&tx.stop_codon)
            .any(|&(a, b)| a <= anchor && anchor <= b)
        {
            site.transcriptError(
                &tx.id,
                "Cannot yet handle indels starting outside an exon and ending within an exon.",
            );
            self.classification = "COULD_NOT_DETERMINE";
            return Ok(());
        }
        let p = site.start;
        let e = tx
            .exons
            .iter()
            .find(|e| e.start <= p && e.end >= p)
            .ok_or_else(|| unsupported("CDS outside exon"))?;
        let mut pos = startInTranscript(tx, p);
        if tx.reverse {
            pos = tx.length - pos + 1
        }
        let last = pos
            + (site.reference.len() as i32 - 1 - i32::from(site.reference.len() != site.alt.len()))
                .max(0);
        self.position = if last == pos {
            pos.to_string()
        } else {
            format!("{pos}_{last}")
        };
        self.exon = e.number.to_string();
        let mut coding: Vec<_> = tx
            .cds
            .iter()
            .chain(&tx.start_codon)
            .chain(&tx.stop_codon)
            .copied()
            .collect();
        coding.sort_unstable();
        let mut merged: Vec<(i32, i32)> = Vec::new();
        for (a, b) in coding {
            if let Some(last) = merged.last_mut().filter(|x| x.1 >= a) {
                last.1 = last.1.max(b)
            } else {
                merged.push((a, b))
            }
        }
        // Transcript position is anchored at the VCF start. The coding
        // sequence instead starts at the genomic end on the reverse strand.
        let p = if tx.reverse { site.end } else { site.start };
        let mut offset = 0usize;
        for &(a, b) in &merged {
            if tx.reverse {
                if b >= p {
                    offset += (b - a.max(p + 1) + 1) as usize
                }
            } else if a <= p {
                offset += (p.min(b + 1) - a) as usize
            }
        }
        let r = getBaseString(site.reference, tx.reverse);
        let a = getBaseString(site.alt, tx.reverse);
        let seq = SequenceComparison {
            reference: &r,
            alternate: &a,
            offset,
            reverse: tx.reverse,
        };
        // getOverlappingExonPositions keeps the last overlapping coding
        // interval in transcript order. In particular, a deletion can span
        // both the CDS and a separate stop codon on the negative strand.
        let in_variant = |&&(start, end): &&(i32, i32)| start <= site.end && site.start <= end;
        let bounds = if tx.reverse {
            merged.iter().find(in_variant)
        } else {
            merged.iter().rfind(in_variant)
        }
        .copied()
        .ok_or_else(|| unsupported("CDS has no overlap with the variant"))?;
        self.cdna = seq.getCodingSequenceChangeString(bounds, site.start);
        let (lo, hi) = site.changed();
        let (coding_class, has_stop) = if site.reference.len() == site.alt.len() {
            let first = offset / 3 * 3;
            let stop = (offset + r.len()).div_ceil(3) * 3;
            let Some(mut reference) = fasta.codingSequence(&tx.id, first, stop)? else {
                self.classification = if tx.lincrna { "LINCRNA" } else { "RNA" };
                return Ok(());
            };
            let lo = offset - first;
            reference[lo..lo + r.len()].copy_from_slice(r.as_bytes());
            let mut alt = reference.clone();
            alt[lo..lo + a.len()].copy_from_slice(a.as_bytes());
            let (protein, class, stop_present) = if reference.len() == 3 {
                let change = ProteinChangeInfo::create(&reference, &alt, first / 3 + 1)?;
                let class = if change.reference == change.alternate {
                    "SILENT"
                } else if change.alternate == '*' {
                    "NONSENSE"
                } else {
                    "MISSENSE"
                };
                (
                    change.renderProteinChangeString(),
                    class,
                    change.alternate == '*',
                )
            } else {
                ProteinChangeInfo::initializeForOnp(&reference, &alt, first / 3 + 1)?
            };
            self.protein = Some(protein);
            for i in 0..reference.len() {
                if reference[i] == alt[i] {
                    reference[i].make_ascii_lowercase();
                    alt[i].make_ascii_lowercase()
                }
            }
            self.codon = format!(
                "c.({}-{}){}>{}",
                first + 1,
                stop,
                String::from_utf8_lossy(&reference),
                String::from_utf8_lossy(&alt)
            );
            (class, stop_present)
        } else {
            let start_codon = tx
                .start_codon
                .iter()
                .any(|&x| overlaps(x, site.start + 1, site.start + site.reference.len() as i32));
            let Some((codon, protein, has_stop)) = seq.createIndel(&tx.id, fasta, start_codon)?
            else {
                self.classification = if tx.lincrna { "LINCRNA" } else { "RNA" };
                return Ok(());
            };
            self.codon = codon;
            self.protein = Some(protein);
            let frame = site.reference.len().abs_diff(site.alt.len()) % 3 != 0;
            let class = match (site.kind, frame) {
                ("INS", true) => "FRAME_SHIFT_INS",
                ("INS", false) => "IN_FRAME_INS",
                (_, true) => "FRAME_SHIFT_DEL",
                (_, false) => "IN_FRAME_DEL",
            };
            (class, has_stop)
        };
        let internal = e.number != 1 && e.number != tx.exons.len();
        let left = internal
            || if tx.reverse {
                e.number == 1
            } else {
                e.number == tx.exons.len()
            };
        let right = internal
            || if tx.reverse {
                e.number == tx.exons.len()
            } else {
                e.number == 1
            };
        let trim = i32::from(window > 0);
        let adjust = |p: i32| {
            if site.kind == "INS" && p > lo {
                p + (hi - lo + 1)
            } else {
                p
            }
        };
        let start = adjust(e.start);
        let end = adjust(e.end);
        let splice = (left && overlaps((start - window, start + window - trim), lo, hi))
            || (right && overlaps((end - window + 1, end + window - trim + 1), lo, hi));
        self.classification = if tx.stop_codon.iter().any(|&x| overlaps(x, lo, hi)) && !has_stop {
            "NONSTOP"
        } else if splice {
            self.secondary = coding_class;
            "SPLICE_SITE"
        } else if tx.start_codon.iter().any(|&x| overlaps(x, lo, hi)) {
            match site.kind {
                "INS" => "START_CODON_INS",
                "DEL" => "START_CODON_DEL",
                _ => "START_CODON_SNP",
            }
        } else {
            coding_class
        };
        Ok(())
    }
}
