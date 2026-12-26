//! The transcript sequence and all offsets here follow the 5' to 3'
//! coding strand. Public positions are one-based, slices are zero-based.
use super::{
    amino_acid::getEukaryoticAminoAcidByCodon, gencode::TranscriptFasta,
    protein::ProteinChangeInfo, unsupported, HtsResult,
};

pub(super) struct SequenceComparison<'a> {
    pub(super) reference: &'a str,
    pub(super) alternate: &'a str,
    pub(super) offset: usize,
    pub(super) reverse: bool,
}

impl SequenceComparison<'_> {
    pub(super) fn getCodingSequenceChangeString(&self, exon: (i32, i32), genomic: i32) -> String {
        let p = self.offset + 1;
        let (r, a) = (self.reference, self.alternate);
        if r.len() == a.len() {
            let label = if r.len() == 1 {
                p.to_string()
            } else {
                format!("{p}_{}", p + r.len() - 1)
            };
            return format!("c.{label}{r}>{a}");
        }
        if r.len() < a.len() {
            return if self.reverse {
                format!("c.{}_{p}ins{}", p - 1, &a[..a.len() - 1])
            } else {
                format!("c.{p}_{}ins{}", p + 1, &a[r.len()..])
            };
        }
        let exon_start = p as i32 - (genomic - exon.0);
        let exon_end = exon_start + (exon.1 - exon.0);
        let start = (p as i32 + a.len() as i32 - i32::from(self.reverse)).max(exon_start);
        let end = (p as i32 + r.len() as i32 - 1 - i32::from(self.reverse)).min(exon_end);
        let deleted = if self.reverse {
            &r[..r.len() - 1]
        } else {
            &r[a.len()..]
        };
        let bound = if end == start {
            String::new()
        } else {
            format!("_{end}")
        };
        format!("c.{start}{bound}del{deleted}")
    }

    fn isIndelBetweenCodons(&self) -> bool {
        if self.reverse {
            self.offset % 3 == 0
        } else {
            (self.offset + self.reference.len()) % 3 == 0
        }
    }

    pub(super) fn createIndel(
        &self,
        id: &str,
        fasta: &mut TranscriptFasta,
        in_start_codon: bool,
    ) -> HtsResult<Option<(String, String, bool)>> {
        let Some(end) = fasta.codingLength(id) else {
            return Ok(None);
        };
        let first = self.offset / 3 * 3;
        let stop = (self.offset + self.reference.len()).div_ceil(3) * 3;
        if stop > end {
            return Err(unsupported("indel beyond last complete transcript codon"));
        }
        let Some(mut reference) = fasta.codingSequence(id, first, end)? else {
            return Ok(None);
        };
        let left = self.offset - first;
        let right = left + self.reference.len();
        reference[left..right].copy_from_slice(self.reference.as_bytes());
        let mut alternate =
            Vec::with_capacity(reference.len() - self.reference.len() + self.alternate.len());
        alternate.extend_from_slice(&reference[..left]);
        alternate.extend_from_slice(self.alternate.as_bytes());
        alternate.extend_from_slice(&reference[right..]);
        let aligned = stop - first;
        let alt_len = aligned - self.reference.len() + self.alternate.len();
        let has_stop = alternate[..alt_len]
            .chunks_exact(3)
            .any(|c| getEukaryoticAminoAcidByCodon(c) == Some('*'));
        if in_start_codon {
            return Ok(Some((String::new(), String::new(), has_stop)));
        }
        let protein = ProteinChangeInfo::createIndel(
            &reference,
            &alternate,
            first / 3,
            self.reference.len(),
            self.alternate.len(),
            self.isIndelBetweenCodons(),
            self.reverse,
        )?;
        let raw =
            std::str::from_utf8(&reference[..aligned]).map_err(|_| unsupported("non-ASCII CDS"))?;
        let alt =
            std::str::from_utf8(&alternate[..alt_len]).map_err(|_| unsupported("non-ASCII CDS"))?;
        let codon = self.getCodonChangeString(raw, alt, id, fasta, end)?;
        Ok(Some((codon, protein, has_stop)))
    }

    fn getCodonChangeString(
        &self,
        aligned_ref: &str,
        aligned_alt: &str,
        id: &str,
        fasta: &mut TranscriptFasta,
        end: usize,
    ) -> HtsResult<String> {
        let mut start = self.offset / 3 * 3 + 1;
        let mut stop = start + aligned_ref.len() - 1;
        let mut text = aligned_ref.to_ascii_lowercase();
        let ins = self.alternate.len() > self.reference.len();
        let between = self.isIndelBetweenCodons();
        let adjacent = |fasta: &mut TranscriptFasta, first: usize| -> HtsResult<String> {
            let dna = fasta
                .codingSequence(id, first, first + 3)?
                .ok_or_else(|| unsupported("missing transcript codon"))?;
            Ok(String::from_utf8(dna)
                .map_err(|_| unsupported("non-ASCII CDS"))?
                .to_ascii_lowercase())
        };
        if self.reference.len().abs_diff(self.alternate.len()) % 3 != 0 {
            if (self.offset + 1) % 3 == 0 {
                if ins && !self.reverse {
                    start += 3;
                    stop += 3;
                    let next = fasta
                        .codingSequence(id, start - 1, stop)?
                        .ok_or_else(|| unsupported("missing frameshift codon"))?;
                    text = String::from_utf8(next)
                        .map_err(|_| unsupported("non-ASCII CDS"))?
                        .to_ascii_lowercase();
                } else if !ins {
                    if self.reverse {
                        stop -= 3;
                        text.truncate(text.len() - 3);
                    } else {
                        start += 3;
                        text.drain(..3);
                    }
                }
            }
            text.push_str("fs");
        } else if !ins {
            if between {
                if self.reverse {
                    stop -= 3;
                    text.truncate(text.len() - 3);
                } else {
                    start += 3;
                    text.drain(..3);
                }
                text.push_str("del");
            } else {
                text.push('>');
                text.push_str(&aligned_alt.to_ascii_lowercase());
            }
        } else if between && self.reverse && start > 1 {
            start -= 3;
            let prev = adjacent(fasta, start - 1)?;
            let ins = &aligned_alt[..aligned_alt.len() - 3];
            text = format!("{prev}{text}>{prev}{ins}{text}");
        } else if between && !self.reverse && stop + 3 < end {
            let next = adjacent(fasta, stop)?;
            start += 3;
            stop = start + 2;
            text = format!("{next}>{}{next}", &aligned_alt[3..]);
        } else {
            let pos = self.offset % 3 + usize::from(!self.reverse);
            let mut alt = aligned_alt.to_ascii_lowercase();
            alt.get_mut(pos..pos + self.alternate.len() - 1)
                .ok_or_else(|| unsupported("insertion outside aligned allele"))?
                .make_ascii_uppercase();
            text.push('>');
            text.push_str(&alt);
        }
        Ok(format!("c.({start}-{stop}){text}"))
    }
}
