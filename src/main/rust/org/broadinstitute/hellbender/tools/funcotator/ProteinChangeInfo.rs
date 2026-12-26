use super::{amino_acid::getEukaryoticAminoAcidByCodon, unsupported, HtsResult};
pub(super) struct ProteinChangeInfo {
    pub reference: char,
    pub alternate: char,
    pub index: usize,
}
impl ProteinChangeInfo {
    pub fn create(first: &[u8], second: &[u8], index: usize) -> HtsResult<Self> {
        let convert = |x: &[u8]| {
            getEukaryoticAminoAcidByCodon(x).ok_or_else(|| unsupported("ambiguous coding triplet"))
        };
        Ok(Self {
            reference: convert(first)?,
            alternate: convert(second)?,
            index,
        })
    }
    pub fn renderProteinChangeString(&self) -> String {
        format!("p.{}{}{}", self.reference, self.index, self.alternate)
    }
}

/// The unaffected prefix of a CDS always translates to identical residues.
struct ProteinRange<'a> {
    start: usize,
    end: usize,
    reference: &'a str,
    alternate: &'a str,
}
impl<'a> ProteinRange<'a> {
    fn trimDeletionProteinChangeVariables(&mut self) {
        loop {
            let mut changed = false;
            if !self.reference.is_empty()
                && !self.alternate.is_empty()
                && self.reference.as_bytes()[0] == self.alternate.as_bytes()[0]
            {
                self.start += 1;
                self.end = self.start;
                self.reference = &self.reference[1..];
                self.alternate = &self.alternate[1..];
                changed = true;
            }
            if !self.alternate.is_empty()
                && self.reference.as_bytes().last() == self.alternate.as_bytes().last()
            {
                self.end -= 1;
                self.reference = &self.reference[..self.reference.len() - 1];
                self.alternate = &self.alternate[..self.alternate.len() - 1];
                changed = true;
            }
            if !changed {
                break;
            }
        }
    }
    fn trimInsertionProteinChangeVariables(&mut self) {
        loop {
            let mut changed = false;
            if !self.reference.is_empty()
                && !self.alternate.is_empty()
                && self.reference.as_bytes()[0] == self.alternate.as_bytes()[0]
            {
                self.end += 1;
                self.reference = &self.reference[1..];
                self.alternate = &self.alternate[1..];
                changed = true;
            }
            if !self.reference.is_empty()
                && self.reference.as_bytes().last() == self.alternate.as_bytes().last()
            {
                if self.start == self.end {
                    self.start -= 1;
                } else {
                    self.end -= 1;
                }
                self.reference = &self.reference[..self.reference.len() - 1];
                self.alternate = &self.alternate[..self.alternate.len() - 1];
                changed = true;
            }
            if !changed {
                break;
            }
        }
    }
    fn render(&self, insertion: bool) -> String {
        if self.start == self.end {
            format!(
                "p.{}{}{}",
                self.reference,
                self.start,
                if insertion { self.alternate } else { "del" }
            )
        } else if insertion && self.reference.is_empty() {
            format!("p.{}_{}ins{}", self.start, self.end, self.alternate)
        } else {
            format!(
                "p.{}_{}{}>{}",
                self.start, self.end, self.reference, self.alternate
            )
        }
    }
}

impl ProteinChangeInfo {
    /// The first residue supplied here is the first codon overlapping the allele.
    pub(super) fn createIndel(
        reference: &[u8],
        alternate: &[u8],
        first: usize,
        r: usize,
        a: usize,
        between: bool,
        reverse: bool,
    ) -> HtsResult<String> {
        let translate = |s: &[u8]| {
            s.chunks_exact(3)
                .map(|codon| {
                    getEukaryoticAminoAcidByCodon(codon)
                        .ok_or_else(|| unsupported("ambiguous coding triplet"))
                })
                .collect::<HtsResult<String>>()
        };
        let original = translate(reference)?;
        let modified = translate(alternate)?;
        let diff = original
            .bytes()
            .zip(modified.bytes())
            .position(|(x, y)| x != y)
            .unwrap_or_else(|| {
                if original.len() == modified.len() {
                    0
                } else {
                    original.len().min(modified.len())
                }
            });
        if r.abs_diff(a) % 3 != 0 {
            let symbol = original
                .as_bytes()
                .get(diff)
                .or_else(|| original.as_bytes().last())
                .ok_or_else(|| unsupported("frameshift outside protein"))?;
            return Ok(format!("p.{}{}fs", char::from(*symbol), first + diff + 1));
        }
        let nr = (r - 1).div_ceil(3);
        let na = (a - 1).div_ceil(3);
        let forward = usize::from(!reverse);
        let mut range = if a > r {
            if between {
                let start = first + forward;
                ProteinRange {
                    start,
                    end: start + 1,
                    reference: "",
                    alternate: modified
                        .get(diff..(diff + na).min(modified.len()))
                        .ok_or_else(|| unsupported("insertion outside protein"))?,
                }
            } else {
                let mut part = ProteinRange {
                    start: first + 1,
                    end: first + 1 + nr,
                    reference: original
                        .get(..1 + nr)
                        .ok_or_else(|| unsupported("insertion outside protein"))?,
                    alternate: &modified[..(1 + na).min(modified.len())],
                };
                part.trimInsertionProteinChangeVariables();
                part
            }
        } else if between {
            ProteinRange {
                start: first + forward + 1,
                end: first + forward + nr,
                reference: original
                    .get(forward..(forward + nr).min(original.len()))
                    .ok_or_else(|| unsupported("deletion outside protein"))?,
                alternate: "",
            }
        } else {
            let mut part = ProteinRange {
                start: first + 1,
                end: first + 1 + nr + forward,
                reference: &original[..(1 + nr + forward).min(original.len())],
                alternate: &modified[..(1 + na + forward).min(modified.len())],
            };
            part.trimDeletionProteinChangeVariables();
            part
        };
        if a < r && range.alternate.is_empty() {
            range.end = range.start;
        }
        Ok(range.render(a > r))
    }
}

impl ProteinChangeInfo {
    /// Stop at the first unchanged residue after the initial mismatch. A
    /// synonymous ONP is represented by the first codon it overlaps.
    pub(super) fn initializeForOnp(
        reference: &[u8],
        alternate: &[u8],
        first: usize,
    ) -> HtsResult<(String, &'static str, bool)> {
        let mut changes = Vec::with_capacity(reference.len() / 3);
        let mut has_stop = false;
        for (i, (x, y)) in reference
            .chunks_exact(3)
            .zip(alternate.chunks_exact(3))
            .enumerate()
        {
            let residue = Self::create(x, y, first + i)?;
            has_stop |= residue.alternate == '*';
            changes.push(residue);
        }
        let start = changes
            .iter()
            .position(|x| x.reference != x.alternate)
            .unwrap_or(0);
        let changed = changes[start..]
            .iter()
            .take_while(|x| x.reference != x.alternate)
            .count();
        let segment = changes
            .get(start..start + changed.max(1))
            .ok_or_else(|| unsupported("empty protein change"))?;
        let class = if changed == 0 {
            "SILENT"
        } else if segment.iter().any(|x| x.alternate == '*') {
            "NONSENSE"
        } else {
            "MISSENSE"
        };
        let text = if segment.len() == 1 {
            segment[0].renderProteinChangeString()
        } else {
            let r = segment.iter().map(|x| x.reference).collect::<String>();
            let a = segment.iter().map(|x| x.alternate).collect::<String>();
            format!("p.{}_{}{r}>{a}", first + start, first + start + changed - 1)
        };
        Ok((text, class, has_stop))
    }
}
