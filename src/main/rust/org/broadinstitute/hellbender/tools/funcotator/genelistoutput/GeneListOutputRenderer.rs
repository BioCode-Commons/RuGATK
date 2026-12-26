use super::{simple::SimpleTsvOutputRenderer, HtsResult};
use std::{cmp::Ordering, collections::BTreeMap, path::Path, rc::Rc};

const COLUMNS: [&str; 14] = [
    "gene",
    "exon",
    "segment_contig",
    "segment_start",
    "segment_start_gene",
    "segment_start_exon",
    "segment_end",
    "segment_end_gene",
    "segment_end_exon",
    "segment_num_probes",
    "segment_mean",
    "segment_call",
    "build",
    "sample",
];

// The original paired comparator sorts digit runs as unsigned long values.
// UTF-16 ordering is required for all other Java characters.
pub(super) fn natural(left: &str, right: &str) -> Ordering {
    let mut a = left.encode_utf16().peekable();
    let mut b = right.encode_utf16().peekable();
    let digit = |x: &u16| (48..=57).contains(x);
    loop {
        match (a.next(), b.next()) {
            (Some(x), Some(y)) => match (digit(&x), digit(&y)) {
                (false, false) => {
                    if x != y {
                        return x.cmp(&y);
                    }
                }
                (true, false) => return Ordering::Less,
                (false, true) => return Ordering::Greater,
                (true, true) => {
                    let mut u = u64::from(x - 48);
                    let mut v = u64::from(y - 48);
                    while let Some(k) = a.next_if(digit) {
                        u = u.wrapping_mul(10).wrapping_add(u64::from(k - 48));
                    }
                    while let Some(k) = b.next_if(digit) {
                        v = v.wrapping_mul(10).wrapping_add(u64::from(k - 48));
                    }
                    if u != v {
                        return u.cmp(&v);
                    }
                }
            },
            (x, y) => return x.cmp(&y),
        }
    }
}
struct GeneExon(String, String);
impl Ord for GeneExon {
    fn cmp(&self, other: &Self) -> Ordering {
        natural(&self.0, &other.0).then_with(|| natural(&self.1, &other.1))
    }
}
impl PartialOrd for GeneExon {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}
impl PartialEq for GeneExon {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other).is_eq()
    }
}
impl Eq for GeneExon {}

#[derive(Default)]
pub(super) struct GeneListOutputRenderer {
    entries: BTreeMap<GeneExon, Rc<[String; 12]>>,
}
impl GeneListOutputRenderer {
    pub fn write(&mut self, row: &[&str; 15]) {
        let fields = Rc::new([8, 7, 3, 11, 2, 1, 12, 10, 4, 14, 9, 6].map(|n| row[n].to_owned()));
        let mut add = |gene: &str, exon: &str| {
            if !gene.is_empty() {
                self.entries.insert(
                    GeneExon(gene.to_owned(), exon.to_owned()),
                    Rc::clone(&fields),
                );
            }
        };
        add(row[3], row[11]);
        add(row[1], row[12]);
        for gene in row[5].split(',').filter(|&g| g != row[3] && g != row[1]) {
            add(gene, "");
        }
    }
    pub fn flushAllGenes(
        self,
        path: &Path,
        exclude: &[&str],
        annotations: &super::simple::Annotations,
    ) -> HtsResult<()> {
        let mut output = SimpleTsvOutputRenderer::new(path, &COLUMNS, exclude, annotations, true)?;
        for (key, values) in self.entries {
            let mut fields = vec![key.0.as_str(), key.1.as_str()];
            fields.extend(values.iter().map(String::as_str));
            output.write(&fields)?;
        }
        output.close()
    }
}
