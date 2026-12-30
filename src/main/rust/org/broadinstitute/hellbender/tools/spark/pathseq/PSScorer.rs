//! Native taxonomy scoring and read-hit primitives; the public command is not yet integrated.
#![allow(non_snake_case)]
use crate::{failure::{Failure, HtsResult}, ps_pathogen_alignment_hit::PSPathogenAlignmentHit,
    ps_pathogen_taxon_score::{self, PSPathogenTaxonScore}, ps_taxonomy_database::PSTaxonomyDatabase,
    ps_taxonomy_constants::{ROOT_ID, KINGDOM_RANK_NAME, SUPERKINGDOM_RANK_NAME},
    ps_tree::PSTree};
use rupicard_jdk::java::util::hash_map::ComparableHashMap;
use std::io::Write;
pub const HITS_TAG: &str = "YP";
pub const SCORE_GENOME_LENGTH_UNITS: f64 = 1e6;
pub type TaxScores = ComparableHashMap<i32, PSPathogenTaxonScore>;
type IdSet = ComparableHashMap<i32, ()>;
#[path = "PSScorer/reads.rs"]
mod reads;
pub use reads::{getValidHits, groupPairedReadsPartition, mapGroupedReadsToTax};

fn getOrAddScoreInfo<'a>(id: i32, scores: &'a mut TaxScores, tree: &PSTree) -> HtsResult<&'a mut PSPathogenTaxonScore> {
    if !scores.containsKey(&id) {
        let mut score = PSPathogenTaxonScore::new();
        score.setReferenceLength(tree.getLengthOf(id)?)?;
        scores.put(id, score);
    }
    Ok(scores.getMut(&id).expect("inserted score"))
}
fn setFromCollection(ids: &[i32]) -> HtsResult<IdSet> {
    let capacity = ((ids.len() as f32 / 0.75) as i32).wrapping_add(1).max(16);
    let mut set = IdSet::withCapacity(capacity).map_err(|e| Failure(3,e.message()))?;
    for &id in ids { set.put(id, ()); }
    Ok(set)
}

/// Count each template once at each ancestor and distribute its abundance
/// equally among valid unique leaf hits, optionally per million reference bases.
pub fn computeTaxScores<'a>(hits: impl IntoIterator<Item=&'a PSPathogenAlignmentHit>, database: &PSTaxonomyDatabase,
    divideByGenomeLength: bool, warn: &mut impl FnMut(&str)) -> HtsResult<TaxScores> {
    let tree = &database.tree;
    let mut scores = TaxScores::new();
    let mut invalid = IdSet::new();
    for hit in hits {
        let mut ids = setFromCollection(&hit.taxIDs)?;
        let capacity = ((ids.size() as i64 * 4 / 3) as i32).wrapping_add(1);
        let mut excluded = IdSet::withCapacity(capacity).map_err(|e| Failure(3,e.message()))?;
        for &id in ids.keySet() {
            if !tree.hasNode(id) || tree.getLengthOf(id)? == 0 { excluded.put(id, ()); }
        }
        if ids.size() > excluded.size() {
            for id in excluded.keySet() { ids.remove(id); }
        } else {
            let mut iter = ids.keyIterator();
            while let Some(id) = iter.next() { if excluded.containsKey(&id) { iter.remove(); } }
        }
        for &id in excluded.keySet() { invalid.put(id, ()); }
        let hitIds = ids.keySet().copied().collect::<Vec<_>>();
        if hitIds.is_empty() { continue; }
        let lca = tree.getLCA(&hitIds)?;
        for id in tree.getPathOf(lca)? {
            getOrAddScoreInfo(id,&mut scores,tree)?.addUnambiguousReads(hit.numMates)?;
        }
        let mut paths = IdSet::new();
        for id in hitIds {
            let mut value = f64::from(hit.numMates) / ids.size() as f64;
            if divideByGenomeLength { value *= SCORE_GENOME_LENGTH_UNITS / tree.getLengthOf(id)? as f64; }
            for parent in tree.getPathOf(id)? {
                paths.put(parent, ());
                let score = getOrAddScoreInfo(parent,&mut scores,tree)?;
                if parent == id { score.addSelfScore(value)?; } else { score.addDescendentScore(value)?; }
            }
        }
        for &id in paths.keySet() { getOrAddScoreInfo(id,&mut scores,tree)?.addTotalReads(hit.numMates)?; }
    }
    if invalid.size() != 0 {
        let items = invalid.keySet().map(i32::to_string).collect::<Vec<_>>().join(", ");
        warn(&format!("The following taxonomic ID hits were ignored because they either could not be found in the tree or had a reference length of 0 (this may happen when the catalog file, taxdump file, and/or pathogen reference are inconsistent) : {items}"));
    }
    Ok(scores)
}

fn assignKingdoms(scores: &mut TaxScores, tree: &PSTree, global: bool) -> HtsResult<ComparableHashMap<i32,f64>> {
    let mut sums = ComparableHashMap::new();
    let ids = scores.keySet().copied().collect::<Vec<_>>();
    for id in ids {
        let kingdom = if global { ROOT_ID } else {
            let mut selected = None;
            for parent in tree.getPathOf(id)? {
                let rank = tree.getRankOf(parent)?.ok_or_else(||Failure(3,"java.lang.NullPointerException: Cannot invoke String.equals because rank is null".into()))?;
                if rank == KINGDOM_RANK_NAME || rank == SUPERKINGDOM_RANK_NAME || parent == ROOT_ID {
                    selected = Some(parent); break;
                }
            }
            selected.ok_or_else(||Failure(3,"java.lang.NullPointerException: No normalization kingdom".into()))?
        };
        let score = scores.getMut(&id).expect("existing score");
        let value = sums.get(&kingdom).copied().unwrap_or(0.0) + score.getSelfScore();
        sums.put(kingdom,value);score.setKingdomTaxonId(kingdom)?;
    }
    Ok(sums)
}
pub fn computeNormalizedScores(scores: &mut TaxScores, tree: &PSTree, notNormalizedByKingdom: bool) -> HtsResult<()> {
    let sums = assignKingdoms(scores,tree,notNormalizedByKingdom)?;
    let ids = scores.keySet().copied().collect::<Vec<_>>();
    for id in ids {
        let score = scores.get(&id).expect("existing score");
        let total = *sums.get(&score.getKingdomTaxonId()).expect("assigned kingdom");
        let value = if total == 0.0 { 0.0 } else { 100.0 * score.getSelfScore() / total };
        for parent in tree.getPathOf(id)? {
            scores.getMut(&parent).ok_or_else(||Failure(3,"java.lang.NullPointerException: Missing ancestor score".into()))?.addScoreNormalized(value)?;
        }
    }
    Ok(())
}
pub fn readTaxonomyDatabase(path: &str) -> HtsResult<PSTaxonomyDatabase> {
    PSTaxonomyDatabase::deserialize(&mut crate::bucket_utils_native::openFile(path)?)
}
pub fn writeMissingReferenceAccessions(path: &str,
    header: Option<&ruhtsjdk::htsjdk::samtools::SAMFileHeader>,
    database: &PSTaxonomyDatabase, warn: &mut impl FnMut(&str)) -> HtsResult<()> {
    use rupicard_jdk::java::lang::j_str::JStr;
    let Some(header)=header else { return Ok(()) };
    let mut unknown=ComparableHashMap::new();
    for record in header.getSequenceDictionary().getSequences() {
        let name=record.getSequenceName().map(JStr::from);
        if !database.accessionToTaxId.containsKey(&name) { unknown.put(name,()); }
    }
    let mut output=crate::bucket_utils_native::createFile(path)?;
    let mut failed=false;
    for name in unknown.keySet() {
        let text=name.as_ref().map_or_else(||"null".into(),JStr::to_string_lossy);
        // The original prints adjacent accessions without separators/newlines.
        failed |= output.write_all(text.as_bytes()).is_err();
    }
    failed |= output.flush().is_err();
    if failed { warn("Error writing to header warnings file"); }
    Ok(())
}
fn scoreLine(id: i32, score: &PSPathogenTaxonScore, tree: &PSTree) -> HtsResult<String> {
    // Preserve the original name/rank/path evaluation order: a missing score
    // node fails as an IllegalArgumentException before path validation.
    let name = tree.getNameOf(id)?.unwrap_or("null");
    let rank = tree.getRankOf(id)?.unwrap_or("null");
    let mut path = tree.getPathOf(id)?.into_iter().map(|id|tree.getNameOf(id).map(|s|s.unwrap_or("null"))).collect::<HtsResult<Vec<_>>>()?;
    path.reverse();
    Ok(format!("{id}\t{}\t{rank}\t{name}\t{}\n",path.join("|"),score.toStringWithTree(tree)?).replace(' ',"_"))
}
pub fn formatScores(scores: &TaxScores, tree: &PSTree) -> HtsResult<String> {
    let mut out = format!("tax_id\ttaxonomy\ttype\tname\t{}\n",ps_pathogen_taxon_score::outputHeader);
    for (&id,score) in scores.entrySet() {
        out.push_str(&scoreLine(id,score,tree)?);
    }
    Ok(out)
}
pub fn writeScoresFile(scores: &TaxScores, tree: &PSTree, path: &str) -> HtsResult<()> {
    let mut output = crate::bucket_utils_native::createFile(path)?;
    // PrintStream writes the header and each row immediately, retaining I/O
    // errors until checkError(). A later tree/format failure has precedence.
    let header = format!("tax_id\ttaxonomy\ttype\tname\t{}\n",ps_pathogen_taxon_score::outputHeader);
    let mut error = output.write_all(header.as_bytes()).err();
    for (&id,score) in scores.entrySet() {
        let line = scoreLine(id,score,tree)?;
        if let Err(current) = output.write_all(line.as_bytes()) { if error.is_none() { error=Some(current); } }
    }
    if let Err(current) = output.flush() { if error.is_none() { error=Some(current); } }
    if error.is_some() {
        // The original String + Exception constructor treats the string as
        // the entire message, unlike its String + String overload.
        return Err(crate::user_exception::UserException::new(path));
    }
    Ok(())
}
