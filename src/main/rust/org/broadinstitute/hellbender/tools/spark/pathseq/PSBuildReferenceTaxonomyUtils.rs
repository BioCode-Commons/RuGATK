//! Streaming NCBI catalogs and taxdump members into a pruned reference taxonomy.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    gatk_path::GATKPath,
    logging_utils::warnEnabled,
    ps_pathogen_reference_taxon_properties::PSPathogenReferenceTaxonProperties as Properties,
    ps_taxonomy_constants::{ROOT_ID, VIRUS_ID},
    ps_taxonomy_database::{AccessionMap, PSTaxonomyDatabase},
    ps_tree::PSTree,
    user_exception::UserException,
};
use ruhtsjdk::htsjdk::samtools::{util::BufferedLineReader, SAMSequenceRecord};
use rupicard_jdk::java::{
    lang::{integer, j_str::JStr},
    util::hash_map::ComparableHashMap,
};
use std::{
    collections::HashSet,
    fs::File,
    io::{BufReader, BufWriter, Read, Write},
    path::Path,
};
pub type TaxonMap = ComparableHashMap<i32, Properties>;
pub type ReferenceAccessionMap = ComparableHashMap<Option<JStr>, (String, i64)>;
pub type MissingAccessions = ComparableHashMap<Option<JStr>, ()>;
fn parseTaxonId(text: &str) -> HtsResult<i32> {
    integer::parseInt(&JStr::from(text)).map_err(|_| {
        UserException::BadInput(format!(
            "Expected taxonomy ID to be an integer but found \"{text}\""
        ))
    })
}
fn asciiSpace(c: char) -> bool {
    matches!(c, ' ' | '\t' | '\n' | '\r' | '\u{000b}' | '\u{000c}')
}
fn splitBars(text: &str) -> Vec<&str> {
    let mut parts: Vec<_> = text.split('|').collect();
    let count = parts.len();
    for (i, p) in parts.iter_mut().enumerate() {
        if i > 0 {
            *p = p.trim_start_matches(asciiSpace);
        }
        if i + 1 < count {
            *p = p.trim_end_matches(asciiSpace);
        }
    }
    if count > 1 {
        while parts.last() == Some(&"") {
            parts.pop();
        }
    }
    parts
}
fn add(taxId: i32, name: &str, length: i64, props: &mut TaxonMap) {
    if !props.containsKey(&taxId) {
        props.put(taxId, Properties::default());
    }
    props.getMut(&taxId).unwrap().addAccession(name, length);
}
pub fn parseReferenceRecords(
    records: &[SAMSequenceRecord],
    props: &mut TaxonMap,
) -> HtsResult<ReferenceAccessionMap> {
    let mut result = ReferenceAccessionMap::new();
    for record in records {
        let name = record.getSequenceName().ok_or_else(|| {
            Failure(
                3,
                "java.lang.NullPointerException: Null reference name".into(),
            )
        })?;
        let length = i64::from(record.getSequenceLength());
        let tokens = splitBars(name);
        let mut accession = None;
        let mut taxId = 0;
        for i in 0..tokens.len().saturating_sub(1) {
            if taxId != 0 {
                break;
            }
            if tokens[i] == "ref" {
                accession = Some(tokens[i + 1]);
            } else if tokens[i] == "taxid" {
                taxId = parseTaxonId(tokens[i + 1])?;
            }
        }
        if taxId == 0 {
            let accession = accession.unwrap_or_else(|| {
                tokens
                    .first()
                    .copied()
                    .unwrap_or("")
                    .split(' ')
                    .next()
                    .unwrap_or("")
            });
            result.put(Some(JStr::from(accession)), (name.into(), length));
        } else {
            add(taxId, name, length, props);
        }
    }
    Ok(result)
}
pub fn parseCatalog<R: Read>(
    reader: &mut BufferedLineReader<R>,
    accessions: &ReferenceAccessionMap,
    props: &mut TaxonMap,
    genbank: bool,
    missing: Option<&MissingAccessions>,
) -> HtsResult<MissingAccessions> {
    let count = missing.map(|s| s.size()).unwrap_or(accessions.size());
    let capacity = ((count as f32 / 0.75) as i32).wrapping_add(1).max(16);
    let mut out = MissingAccessions::withCapacity(capacity).unwrap();
    if let Some(missing) = missing {
        for key in missing.keySet() {
            out.put(key.clone(), ());
        }
    } else {
        for key in accessions.keySet() {
            out.put(key.clone(), ());
        }
    }
    let (taxCol, accCol) = if genbank { (6, 1) } else { (0, 2) };
    let min = taxCol.max(accCol) + 1;
    let mut number = 1i64;
    while let Some(line) = reader
        .readLine()
        .map_err(|e| UserException::CouldNotReadInputFile("Error reading from catalog file", e))?
    {
        if line.is_empty() {
            break;
        }
        let parts: Vec<_> = line
            .trim_matches(|c: char| c <= '\u{20}')
            .splitn(min + 1, '\t')
            .collect();
        if parts.len() < min {
            return Err(UserException::BadInput(format!("Expected at least {min} tab-delimited columns in GenBank catalog file, but only found {} on line {number}",parts.len())));
        }
        let taxId = parseTaxonId(parts[taxCol])?;
        let key = Some(JStr::from(parts[accCol]));
        if let Some((name, length)) = accessions.get(&key) {
            add(taxId, name, *length, props);
            out.remove(&key);
        }
        number += 1;
    }
    Ok(out)
}
pub fn parseNamesFile<R: Read>(
    reader: &mut BufferedLineReader<R>,
    props: &mut TaxonMap,
) -> HtsResult<()> {
    while let Some(line) = reader.readLine().map_err(|e| {
        UserException::CouldNotReadInputFile("Error reading from taxonomy dump names file", e)
    })? {
        let p = splitBars(&line);
        if p.len() < 4 {
            return Err(UserException::BadInput(format!(
                "Expected at least 4 columns in tax dump names file but found {}",
                p.len()
            )));
        }
        if p[3] == "scientific name" {
            let id = parseTaxonId(p[0])?;
            if let Some(v) = props.getMut(&id) {
                v.setName(Some(p[1].into()));
            } else {
                props.put(id, Properties::new(Some(p[1].into())));
            }
        }
    }
    Ok(())
}
pub fn parseNodesFile<R: Read>(
    reader: &mut BufferedLineReader<R>,
    props: &mut TaxonMap,
) -> HtsResult<Vec<i32>> {
    let mut missing = Vec::new();
    while let Some(line) = reader.readLine().map_err(|e| {
        UserException::CouldNotReadInputFile("Error reading from taxonomy dump nodes file", e)
    })? {
        let p = splitBars(&line);
        if p.len() < 3 {
            return Err(UserException::BadInput(format!(
                "Expected at least 3 columns in tax dump nodes file but found {}",
                p.len()
            )));
        }
        let id = parseTaxonId(p[0])?;
        let parent = parseTaxonId(p[1])?;
        if !props.containsKey(&id) {
            props.put(id, Properties::new(Some(format!("tax_{id}"))));
            missing.push(id);
        }
        let v = props.getMut(&id).unwrap();
        v.setRank(Some(p[2].into()));
        if id != ROOT_ID {
            v.setParent(parent);
        }
    }
    Ok(missing)
}
pub fn warn(items: impl IntoIterator<Item = String>, message: &str) {
    warnWithLogger("PSBuildReferenceTaxonomyUtils", items, message);
}
pub fn warnWithLogger(logger: &str, items: impl IntoIterator<Item = String>, message: &str) {
    let list = items.into_iter().collect::<Vec<_>>();
    if !list.is_empty() && warnEnabled() {
        eprintln!("WARN  {logger} - {message} : {}", list.join(", "));
    }
}
pub fn buildTaxonomicTree(props: &TaxonMap) -> HtsResult<PSTree> {
    let mut tree = PSTree::new(ROOT_ID);
    let mut invalid = ComparableHashMap::withCapacity(props.size() as i32)
        .map_err(|e| Failure(3, e.message()))?;
    for (&id, p) in props.entrySet() {
        if id != ROOT_ID {
            if p.getName().is_some() && p.getParent() != 0 && p.getRank().is_some() {
                tree.addNode(
                    id,
                    p.getName(),
                    p.getParent(),
                    p.getTotalLength(),
                    p.getRank(),
                )?;
            } else {
                invalid.put(id, ());
            }
        }
    }
    warn(invalid.keySet().map(i32::to_string),"The following taxonomic IDs did not have name/taxonomy information (this may happen when the catalog and taxdump files are inconsistent)");
    let unreachable = tree.removeUnreachableNodes()?;
    warn(
        unreachable.iter().map(i32::to_string),
        &format!("Removed {} unreachable tree nodes", unreachable.len()),
    );
    tree.checkStructure()?;
    let mut relevant = HashSet::new();
    for (&id, p) in props.entrySet() {
        if !p.getAccessions().is_empty() && tree.hasNode(id) {
            relevant.extend(tree.getPathOf(id)?);
        }
    }
    if relevant.is_empty() {
        return Err(UserException::BadInput("Did not find any taxa corresponding to reference sequence names.\n\nCheck that reference names follow one of the required formats:\n\n\t...|ref|<accession.version>|...\n\t...|taxid|<taxonomy_id>|...\n\t<accession.version><mask>..."));
    }
    tree.retainNodes(&relevant)?;
    Ok(tree)
}
pub fn removeUnusedTaxIds(props: &mut TaxonMap, tree: &PSTree) {
    let mut keys = props.keyIterator();
    while let Some(id) = keys.next() {
        if !tree.hasNode(id) {
            keys.remove();
        }
    }
}
pub fn buildAccessionToTaxIdMap(
    props: &TaxonMap,
    tree: &PSTree,
    min: i32,
) -> HtsResult<AccessionMap> {
    let mut out = AccessionMap::new();
    for (&id, p) in props.entrySet() {
        let virus = tree.getPathOf(id)?.contains(&VIRUS_ID);
        for name in p.getAccessions() {
            if virus || p.getAccessionLength(&name) >= i64::from(min) {
                out.put(Some(JStr::from(name.as_str())), id);
            }
        }
    }
    Ok(out)
}
pub fn getBufferedReaderGz(path: &str) -> HtsResult<BufferedLineReader<Box<dyn Read>>> {
    let spec = GATKPath::new(path)?;
    // Resolve through the shared provider; do not reinterpret remote URIs as local files.
    let p = spec.toPath()?;
    let stream = spec
        .getInputStream()
        .map_err(|_| UserException::BadInput(format!("Could not open file {path}")))?;
    let stream: Box<dyn Read> = if p.as_os_str().as_encoded_bytes().ends_with(b".gz") {
        Box::new(
            rupicard_zlib::gzip_input::GzipReader::new(BufReader::new(stream), 512)
                .map_err(|_| UserException::BadInput(format!("Could not open file {path}")))?,
        )
    } else {
        Box::new(stream)
    };
    Ok(BufferedLineReader::new(stream))
}
pub fn getBufferedReaderTarGz(
    path: &str,
    name: &str,
) -> HtsResult<BufferedLineReader<Box<dyn Read>>> {
    let pathName = rupicard_jdk::java::io::file::file_name(path);
    let stream = crate::io_utils::readTarGzMember(Path::new(&pathName), name)
        .map_err(|_| {
            UserException::BadInput(format!(
                "Could not open compressed tarball file {name} in {path}"
            ))
        })?
        .ok_or_else(|| {
            UserException::BadInput(format!("Could not find file {name} in tarball {path}"))
        })?;
    Ok(BufferedLineReader::new(stream))
}
pub fn writeTaxonomyDatabase(path: &str, db: &PSTaxonomyDatabase) -> HtsResult<()> {
    // The original public argument is explicitly a local FileOutputStream path.
    let name = rupicard_jdk::java::io::file::file_name(path);
    let file = File::create(&name)
        .map_err(|_| Failure(2, "Could not serialize objects to file".into()))?;
    let mut out = BufWriter::new(file);
    db.serialize(&mut out)
        .and_then(|_| out.flush())
        .map_err(|e| Failure(3, format!("com.esotericsoftware.kryo.KryoException: {e}")))
}
pub fn readTaxonomyDatabase(path: &str) -> HtsResult<PSTaxonomyDatabase> {
    let mut input = BufReader::new(crate::bucket_utils_native::openFile(path)?);
    PSTaxonomyDatabase::deserialize(&mut input)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn taxonomy_catalog_precedence_duplicate_lengths_and_blank_termination() {
        let records = [
            SAMSequenceRecord::new("ref|A.1", 10).unwrap(),
            SAMSequenceRecord::new("taxid|21|", 4).unwrap(),
        ];
        let mut properties = TaxonMap::new();
        let accessions = parseReferenceRecords(&records, &mut properties).unwrap();
        let mut reader = BufferedLineReader::new(&b"11\tx\tA.1\r\n11\tx\tA.1\r\n\r\nBAD\n"[..]);
        let missing = parseCatalog(&mut reader, &accessions, &mut properties, false, None).unwrap();
        assert_eq!(missing.size(), 0);
        assert_eq!(properties.get(&11).unwrap().getTotalLength(), 20);
        assert_eq!(
            properties.get(&11).unwrap().getAccessionLength("ref|A.1"),
            10
        );
        assert_eq!(properties.get(&21).unwrap().getTotalLength(), 4);
        let mut bad = BufferedLineReader::new(&b"not_an_int\tx\tunreferenced\n"[..]);
        assert_eq!(
            parseCatalog(&mut bad, &accessions, &mut properties, false, None)
                .err()
                .unwrap()
                .0,
            2
        );
    }
    #[test]
    fn taxonomy_tree_pruning_virus_exemption_and_length_threshold() {
        let records = [
            SAMSequenceRecord::new("taxid|11|", 40).unwrap(),
            SAMSequenceRecord::new("taxid|21|", 4).unwrap(),
        ];
        let mut props = TaxonMap::new();
        parseReferenceRecords(&records, &mut props).unwrap();
        let names=b"1 | root | | scientific name |\n2 | Bacteria | | scientific name |\n11 | Small bacterium | | scientific name |\n10239 | Viruses | | scientific name |\n21 | Small virus | | scientific name |\n99 | Orphan | | scientific name |\n";
        parseNamesFile(&mut BufferedLineReader::new(&names[..]), &mut props).unwrap();
        let nodes=b"1 | 1 | no rank |\n2 | 1 | superkingdom |\n11 | 7 | species |\n7 | 2 | genus |\n10239 | 1 | superkingdom |\n21 | 10239 | species |\n99 | 999 | species |\n";
        assert!(
            parseNodesFile(&mut BufferedLineReader::new(&nodes[..]), &mut props)
                .unwrap()
                .contains(&7)
        );
        let tree = buildTaxonomicTree(&props).unwrap();
        removeUnusedTaxIds(&mut props, &tree);
        assert!(!tree.hasNode(99));
        assert!(!tree.hasNode(999));
        assert_eq!(tree.getNameOf(7).unwrap(), Some("tax_7"));
        let map = buildAccessionToTaxIdMap(&props, &tree, 41).unwrap();
        assert_eq!(map.size(), 1);
        assert_eq!(map.get(&Some(JStr::from("taxid|21|"))), Some(&21));
        assert_eq!(tree.getLengthOf(11).unwrap(), 40);
        assert_eq!(tree.getLCA(&[11, 21]).unwrap(), 1);
    }
}
