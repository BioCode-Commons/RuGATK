//! Native reader and writer of GATK's reference-disabled taxonomy Kryo stream.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    ps_tree::PSTree,
    sam_record_serializer::readString,
    sv_aligned_assembly::readCount,
    sv_read_metadata::KryoOutput,
};
use rupicard_jdk::java::{
    lang::{integer, j_str::JStr},
    util::hash_map::ComparableHashMap,
};
use std::io::{self, Read, Write};
pub type AccessionMap = ComparableHashMap<Option<JStr>, i32>;
pub struct PSTaxonomyDatabase {
    pub tree: PSTree,
    pub accessionToTaxId: AccessionMap,
}
pub(crate) fn readTaxId(input: &mut impl Read) -> HtsResult<i32> {
    let text = readString(input)?.ok_or_else(|| {
        Failure(
            3,
            "java.lang.NumberFormatException: Cannot parse null string".into(),
        )
    })?;
    integer::parseInt(&JStr::from(text.as_str())).map_err(|_| {
        Failure(
            3,
            format!("java.lang.NumberFormatException: For input string: \"{text}\""),
        )
    })
}
impl PSTaxonomyDatabase {
    pub fn new(tree: PSTree, accessionToTaxId: AccessionMap) -> Self {
        Self {
            tree,
            accessionToTaxId,
        }
    }
    pub fn serialize(&self, output: &mut impl Write) -> io::Result<()> {
        let mut out = KryoOutput::new(output);
        self.tree.serialize(&mut out)?;
        out.writeInt(crate::sv_aligned_assembly::javaLength(
            self.accessionToTaxId.size(),
        )?)?;
        for (key, value) in self.accessionToTaxId.entrySet() {
            out.writeString(key.as_ref().map(|s| s.to_string_lossy()).as_deref())?;
            out.writeString(Some(&value.to_string()))?;
        }
        out.flush()
    }
    pub fn deserialize(input: &mut impl Read) -> HtsResult<Self> {
        let tree = PSTree::deserialize(input)?;
        let count = readCount(input)?;
        let mut map = AccessionMap::withCapacity(count as i32).expect("nonnegative count");
        for _ in 0..count {
            let key = readString(input)?.map(|s| JStr::from(s.as_str()));
            let value = readTaxId(input)?;
            map.put(key, value);
        }
        Ok(Self::new(tree, map))
    }
    pub fn taxIdFor(&self, accession: &str) -> Option<i32> {
        self.accessionToTaxId
            .get(&Some(JStr::from(accession)))
            .copied()
    }
}
pub struct Serializer;
impl Serializer {
    pub fn write(output: &mut impl Write, database: &PSTaxonomyDatabase) -> io::Result<()> {
        database.serialize(output)
    }
    pub fn read(input: &mut impl Read) -> HtsResult<PSTaxonomyDatabase> {
        PSTaxonomyDatabase::deserialize(input)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn taxonomy_reads_fresh_gatk47_database_with_unicode_and_catalog_overlap() {
        // Fresh fully synthetic GATK4.7 output; SHA256 37450e43c306dd6c922f73d796763e937d0ac8d67c2ea557f2162d07ab064dd8
        const OFFICIAL: &[u8] = &[
            130, 49, 0, 0, 0, 9, 0, 0, 0, 1, 114, 111, 111, 244, 114, 111, 111, 244, 0, 0, 0, 0, 0,
            0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2, 130, 50, 49, 48, 50, 51, 185, 0, 0, 0, 2, 66, 97, 99,
            116, 101, 114, 105, 225, 115, 117, 112, 101, 114, 107, 105, 110, 103, 100, 111, 237, 0,
            0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2, 130, 55, 51, 176, 0, 0, 0, 21, 86, 105,
            114, 117, 115, 32, 111, 110, 229, 115, 112, 101, 99, 105, 101, 243, 0, 0, 39, 255, 0,
            0, 0, 0, 0, 0, 0, 12, 0, 0, 0, 0, 0, 0, 0, 7, 116, 97, 120, 95, 183, 103, 101, 110,
            117, 243, 0, 0, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2, 49, 177, 49, 178, 0, 0, 0,
            11, 66, 97, 99, 116, 101, 114, 105, 117, 109, 32, 193, 115, 112, 101, 99, 105, 101,
            243, 0, 0, 0, 7, 0, 0, 0, 0, 0, 0, 0, 180, 0, 0, 0, 0, 0, 0, 0, 12, 143, 66, 97, 99,
            116, 101, 114, 105, 117, 109, 32, 206, 178, 32, 237, 160, 190, 237, 183, 172, 115, 112,
            101, 99, 105, 101, 243, 0, 0, 0, 7, 0, 0, 0, 0, 0, 0, 0, 100, 0, 0, 0, 0, 0, 0, 0, 30,
            71, 101, 110, 98, 97, 110, 107, 32, 103, 101, 110, 117, 243, 103, 101, 110, 117, 243,
            0, 0, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 51, 177, 0, 0, 39, 255, 86, 105, 114,
            117, 115, 101, 243, 115, 117, 112, 101, 114, 107, 105, 110, 103, 100, 111, 237, 0, 0,
            0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 50, 177, 0, 0, 0, 31, 71, 101, 110, 98, 97,
            110, 107, 32, 115, 112, 101, 99, 105, 101, 243, 115, 112, 101, 99, 105, 101, 243, 0, 0,
            0, 30, 0, 0, 0, 0, 0, 0, 0, 80, 0, 0, 0, 0, 0, 0, 0, 6, 65, 67, 67, 95, 66, 46, 177,
            49, 178, 118, 105, 114, 117, 115, 124, 116, 97, 120, 105, 100, 124, 50, 49, 252, 50,
            177, 65, 67, 67, 95, 83, 72, 65, 82, 69, 68, 46, 177, 49, 178, 103, 101, 110, 124, 114,
            101, 102, 124, 71, 66, 95, 88, 46, 50, 252, 51, 177, 114, 111, 111, 116, 124, 116, 97,
            120, 105, 100, 124, 49, 252, 130, 49, 103, 105, 124, 49, 124, 114, 101, 102, 124, 65,
            67, 67, 95, 65, 46, 49, 252, 49, 177,
        ];
        let mut official = OFFICIAL;
        let database = PSTaxonomyDatabase::deserialize(&mut official).unwrap();
        assert_eq!(database.tree.getNodeIDs().len(), 9);
        assert_eq!(database.taxIdFor("ACC_SHARED.1"), Some(12));
        assert_eq!(database.tree.getNameOf(12).unwrap(), Some("Bacterium β 🧬"));
        assert_eq!(database.tree.getLengthOf(11).unwrap(), 180);
        assert_eq!(database.tree.getLengthOf(12).unwrap(), 100);
        assert_eq!(database.tree.getPathOf(31).unwrap(), [31, 30, 2, 1]);
        assert_eq!(database.tree.getLCA(&[11, 12]).unwrap(), 7);
        let mut written = Vec::new();
        database.serialize(&mut written).unwrap();
        let restored = PSTaxonomyDatabase::deserialize(&mut written.as_slice()).unwrap();
        assert!(restored.tree.equals(&database.tree));
        assert_eq!(restored.taxIdFor("ACC_SHARED.1"), Some(12));
    }
}
