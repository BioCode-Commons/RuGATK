//! Taxonomy node and the reference-disabled Kryo payload used by GATK.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    sam_record_serializer::readString,
    sv_aligned_assembly::{fixed, readCount, readInt},
    sv_read_metadata::KryoOutput,
};
use rupicard_jdk::java::{
    lang::{j_str::JStr, object::JavaHash},
    util::hash_map::ComparableHashMap,
};
use std::io::{self, Read, Write};

pub struct PSTreeNode {
    name: Option<String>,
    rank: Option<String>,
    parent: i32,
    length: i64,
    children: ComparableHashMap<i32, ()>,
}
impl Default for PSTreeNode {
    fn default() -> Self {
        Self::new()
    }
}
impl PSTreeNode {
    pub fn new() -> Self {
        Self {
            name: None,
            rank: None,
            parent: 0,
            length: 0,
            children: ComparableHashMap::new(),
        }
    }
    pub fn getName(&self) -> Option<&str> {
        self.name.as_deref()
    }
    pub fn setName(&mut self, value: Option<String>) {
        self.name = value;
    }
    pub fn getRank(&self) -> Option<&str> {
        self.rank.as_deref()
    }
    pub fn setRank(&mut self, value: Option<String>) {
        self.rank = value;
    }
    pub fn getParent(&self) -> i32 {
        self.parent
    }
    pub fn setParent(&mut self, value: i32) {
        self.parent = value;
    }
    pub fn getLength(&self) -> i64 {
        self.length
    }
    pub fn setLength(&mut self, value: i64) {
        self.length = value;
    }
    pub fn getChildren(&self) -> Vec<i32> {
        self.children.keySet().copied().collect()
    }
    pub fn addChild(&mut self, child: i32) {
        self.children.put(child, ());
    }
    pub fn removeChild(&mut self, child: i32) -> bool {
        self.children.remove(&child).is_some()
    }
    pub fn copy(&self) -> Self {
        let capacity = ((self.children.size() as f32 / 0.75) as i32)
            .wrapping_add(1)
            .max(16);
        let mut children =
            ComparableHashMap::withCapacity(capacity).expect("nonnegative collection capacity");
        for &child in self.children.keySet() {
            children.put(child, ());
        }
        Self {
            name: self.name.clone(),
            rank: self.rank.clone(),
            parent: self.parent,
            length: self.length,
            children,
        }
    }
    pub fn equals(&self, other: &Self) -> bool {
        self.name == other.name
            && self.rank == other.rank
            && self.parent == other.parent
            && self.length == other.length
            && self.children.size() == other.children.size()
            && self
                .children
                .keySet()
                .all(|k| other.children.containsKey(k))
    }
    pub fn hashCode(&self) -> i32 {
        let stringHash =
            |s: &Option<String>| s.as_deref().map(|s| JStr::from(s).java_hash()).unwrap_or(0);
        let result = stringHash(&self.name)
            .wrapping_mul(31)
            .wrapping_add(stringHash(&self.rank));
        let result = result.wrapping_mul(31).wrapping_add(self.parent);
        let result = result
            .wrapping_mul(31)
            .wrapping_add((self.length ^ ((self.length as u64 >> 32) as i64)) as i32);
        result
            .wrapping_mul(31)
            .wrapping_add(self.children.keySet().fold(0i32, |s, v| s.wrapping_add(*v)))
    }
    pub fn toString(&self) -> String {
        format!(
            "{},{},{},{},{}",
            self.name.as_deref().unwrap_or("null"),
            self.rank.as_deref().unwrap_or("null"),
            self.parent,
            self.length,
            format!(
                "[{}]",
                self.getChildren()
                    .iter()
                    .map(i32::to_string)
                    .collect::<Vec<_>>()
                    .join(", ")
            )
        )
    }
    pub(crate) fn serialize<W: Write>(&self, out: &mut KryoOutput<W>) -> io::Result<()> {
        out.writeString(self.name.as_deref())?;
        out.writeString(self.rank.as_deref())?;
        out.writeInt(self.parent)?;
        out.writeBytes(&self.length.to_be_bytes())?;
        out.writeInt(crate::sv_aligned_assembly::javaLength(
            self.children.size(),
        )?)?;
        for child in self.children.keySet() {
            out.writeString(Some(&child.to_string()))?;
        }
        Ok(())
    }
    pub(crate) fn deserialize(input: &mut impl Read) -> HtsResult<Self> {
        let name = readString(input)?;
        let rank = readString(input)?;
        let parent = readInt(input)?;
        let length = i64::from_be_bytes(fixed(input)?);
        let count = readCount(input)?;
        let mut children =
            ComparableHashMap::withCapacity(count as i32).expect("nonnegative count");
        for _ in 0..count {
            children.put(crate::ps_taxonomy_database::readTaxId(input)?, ());
        }
        Ok(Self {
            name,
            rank,
            parent,
            length,
            children,
        })
    }
}
