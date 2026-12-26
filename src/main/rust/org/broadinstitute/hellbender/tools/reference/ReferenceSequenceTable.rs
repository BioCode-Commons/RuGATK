//! Compare references by MD5 and by sequence name in dictionary insertion order.
#![allow(non_snake_case)]
#[cfg(feature = "jvm-free")]
use crate::failure::{Failure, HtsResult};
use crate::reference_pair::{ReferencePair, Status};
#[cfg(feature = "htsjdk-jni")]
use crate::reference_types::{text, Failure, HtsResult};
use crate::simple_interval::SimpleInterval;
#[cfg(feature = "htsjdk-jni")]
use jni::{
    objects::{GlobalRef, JObject},
    JNIEnv,
};
use std::{collections::HashMap, sync::Arc};

#[cfg(feature = "htsjdk-jni")]
const LOGGER: &str = "org.broadinstitute.hellbender.tools.reference.ReferenceSequenceTable";
pub const MISSING_ENTRY_DISPLAY_STRING: &str = "---";
pub const MD5_COLUMN_NAME: &str = "MD5";
pub const LENGTH_COLUMN_NAME: &str = "Length";

#[derive(Clone)]
pub struct Reference {
    #[cfg(feature = "htsjdk-jni")]
    pub path: GlobalRef,
    #[cfg(feature = "jvm-free")]
    pub path: std::path::PathBuf,
    pub name: String,
}
#[cfg(feature = "htsjdk-jni")]
impl Reference {
    pub fn new(env: &mut JNIEnv, path: &JObject) -> HtsResult<Self> {
        let name = ReferenceSequenceTable::getReferenceColumnName(env, path)?;
        Ok(Self {
            path: env.new_global_ref(path)?,
            name,
        })
    }
    pub fn equals(&self, env: &mut JNIEnv, other: &Self) -> HtsResult<bool> {
        Ok(env
            .call_method(
                self.path.as_obj(),
                "equals",
                "(Ljava/lang/Object;)Z",
                &[other.path.as_obj().into()],
            )?
            .z()?)
    }
    pub fn hashCode(&self, env: &mut JNIEnv) -> HtsResult<i32> {
        Ok(env
            .call_method(self.path.as_obj(), "hashCode", "()I", &[])?
            .i()?)
    }
}

#[allow(non_camel_case_types)]
#[derive(Clone, Copy)]
pub enum MD5CalculationMode {
    USE_DICT,
    RECALCULATE_IF_MISSING,
    ALWAYS_RECALCULATE,
}
#[cfg(feature = "htsjdk-jni")]
pub type Dictionaries = Vec<(Reference, GlobalRef)>;
#[cfg(feature = "jvm-free")]
pub type Dictionaries = Vec<(Reference, ruhtsjdk::htsjdk::samtools::SAMSequenceDictionary)>;

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct TableEntry {
    columnName: String,
    columnValue: String,
}
impl TableEntry {
    pub fn new(columnName: &str, columnValue: &str) -> Self {
        Self {
            columnName: columnName.into(),
            columnValue: columnValue.into(),
        }
    }
    pub fn getColumnName(&self) -> &str {
        &self.columnName
    }
    pub fn getColumnValue(&self) -> &str {
        &self.columnValue
    }
    pub fn isEmpty(&self) -> bool {
        self.columnValue == MISSING_ENTRY_DISPLAY_STRING
    }
    pub fn hashCode(&self) -> i32 {
        let first = 31_i32.wrapping_add(stringHash(&self.columnName));
        first
            .wrapping_mul(31)
            .wrapping_add(stringHash(&self.columnValue))
    }
}

fn stringHash(s: &str) -> i32 {
    s.encode_utf16()
        .fold(0_i32, |h, c| h.wrapping_mul(31).wrapping_add(i32::from(c)))
}

pub struct TableRow {
    md5: String,
    length: i32,
    columnNames: Arc<[String]>,
    entries: Vec<Option<TableEntry>>,
}
impl TableRow {
    fn new(
        md5: &str,
        length: i32,
        columns: &Arc<[String]>,
        indices: &HashMap<String, usize>,
    ) -> Self {
        let mut row = Self {
            md5: md5.into(),
            length,
            columnNames: columns.clone(),
            entries: vec![None; columns.len()],
        };
        row.add(TableEntry::new(MD5_COLUMN_NAME, md5), indices);
        row.add(
            TableEntry::new(LENGTH_COLUMN_NAME, &length.to_string()),
            indices,
        );
        for (idx, name) in columns.iter().enumerate().skip(2) {
            row.entries[idx] = Some(TableEntry::new(name, MISSING_ENTRY_DISPLAY_STRING));
        }
        row
    }
    fn add(&mut self, entry: TableEntry, indices: &HashMap<String, usize>) {
        let index = indices[entry.getColumnName()];
        self.entries[index] = Some(entry);
    }
    pub fn getMd5(&self) -> &str {
        &self.md5
    }
    pub fn getLength(&self) -> i32 {
        self.length
    }
    pub fn getColumnNames(&self) -> &[String] {
        &self.columnNames
    }
    pub fn getEntries(&self) -> &[Option<TableEntry>] {
        &self.entries
    }
    pub fn equals(&self, other: &Self) -> bool {
        self.md5 == other.md5
    }
    pub fn hashCode(&self) -> i32 {
        31_i32.wrapping_add(stringHash(&self.md5))
    }
}

pub struct ReferenceSequenceTable {
    dictionaries: Dictionaries,
    columnNames: Arc<[String]>,
    columnIndices: HashMap<String, usize>,
    mode: MD5CalculationMode,
    rows: Vec<TableRow>,
    byMd5: HashMap<String, usize>,
    names: Vec<String>,
    byName: HashMap<String, Vec<usize>>,
    tableBuilt: bool,
}
impl ReferenceSequenceTable {
    pub fn new(dictionaries: Dictionaries, mode: MD5CalculationMode) -> Self {
        let columnNames: Arc<[String]> = Self::generateColumnNames(&dictionaries).into();
        let columnIndices = columnNames
            .iter()
            .cloned()
            .enumerate()
            .map(|(i, k)| (k, i))
            .collect();
        Self {
            dictionaries,
            columnNames,
            columnIndices,
            mode,
            rows: Vec::new(),
            byMd5: HashMap::new(),
            names: Vec::new(),
            byName: HashMap::new(),
            tableBuilt: false,
        }
    }
    #[cfg(feature = "htsjdk-jni")]
    pub fn getReferenceColumnName(env: &mut JNIEnv, path: &JObject) -> HtsResult<String> {
        let path = crate::gatk_path::toPath(env, path)?;
        let file = env
            .call_method(path, "getFileName", "()Ljava/nio/file/Path;", &[])?
            .l()?;
        text(env, &file, "toString")
    }
    fn generateColumnNames(dictionaries: &Dictionaries) -> Vec<String> {
        let mut columns = vec![MD5_COLUMN_NAME.to_owned(), LENGTH_COLUMN_NAME.to_owned()];
        columns.extend(dictionaries.iter().map(|(r, _)| r.name.clone()));
        columns
    }
    pub fn getColumnNames(&self) -> &[String] {
        &self.columnNames
    }
    pub fn getColumnIndices(&self) -> &HashMap<String, usize> {
        &self.columnIndices
    }
    fn checkTableBuildStatus(&self) -> HtsResult<()> {
        if self.tableBuilt {
            Ok(())
        } else {
            Err(Failure(
                3,
                "java.lang.IllegalStateException: Table has not been built yet.".into(),
            ))
        }
    }
    pub fn iterator(&self) -> HtsResult<impl Iterator<Item = &TableRow>> {
        self.checkTableBuildStatus()?;
        Ok(self.rows.iter())
    }
    pub fn getAllSequenceNames(&self) -> HtsResult<&[String]> {
        self.checkTableBuildStatus()?;
        Ok(&self.names)
    }
    pub fn queryByMD5(&self, md5: &str) -> HtsResult<Option<&TableRow>> {
        self.checkTableBuildStatus()?;
        Ok(self.byMd5.get(md5).map(|&i| &self.rows[i]))
    }
    pub fn queryBySequenceName(&self, name: &str) -> HtsResult<impl Iterator<Item = &TableRow>> {
        self.checkTableBuildStatus()?;
        Ok(self
            .byName
            .get(name)
            .into_iter()
            .flatten()
            .map(|&i| &self.rows[i]))
    }
    #[cfg(feature = "htsjdk-jni")]
    fn getMD5ForRecord(
        &self,
        env: &mut JNIEnv,
        name: &str,
        length: i32,
        record: &JObject,
        reference: &Reference,
    ) -> HtsResult<String> {
        let value = env
            .call_method(record, "getMd5", "()Ljava/lang/String;", &[])?
            .l()?;
        let original = if value.is_null() {
            None
        } else {
            Some(text(env, &value, "toString")?)
        };
        let interval =
            SimpleInterval::new(Some(name), 1, length).map_err(|e| Failure(3, e.to_string()))?;
        let present = original.as_ref().filter(|m| !m.is_empty());
        match self.mode {
            MD5CalculationMode::USE_DICT => present.cloned().ok_or_else(||Failure(2,format!("Bad input: Running in USE_DICT mode, but MD5 missing for sequence {name}. Run --md5-calculation-mode with a different mode to recalculate MD5."))),
            MD5CalculationMode::RECALCULATE_IF_MISSING => match present {
                Some(md5)=>Ok(md5.to_owned()),
                None=>{
                    crate::logging_utils::log(env,LOGGER,"warn",&format!("{name} in sequence dictionary for {} missing MD5. MD5 recalculated.",reference.name))?;
                    crate::reference_utils::calculateMD5(env,reference.path.as_obj(),&interval)
                }
            },
            MD5CalculationMode::ALWAYS_RECALCULATE=>{
                let md5=crate::reference_utils::calculateMD5(env,reference.path.as_obj(),&interval)?;
                if let Some(stored)=original.filter(|s|s!=&md5){
                    crate::logging_utils::log(env,LOGGER,"warn",&format!("MD5 Mismatch for sequence {name} in {} reference. Found '{stored}' in sequence dictionary, but calculated '{md5}'. Sequence dictionary may be invalid.",reference.name))?;
                }
                Ok(md5)
            }
        }
    }
    // TableRow hashes as Objects.hash(md5) and compares on MD5 alone. A singleton
    // JDK List has exactly the same Java equals/hashCode key semantics. Retain the
    // JDK HashSet iteration order when more than one row has a given name.
    #[cfg(feature = "htsjdk-jni")]
    fn orderSequenceNameRows(&mut self, env: &mut JNIEnv) -> HtsResult<()> {
        for ids in self.byName.values_mut().filter(|v| v.len() > 1) {
            env.with_local_frame(16, |env| -> HtsResult<()> {
                let set = env.new_object("java/util/HashSet", "()V", &[])?;
                for &i in ids.iter() {
                    env.with_local_frame(4, |env| -> HtsResult<()> {
                        let md5 = env.new_string(&self.rows[i].md5)?;
                        let singleton = env
                            .call_static_method(
                                "java/util/Collections",
                                "singletonList",
                                "(Ljava/lang/Object;)Ljava/util/List;",
                                &[(&md5).into()],
                            )?
                            .l()?;
                        env.call_method(
                            &set,
                            "add",
                            "(Ljava/lang/Object;)Z",
                            &[(&singleton).into()],
                        )?;
                        Ok(())
                    })?;
                }
                let iterator = env
                    .call_method(&set, "iterator", "()Ljava/util/Iterator;", &[])?
                    .l()?;
                for id in ids.iter_mut() {
                    *id = env.with_local_frame(4, |env| -> HtsResult<usize> {
                        let singleton = env
                            .call_method(&iterator, "next", "()Ljava/lang/Object;", &[])?
                            .l()?;
                        let val = env
                            .call_method(singleton, "get", "(I)Ljava/lang/Object;", &[0.into()])?
                            .l()?;
                        Ok(self.byMd5[&text(env, &val, "toString")?])
                    })?;
                }
                Ok(())
            })?;
        }
        Ok(())
    }
    #[cfg(feature = "htsjdk-jni")]
    pub fn build(&mut self, env: &mut JNIEnv) -> HtsResult<()> {
        self.rows.clear();
        self.byMd5.clear();
        self.names.clear();
        self.byName.clear();
        for (reference, dict) in &self.dictionaries {
            let n = env.call_method(dict.as_obj(), "size", "()I", &[])?.i()?;
            for i in 0..n {
                let (name, length, md5) = env.with_local_frame(16, |env| -> HtsResult<_> {
                    let record = env
                        .call_method(
                            dict.as_obj(),
                            "getSequence",
                            "(I)Lhtsjdk/samtools/SAMSequenceRecord;",
                            &[i.into()],
                        )?
                        .l()?;
                    let name = text(env, &record, "getSequenceName")?;
                    let length = env
                        .call_method(&record, "getSequenceLength", "()I", &[])?
                        .i()?;
                    let md5 = self.getMD5ForRecord(env, &name, length, &record, reference)?;
                    Ok((name, length, md5))
                })?;
                let nrows = self.rows.len();
                let idx = *self.byMd5.entry(md5.clone()).or_insert(nrows);
                if idx == nrows {
                    self.rows.push(TableRow::new(
                        &md5,
                        length,
                        &self.columnNames,
                        &self.columnIndices,
                    ));
                }
                self.rows[idx].add(TableEntry::new(&reference.name, &name), &self.columnIndices);
                let ids = self.byName.entry(name.clone()).or_insert_with(|| {
                    self.names.push(name);
                    Vec::new()
                });
                if !ids.contains(&idx) {
                    ids.push(idx);
                }
            }
        }
        self.orderSequenceNameRows(env)?;
        self.tableBuilt = true;
        Ok(())
    }
    pub fn generateReferencePairs(&self) -> Vec<ReferencePair> {
        let mut pairs = Vec::new();
        for (i, (a, _)) in self.dictionaries.iter().enumerate() {
            for (b, _) in &self.dictionaries[i + 1..] {
                pairs.push(ReferencePair::new(self, a, b));
            }
        }
        pairs
    }
    #[cfg(feature = "htsjdk-jni")]
    pub fn generateReferencePairsAgainstDictionary(
        &self,
        env: &mut JNIEnv,
        key: &Reference,
    ) -> HtsResult<Vec<ReferencePair>> {
        let mut pairs = Vec::new();
        for (r, _) in &self.dictionaries {
            if !r.equals(env, key)? {
                pairs.push(ReferencePair::new(self, key, r));
            }
        }
        Ok(pairs)
    }
    pub fn compareAllReferences(&self) -> HtsResult<Vec<ReferencePair>> {
        self.analyzeTable(self.generateReferencePairs())
    }
    #[cfg(feature = "htsjdk-jni")]
    pub fn compareAgainstKeyReference(
        &self,
        env: &mut JNIEnv,
        key: &Reference,
    ) -> HtsResult<Vec<ReferencePair>> {
        self.analyzeTable(self.generateReferencePairsAgainstDictionary(env, key)?)
    }
    fn analyzeTable(&self, mut pairs: Vec<ReferencePair>) -> HtsResult<Vec<ReferencePair>> {
        self.checkTableBuildStatus()?;
        for row in &self.rows {
            for pair in &mut pairs {
                let a = row.getEntries()[pair.getRef1ColumnIndex()]
                    .as_ref()
                    .expect("reference column initialized");
                let b = row.getEntries()[pair.getRef2ColumnIndex()]
                    .as_ref()
                    .expect("reference column initialized");
                if a.getColumnValue() != b.getColumnValue() {
                    pair.removeStatus(Status::EXACT_MATCH);
                    if !a.isEmpty() && !b.isEmpty() {
                        pair.addStatus(Status::DIFFER_IN_SEQUENCE_NAMES);
                    }
                }
            }
        }
        for pair in &mut pairs {
            let mut superset = false;
            let mut subset = false;
            for name in self.getAllSequenceNames()? {
                let mut present_once = 0;
                for row in self.queryBySequenceName(name)? {
                    let a = row.getEntries()[pair.getRef1ColumnIndex()]
                        .as_ref()
                        .expect("reference column initialized");
                    let b = row.getEntries()[pair.getRef2ColumnIndex()]
                        .as_ref()
                        .expect("reference column initialized");
                    if a.isEmpty() ^ b.isEmpty() {
                        if (a.getColumnValue() == name) ^ (b.getColumnValue() == name) {
                            present_once += 1;
                        }
                        subset |= a.isEmpty();
                        superset |= b.isEmpty();
                    }
                }
                match present_once {
                    0 => (),
                    1 => pair.addStatus(Status::DIFFER_IN_SEQUENCES_PRESENT),
                    2 => pair.addStatus(Status::DIFFER_IN_SEQUENCE),
                    _ => {
                        return Err(Failure(
                            2,
                            format!(
                                "Bad input: Duplicate of sequence '{name}' found in {} or {}.",
                                pair.getRef1AsString(),
                                pair.getRef2AsString()
                            ),
                        ))
                    }
                }
            }
            if (superset ^ subset)
                && !pair
                    .getAnalysis()
                    .contains(&Status::DIFFER_IN_SEQUENCE_NAMES)
            {
                pair.removeStatus(Status::DIFFER_IN_SEQUENCES_PRESENT);
                pair.addStatus(if superset {
                    Status::SUPERSET
                } else {
                    Status::SUBSET
                });
            }
        }
        Ok(pairs)
    }
}

#[cfg(feature = "jvm-free")]
impl ReferenceSequenceTable {
    pub(crate) fn referenceDictionaries(&self) -> &Dictionaries {
        &self.dictionaries
    }
    pub fn generateReferencePairsAgainstDictionary(&self, key: &Reference) -> Vec<ReferencePair> {
        self.dictionaries
            .iter()
            .filter(|(r, _)| r.path != key.path)
            .map(|(r, _)| ReferencePair::new(self, key, r))
            .collect()
    }
    pub fn compareAgainstKeyReference(&self, key: &Reference) -> HtsResult<Vec<ReferencePair>> {
        self.analyzeTable(self.generateReferencePairsAgainstDictionary(key))
    }

    fn getMD5ForRecord(
        &self,
        name: &str,
        length: i32,
        original: Option<&str>,
        reference: &Reference,
        source: &mut Option<Box<dyn ruhtsjdk::htsjdk::samtools::reference::ReferenceSequenceFile>>,
        warn: bool,
    ) -> HtsResult<String> {
        use ruhtsjdk::htsjdk::samtools::reference::ReferenceSequenceFileFactory;
        SimpleInterval::new(Some(name), 1, length).map_err(|e| Failure(3, e.to_string()))?;
        let present = original.filter(|value| !value.is_empty());
        match self.mode {
            MD5CalculationMode::USE_DICT => return present.map(str::to_owned).ok_or_else(||
                Failure(2, format!("Bad input: Running in USE_DICT mode, but MD5 missing for sequence {name}. Run --md5-calculation-mode with a different mode to recalculate MD5."))),
            MD5CalculationMode::RECALCULATE_IF_MISSING => {
                if let Some(value) = present { return Ok(value.to_owned()); }
                if warn { eprintln!("WARN  ReferenceSequenceTable - {name} in sequence dictionary for {} missing MD5. MD5 recalculated.", reference.name); }
            }
            MD5CalculationMode::ALWAYS_RECALCULATE => {}
        }
        if source.is_none() {
            *source = Some(
                ReferenceSequenceFileFactory::getReferenceSequenceFile(&reference.path)
                    .map_err(|e| Failure(3, e.toString()))?,
            );
        }
        let md5 = crate::reference_utils_native::calculateMD5(
            source
                .as_deref_mut()
                .expect("indexed reference initialized"),
            name,
            length,
        )?;
        if warn && matches!(self.mode, MD5CalculationMode::ALWAYS_RECALCULATE) {
            if let Some(stored) = original.filter(|v| *v != md5) {
                eprintln!("WARN  ReferenceSequenceTable - MD5 Mismatch for sequence {name} in {} reference. Found '{stored}' in sequence dictionary, but calculated '{md5}'. Sequence dictionary may be invalid.", reference.name);
            }
        }
        Ok(md5)
    }

    fn orderSequenceNameRows(&mut self) -> HtsResult<()> {
        use rupicard_jdk::java::{
            lang::object::{JavaEq, JavaHash},
            util::hash_set::HashSet,
        };
        struct Key<'a>(usize, &'a TableRow);
        impl JavaHash for Key<'_> {
            fn java_hash(&self) -> i32 {
                self.1.hashCode()
            }
        }
        impl JavaEq for Key<'_> {
            fn java_equals(&self, other: &Self) -> bool {
                self.1.equals(other.1)
            }
        }
        let tree = |_| {
            Failure(
                69,
                "Unsupported Java HashSet collision tree in reference table.".into(),
            )
        };
        for ids in self.byName.values_mut().filter(|v| v.len() > 1) {
            let mut set = HashSet::new();
            for &i in ids.iter() {
                set.add(Key(i, &self.rows[i])).map_err(tree)?;
            }
            for (index, key) in ids.iter_mut().zip(set.iter().map_err(tree)?) {
                *index = key.0;
            }
        }
        Ok(())
    }

    pub fn build(&mut self, warn: bool) -> HtsResult<()> {
        self.tableBuilt = false;
        self.rows.clear();
        self.byMd5.clear();
        self.names.clear();
        self.byName.clear();
        for (reference, dict) in &self.dictionaries {
            let mut source = None;
            for record in dict.getSequences() {
                let name = record
                    .getSequenceName()
                    .ok_or("Missing sequence name")?
                    .to_owned();
                let length = record.getSequenceLength();
                let md5 = self.getMD5ForRecord(
                    &name,
                    length,
                    record.getMd5(),
                    reference,
                    &mut source,
                    warn,
                )?;
                let nrows = self.rows.len();
                let idx = *self.byMd5.entry(md5.clone()).or_insert(nrows);
                if idx == nrows {
                    self.rows.push(TableRow::new(
                        &md5,
                        length,
                        &self.columnNames,
                        &self.columnIndices,
                    ));
                }
                self.rows[idx].add(TableEntry::new(&reference.name, &name), &self.columnIndices);
                let ids = self.byName.entry(name.clone()).or_insert_with(|| {
                    self.names.push(name);
                    Vec::new()
                });
                if !ids.contains(&idx) {
                    ids.push(idx);
                }
            }
            if let Some(mut reader) = source {
                reader
                    .close()
                    .map_err(|e| Failure(3, format!("java.io.IOException: {e}")))?;
            }
        }
        self.orderSequenceNameRows()?;
        self.tableBuilt = true;
        Ok(())
    }
}
