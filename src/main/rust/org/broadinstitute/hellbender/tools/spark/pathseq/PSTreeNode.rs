//! Integer tree nodes with nullable names and opaque rank and length metadata.
#![allow(non_snake_case)]

use crate::{
    failure::{Failure, HtsResult},
    sam_record_serializer::readString,
    sv_read_metadata::KryoOutput,
};
use rupicard_jdk::java::{
    lang::{integer::parseInt, j_str::JStr, object::JavaHash},
    util::hash_map::{ComparableHashMap as HashMap, KeyIterator},
};
use std::{fmt::Write as _, io::{self, Read, Write}, sync::Arc};

pub(crate) fn table<V>(capacity: i32) -> HtsResult<HashMap<i32, V>> {
    HashMap::withCapacity(capacity)
        .map_err(|e| Failure(3, format!("{}: {}", e.class_name(), e.message())))
}

pub(crate) fn ioFailure(error: io::Error) -> Failure {
    if error.kind() == io::ErrorKind::UnexpectedEof {
        Failure(3, "com.esotericsoftware.kryo.KryoException: Buffer underflow.".into())
    } else {
        Failure(3, format!("com.esotericsoftware.kryo.KryoException: {error}"))
    }
}

pub(crate) fn readInt(input: &mut impl Read) -> HtsResult<i32> {
    let mut bytes = [0; 4];
    input.read_exact(&mut bytes).map_err(ioFailure)?;
    Ok(i32::from_be_bytes(bytes))
}

pub(crate) fn readId(input: &mut impl Read) -> HtsResult<i32> {
    let text = readString(input)?.map(JStr::from);
    parseInt(text.as_ref()).map_err(|e| Failure(3, e.to_string()))
}

/// The cursor holds the exclusive borrow for its lifetime. Iterator removal
/// must not move a tree-bin root ahead of the next element.
pub struct NodeIDIterator<'a, V> {
    inner: KeyIterator<'a, i32, V>,
}

impl<V> NodeIDIterator<'_, V> {
    pub fn hasNext(&self) -> bool {
        self.inner.len() != 0
    }

    pub fn next(&mut self) -> HtsResult<i32> {
        self.inner.next().ok_or_else(|| Failure(3, "java.util.NoSuchElementException".into()))
    }

    pub fn remove(&mut self) -> HtsResult<()> {
        self.inner.remove().map(drop)
            .ok_or_else(|| Failure(3, "java.lang.IllegalStateException".into()))
    }
}

/// A live HashMap.keySet() view. Keys may be removed but there is no mapped
/// value with which to create a new entry.
pub struct NodeIDKeySet<'a, V> {
    map: &'a mut HashMap<i32, V>,
}

impl<'a, V> NodeIDKeySet<'a, V> {
    pub(crate) fn new(map: &'a mut HashMap<i32, V>) -> Self {
        Self { map }
    }

    pub fn iter(&self) -> impl ExactSizeIterator<Item = i32> + '_ {
        self.map.keySet().copied()
    }

    pub fn iterator(&mut self) -> NodeIDIterator<'_, V> {
        NodeIDIterator { inner: self.map.keyIterator() }
    }

    pub fn size(&self) -> usize {
        self.map.size()
    }

    pub fn isEmpty(&self) -> bool {
        self.size() == 0
    }

    pub fn contains(&self, id: i32) -> bool {
        self.map.containsKey(&id)
    }

    pub fn add(&mut self, _id: i32) -> HtsResult<bool> {
        Err(Failure(3, "java.lang.UnsupportedOperationException".into()))
    }

    pub fn addAll(&mut self, ids: &NodeIDs) -> HtsResult<bool> {
        // AbstractCollection.addAll calls add only if a first element exists.
        match ids.iter()?.next() {
            Some(id) => self.add(id),
            None => Ok(false),
        }
    }

    pub fn remove(&mut self, id: i32) -> bool {
        self.map.remove(&id).is_some()
    }

    pub fn clear(&mut self) {
        self.map.clear();
    }

    pub fn removeIf(&mut self, mut predicate: impl FnMut(i32) -> bool) -> HtsResult<bool> {
        let mut cursor = self.iterator();
        let mut changed = false;
        while cursor.hasNext() {
            if predicate(cursor.next()?) {
                cursor.remove()?;
                changed = true;
            }
        }
        Ok(changed)
    }

    pub fn retainAll(&mut self, ids: &NodeIDs) -> HtsResult<bool> {
        self.removeIf(|id| !ids.map.containsKey(&id))
    }

    pub fn removeAll(&mut self, ids: &NodeIDs) -> HtsResult<bool> {
        // AbstractSet.removeAll uses ordinary removal if the supplied set
        // is smaller and cursor removal otherwise. The two can differ in
        // their treatment of colliding keys.
        if self.size() > ids.size()? {
            let mut changed = false;
            for id in ids.iter()? {
                changed |= self.remove(id);
            }
            Ok(changed)
        } else {
            self.removeIf(|id| ids.map.containsKey(&id))
        }
    }
}

/// HashSet uses a HashMap with dummy values. Use its backing map directly
/// so removing a child does not rebuild the buckets in another order.
#[derive(Default)]
pub struct NodeIDs {
    map: HashMap<i32, ()>,
}

impl NodeIDs {
    pub fn new() -> Self {
        Self::default()
    }

    pub(crate) fn withCapacity(capacity: i32) -> HtsResult<Self> {
        Ok(Self { map: table(capacity)? })
    }

    pub fn fromCollection(ids: impl ExactSizeIterator<Item = i32>) -> HtsResult<Self> {
        let capacity = ((ids.len() as f32 / 0.75) as i32).wrapping_add(1).max(16);
        let mut set = Self::withCapacity(capacity)?;
        for id in ids {
            set.add(id)?;
        }
        Ok(set)
    }

    pub fn add(&mut self, id: i32) -> HtsResult<bool> {
        Ok(self.map.put(id, ()).is_none())
    }

    pub fn addAll(&mut self, ids: &NodeIDs) -> HtsResult<bool> {
        let mut changed = false;
        for id in ids.iter()? {
            changed |= self.add(id)?;
        }
        Ok(changed)
    }

    pub fn remove(&mut self, id: i32) -> HtsResult<bool> {
        Ok(self.map.remove(&id).is_some())
    }

    pub fn contains(&self, id: i32) -> HtsResult<bool> {
        Ok(self.map.containsKey(&id))
    }

    pub fn size(&self) -> HtsResult<usize> {
        Ok(self.map.size())
    }

    pub fn isEmpty(&self) -> bool {
        self.map.size() == 0
    }

    pub fn clear(&mut self) {
        self.map.clear();
    }

    pub fn removeIf(&mut self, predicate: impl FnMut(i32) -> bool) -> HtsResult<bool> {
        NodeIDKeySet::new(&mut self.map).removeIf(predicate)
    }

    pub fn removeAll(&mut self, ids: &NodeIDs) -> HtsResult<bool> {
        NodeIDKeySet::new(&mut self.map).removeAll(ids)
    }

    pub fn retainAll(&mut self, ids: &NodeIDs) -> HtsResult<bool> {
        NodeIDKeySet::new(&mut self.map).retainAll(ids)
    }

    pub fn iterator(&mut self) -> NodeIDIterator<'_, ()> {
        NodeIDIterator { inner: self.map.keyIterator() }
    }

    pub fn iter(&self) -> HtsResult<impl ExactSizeIterator<Item = i32> + '_> {
        Ok(self.map.keySet().copied())
    }
}

#[derive(Default)]
pub struct PSTreeNode {
    name: Option<Arc<str>>,
    rank: Option<Arc<str>>,
    parent: i32,
    length: i64,
    // Keep leaves small. A new, empty HashSet has no allocated table.
    children: Option<Box<NodeIDs>>,
}

impl PSTreeNode {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn deserialize(input: &mut impl Read) -> HtsResult<Self> {
        let name = readString(input)?.map(Arc::<str>::from);
        let rank = readString(input)?.map(Arc::<str>::from);
        let parent = readInt(input)?;
        let mut bytes = [0; 8];
        input.read_exact(&mut bytes).map_err(ioFailure)?;
        let length = i64::from_be_bytes(bytes);
        let count = readInt(input)?;
        // An explicit initial capacity of zero differs from the default
        // constructor when the first children are added later.
        let mut children = NodeIDs::withCapacity(count)?;
        for _ in 0..count {
            children.add(readId(input)?)?;
        }
        Ok(Self { name, rank, parent, length, children: Some(Box::new(children)) })
    }

    pub(crate) fn writeObject<W: Write>(&self, output: &mut KryoOutput<W>) -> HtsResult<()> {
        output.writeString(self.getName()).map_err(ioFailure)?;
        output.writeString(self.getRank()).map_err(ioFailure)?;
        output.writeInt(self.parent).map_err(ioFailure)?;
        output.writeBytes(&self.length.to_be_bytes()).map_err(ioFailure)?;
        output.writeInt(self.childCount()? as i32).map_err(ioFailure)?;
        for child in self.getChildren()? {
            output.writeString(Some(&child.to_string())).map_err(ioFailure)?;
        }
        Ok(())
    }

    /// The serializer payload does not include enclosing Kryo class or reference tags.
    pub fn serialize(&self, output: &mut impl Write) -> HtsResult<()> {
        let mut output = KryoOutput::new(output);
        self.writeObject(&mut output)?;
        output.flush().map_err(ioFailure)
    }

    pub fn getName(&self) -> Option<&str> {
        self.name.as_deref()
    }

    pub fn setName<'a>(&mut self, name: impl Into<Option<&'a str>>) {
        self.name = name.into().map(Arc::from);
    }

    pub fn getRank(&self) -> Option<&str> {
        self.rank.as_deref()
    }

    pub fn setRank<'a>(&mut self, rank: impl Into<Option<&'a str>>) {
        self.rank = rank.into().map(Arc::from);
    }

    pub fn getParent(&self) -> i32 {
        self.parent
    }

    pub fn setParent(&mut self, parent: i32) {
        self.parent = parent;
    }

    pub fn getLength(&self) -> i64 {
        self.length
    }

    pub fn setLength(&mut self, length: i64) {
        self.length = length;
    }

    pub fn getChildren(&self) -> HtsResult<impl Iterator<Item = i32> + '_> {
        Ok(self.children.as_deref().map(NodeIDs::iter).transpose()?.into_iter().flatten())
    }

    pub fn getChildrenMut(&mut self) -> &mut NodeIDs {
        self.children.get_or_insert_with(Box::default).as_mut()
    }

    fn childCount(&self) -> HtsResult<usize> {
        self.children.as_deref().map_or(Ok(0), NodeIDs::size)
    }

    pub(crate) fn hasChild(&self, child: i32) -> HtsResult<bool> {
        self.children.as_ref().map_or(Ok(false), |ids| ids.contains(child))
    }

    pub fn addChild(&mut self, child: i32) -> HtsResult<()> {
        self.getChildrenMut().add(child)?;
        Ok(())
    }

    pub fn removeChild(&mut self, child: i32) -> HtsResult<bool> {
        self.children.as_mut().map_or(Ok(false), |ids| ids.remove(child))
    }

    pub fn toString(&self) -> HtsResult<String> {
        let mut result = format!("{},{},{},{},[", self.getName().unwrap_or("null"),
            self.getRank().unwrap_or("null"), self.parent, self.length);
        for (index, child) in self.getChildren()?.enumerate() {
            if index != 0 {
                result.push_str(", ");
            }
            write!(result, "{child}").unwrap();
        }
        result.push(']');
        Ok(result)
    }

    pub fn equals(&self, other: &Self) -> HtsResult<bool> {
        if self.length != other.length || self.name != other.name || self.rank != other.rank
            || self.parent != other.parent || self.childCount()? != other.childCount()?
        {
            return Ok(false);
        }
        for child in self.getChildren()? {
            if !other.hasChild(child)? {
                return Ok(false);
            }
        }
        Ok(true)
    }

    pub fn hashCode(&self) -> HtsResult<i32> {
        let length = (self.length ^ (self.length >> 32)) as i32;
        let children = self.getChildren()?.fold(0_i32, i32::wrapping_add);
        Ok([self.rank.java_hash(), self.parent, length, children].into_iter()
            .fold(self.name.java_hash(), |result, value| result.wrapping_mul(31).wrapping_add(value)))
    }

    pub fn copy(&self) -> HtsResult<Self> {
        let children = match self.children.as_deref() {
            Some(ids) if ids.size()? != 0 => Some(Box::new(NodeIDs::fromCollection(ids.iter()?)?)),
            _ => None,
        };
        Ok(Self {
            name: self.name.clone(), rank: self.rank.clone(),
            parent: self.parent, length: self.length, children,
        })
    }
}

pub struct Serializer;

impl Serializer {
    pub fn write(&self, output: &mut impl Write, node: &PSTreeNode) -> HtsResult<()> {
        node.serialize(output)
    }

    pub fn read(&self, input: &mut impl Read) -> HtsResult<PSTreeNode> {
        PSTreeNode::deserialize(input)
    }
}
