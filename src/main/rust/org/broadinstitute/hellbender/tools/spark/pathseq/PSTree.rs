//! Rooted integer hierarchy. Nodes may be added before their parents.
#![allow(non_snake_case)]

use crate::{
    failure::{Failure, HtsResult},
    ps_tree_node::{ioFailure, readId, readInt, table, NodeIDKeySet, NodeIDs, PSTreeNode},
    sv_read_metadata::KryoOutput,
};
use rupicard_jdk::java::util::hash_map::ComparableHashMap as HashMap;
use std::{
    collections::{HashSet, VecDeque},
    fmt::Write as _,
    io::{Read, Write},
};

pub const NULL_NODE: i32 = 0;

fn invalid(message: impl std::fmt::Display) -> Failure {
    Failure(3, format!("java.lang.IllegalArgumentException: {message}"))
}

fn badInput(message: impl std::fmt::Display) -> Failure {
    Failure(2, format!(
        "org.broadinstitute.hellbender.exceptions.UserException$BadInput: Bad input: {message}"
    ))
}

pub struct PSTree {
    root: i32,
    tree: HashMap<i32, PSTreeNode>,
}

impl PSTree {
    pub fn new(rootId: i32) -> Self {
        let mut tree = HashMap::new();
        let mut root = PSTreeNode::new();
        root.setName("root");
        root.setRank("root");
        root.setParent(NULL_NODE);
        tree.put(rootId, root);
        Self { root: rootId, tree }
    }

    pub fn deserialize(input: &mut impl Read) -> HtsResult<Self> {
        let root = readId(input)?;
        let treeSize = readInt(input)?;
        let mut tree = table(treeSize)?;
        for _ in 0..treeSize {
            let key = readInt(input)?;
            let value = PSTreeNode::deserialize(input)?;
            tree.put(key, value);
        }
        Ok(Self { root, tree })
    }

    fn getAbbreviatedNodeListString(nodes: impl Iterator<Item = i32>) -> String {
        let mut result = String::from("[");
        for (index, id) in nodes.take(20).enumerate() {
            if index != 0 {
                result.push_str(", ");
            }
            write!(result, "{id}").unwrap();
        }
        result.push(']');
        result
    }

    /// The root is a decimal string. Per-entry keys are fixed-width integers.
    /// Nested nodes have no class or reference tags in this serializer.
    pub fn serialize(&self, output: &mut impl Write) -> HtsResult<()> {
        let mut output = KryoOutput::new(output);
        output.writeString(Some(&self.root.to_string())).map_err(ioFailure)?;
        output.writeInt(self.tree.size() as i32).map_err(ioFailure)?;
        for (&key, value) in self.tree.entrySet() {
            output.writeInt(key).map_err(ioFailure)?;
            value.writeObject(&mut output)?;
        }
        output.flush().map_err(ioFailure)
    }

    pub fn addNode<'a>(
        &mut self, id: i32, name: impl Into<Option<&'a str>>, parent: i32,
        length: i64, rank: impl Into<Option<&'a str>>,
    ) -> HtsResult<()> {
        let (Some(name), Some(rank)) = (name.into(), rank.into()) else {
            return Err(invalid("Passed a null argument to addNode()"));
        };
        if id == NULL_NODE {
            return Err(invalid("Passed invalid node ID to addNode()"));
        }
        if parent == NULL_NODE {
            return Err(invalid("Passed invalid parent ID to addNode()"));
        }
        if id == self.root {
            return Err(invalid("Tried to set root attributes using addNode()"));
        }

        // Preserve existing children. In particular, reassigning a parent
        // leaves the old link in place for checkStructure to diagnose.
        if let Some(node) = self.tree.getMut(&id) {
            node.setName(name);
            node.setParent(parent);
            node.setLength(length);
            node.setRank(rank);
        } else {
            let mut node = PSTreeNode::new();
            node.setName(name);
            node.setParent(parent);
            node.setLength(length);
            node.setRank(rank);
            self.tree.put(id, node);
        }
        if let Some(node) = self.tree.getMut(&parent) {
            node.addChild(id)?;
        } else {
            let mut node = PSTreeNode::new();
            node.addChild(id)?;
            self.tree.put(parent, node);
        }
        Ok(())
    }

    pub fn removeUnreachableNodes(&mut self) -> HtsResult<NodeIDs> {
        let reachable = self.traverse()?;
        let mut unreachable = NodeIDs::fromCollection(self.getNodeIDs()?)?;
        unreachable.removeAll(&reachable)?;
        // Even a connected tree is copied in the original, which can
        // change the table capacities and hence the next iteration order.
        self.retainNodes(&reachable)?;
        Ok(unreachable)
    }

    pub fn checkStructure(&mut self) -> HtsResult<()> {
        for (&id, node) in self.tree.entrySet() {
            for child in node.getChildren()? {
                let childNode = self.tree.get(&child).ok_or_else(||
                    badInput(format!("Malformed tree detected. Node {id} has non-existent child {child}"))
                )?;
                if childNode.getParent() != id {
                    return Err(badInput(format!(
                        "Malformed tree detected. Node {id} has child {child}, whose parent is {} instead of {id}",
                        childNode.getParent()
                    )));
                }
            }
            let parent = node.getParent();
            if parent != NULL_NODE {
                let parentNode = self.tree.get(&parent).ok_or_else(||
                    badInput(format!("Malformed tree detected. Node {id} has non-existent parent {parent}"))
                )?;
                if !parentNode.hasChild(id)? {
                    return Err(badInput(format!(
                        "Malformed tree detected. Node {id} has parent {parent}, which does not have child {id}"
                    )));
                }
            }
        }
        let unreachable = self.removeUnreachableNodes()?;
        let count = unreachable.size()?;
        if count != 0 {
            let list = Self::getAbbreviatedNodeListString(unreachable.iter()?);
            let size = self.tree.size();
            return Err(badInput(format!(
                "Malformed tree detected. Tree is disconnected. {count} of {size} nodes were unreachable: {list}"
            )));
        }
        Ok(())
    }

    fn traverse(&self) -> HtsResult<NodeIDs> {
        let mut queue = VecDeque::from([self.root]);
        let mut visited = NodeIDs::withCapacity(self.tree.size() as i32)?;
        while let Some(id) = queue.pop_front() {
            if visited.contains(id)? {
                return Err(badInput(format!(
                    "Tree contains a cycle. Attempted to visit node {id} twice during a breadth-first traversal."
                )));
            }
            let node = self.tree.get(&id).ok_or_else(||
                badInput(format!("Could not find node {id} while traversing the tree"))
            )?;
            queue.extend(node.getChildren()?);
            visited.add(id)?;
        }
        Ok(visited)
    }

    pub fn getLCA(&self, nodes: &[i32]) -> HtsResult<i32> {
        let Some((&first, rest)) = nodes.split_first() else {
            return Err(invalid("Queried lowest common ancestor of a null set"));
        };
        let mut common = self.getPathOf(first)?;
        // Retain first-path order and check every path, even if no common
        // node remains. Only membership is observed for subsequent paths.
        for &id in rest {
            let path: HashSet<_> = self.getPathOf(id)?.into_iter().collect();
            common.retain(|node| path.contains(node));
        }
        common.first().copied().ok_or_else(|| Failure(3,
            "org.broadinstitute.hellbender.exceptions.GATKException$ShouldNeverReachHereException: Could not find common ancester of node set.".into()
        ))
    }

    fn getNode(&self, id: i32, field: &str) -> HtsResult<&PSTreeNode> {
        self.tree.get(&id).ok_or_else(||
            invalid(format!("Could not get {field} of node id {id} because it does not exist"))
        )
    }

    pub fn getChildrenOf(&self, id: i32) -> HtsResult<impl Iterator<Item = i32> + '_> {
        self.getNode(id, "children")?.getChildren()
    }

    /// Edits affect the actual set only. As with the original collection,
    /// changing a child ID here does not modify another node's parent.
    pub fn getChildrenOfMut(&mut self, id: i32) -> HtsResult<&mut NodeIDs> {
        let node = self.tree.getMut(&id).ok_or_else(||
            invalid(format!("Could not get children of node id {id} because it does not exist"))
        )?;
        Ok(node.getChildrenMut())
    }

    pub fn getNodeIDs(&self) -> HtsResult<impl ExactSizeIterator<Item = i32> + '_> {
        Ok(self.tree.keySet().copied())
    }

    /// This is the backing map's key set, not retainNodes. It neither
    /// protects the root key nor repairs links when an entry is removed.
    pub fn getNodeIDsMut(&mut self) -> NodeIDKeySet<'_, PSTreeNode> {
        NodeIDKeySet::new(&mut self.tree)
    }

    pub fn getNameOf(&self, id: i32) -> HtsResult<Option<&str>> {
        Ok(self.getNode(id, "name")?.getName())
    }

    pub fn getParentOf(&self, id: i32) -> HtsResult<i32> {
        Ok(self.getNode(id, "parent")?.getParent())
    }

    pub fn getLengthOf(&self, id: i32) -> HtsResult<i64> {
        Ok(self.getNode(id, "length")?.getLength())
    }

    pub fn getRankOf(&self, id: i32) -> HtsResult<Option<&str>> {
        Ok(self.getNode(id, "rank")?.getRank())
    }

    pub fn hasNode(&self, id: i32) -> HtsResult<bool> {
        Ok(self.tree.containsKey(&id))
    }

    pub fn retainNodes(&mut self, idsToKeep: &NodeIDs) -> HtsResult<()> {
        if !idsToKeep.contains(self.root)? {
            return Err(invalid("Cannot remove root"));
        }
        let mut newTree = table(idsToKeep.size()? as i32)?;
        for (&id, info) in self.tree.entrySet() {
            if idsToKeep.contains(id)? {
                let mut newInfo = info.copy()?;
                for child in info.getChildren()? {
                    if !idsToKeep.contains(child)? {
                        newInfo.removeChild(child)?;
                    }
                }
                if !idsToKeep.contains(info.getParent())? {
                    newInfo.setParent(NULL_NODE);
                }
                newTree.put(id, newInfo);
            }
        }
        self.tree = newTree;
        Ok(())
    }

    fn getMutableNode(&mut self, id: i32, field: &str) -> HtsResult<&mut PSTreeNode> {
        self.tree.getMut(&id).ok_or_else(||
            invalid(format!("Could not set {field} of node id {id} because it does not exist"))
        )
    }

    pub fn setNameOf<'a>(&mut self, id: i32, name: impl Into<Option<&'a str>>) -> HtsResult<()> {
        let root = self.root;
        let node = self.getMutableNode(id, "name")?;
        let name = name.into().ok_or_else(|| invalid("Cannot set node name to null"))?;
        if id == root {
            return Err(invalid("Cannot set name of root"));
        }
        node.setName(name);
        Ok(())
    }

    pub fn setRankOf<'a>(&mut self, id: i32, rank: impl Into<Option<&'a str>>) -> HtsResult<()> {
        let root = self.root;
        let node = self.getMutableNode(id, "rank")?;
        let rank = rank.into().ok_or_else(|| invalid("Cannot set node rank to null"))?;
        if id == root {
            return Err(invalid("Cannot set rank of root"));
        }
        node.setRank(rank);
        Ok(())
    }

    pub fn setLengthOf(&mut self, id: i32, length: i64) -> HtsResult<()> {
        let root = self.root;
        // The original length setter reports the rank setter's diagnostics.
        let node = self.getMutableNode(id, "rank")?;
        if id == root {
            return Err(invalid("Cannot set rank of root"));
        }
        node.setLength(length);
        Ok(())
    }

    pub fn getPathOf(&self, mut id: i32) -> HtsResult<Vec<i32>> {
        let mut path = Vec::new();
        let mut visitedNodes = HashSet::new();
        while id != NULL_NODE {
            if !visitedNodes.insert(id) {
                return Err(badInput(format!("The tree contains a cycle at node {id}")));
            }
            let node = self.tree.get(&id).ok_or_else(||
                badInput(format!("Parent node {id} not found in tree while getting path"))
            )?;
            path.push(id);
            id = node.getParent();
        }
        Ok(path)
    }

    pub fn equals(&self, other: &Self) -> HtsResult<bool> {
        if self.root != other.root || self.tree.size() != other.tree.size() {
            return Ok(false);
        }
        for (&key, value) in self.tree.entrySet() {
            let Some(otherValue) = other.tree.get(&key) else {
                return Ok(false);
            };
            if !value.equals(otherValue)? {
                return Ok(false);
            }
        }
        Ok(true)
    }

    pub fn hashCode(&self) -> HtsResult<i32> {
        let mut result = self.root.wrapping_mul(31);
        for (&key, value) in self.tree.entrySet() {
            result = result.wrapping_add(key ^ value.hashCode()?);
        }
        Ok(result)
    }

    pub fn toString(&self) -> HtsResult<String> {
        Ok(Self::getAbbreviatedNodeListString(self.getNodeIDs()?))
    }
}

pub struct Serializer;

impl Serializer {
    pub fn write(&self, output: &mut impl Write, tree: &PSTree) -> HtsResult<()> {
        tree.serialize(output)
    }

    pub fn read(&self, input: &mut impl Read) -> HtsResult<PSTree> {
        PSTree::deserialize(input)
    }
}
