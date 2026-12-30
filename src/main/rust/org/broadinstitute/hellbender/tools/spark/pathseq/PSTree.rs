//! Taxonomy tree, native serialization, and bounded diagnostic formatting.
use std::fmt::Write;

/// Iterate in the caller's set order, including a possible null entry.
/// The original formatter stops after twenty items without an ellipsis.
#[allow(non_snake_case)]
pub fn getAbbreviatedNodeListString<T: Into<Option<i32>>>(
    nodes: impl IntoIterator<Item = T>,
) -> String {
    let mut text = String::from("[");
    for (i, node) in nodes.into_iter().take(20).enumerate() {
        if i != 0 {
            text.push_str(", ");
        }
        match node.into() {
            Some(value) => write!(text, "{value}").expect("writing into String cannot fail"),
            None => text.push_str("null"),
        }
    }
    text.push(']');
    text
}

use crate::{
    failure::{Failure, HtsResult},
    ps_tree_node::PSTreeNode,
    sv_aligned_assembly::{readCount, readInt},
    sv_read_metadata::KryoOutput,
    user_exception::UserException,
};
use rupicard_jdk::java::util::hash_map::ComparableHashMap;
use std::{
    collections::{HashSet, VecDeque},
    io::{self, Read, Write as IoWrite},
};
pub const NULL_NODE: i32 = 0;
pub struct PSTree {
    root: i32,
    tree: ComparableHashMap<i32, PSTreeNode>,
}
fn argument(ok: bool, message: impl Into<String>) -> HtsResult<()> {
    if ok {
        Ok(())
    } else {
        Err(Failure(
            3,
            format!("java.lang.IllegalArgumentException: {}", message.into()),
        ))
    }
}
#[allow(non_snake_case)]
impl PSTree {
    pub fn new(rootId: i32) -> Self {
        let mut node = PSTreeNode::new();
        node.setName(Some("root".into()));
        node.setRank(Some("root".into()));
        let mut tree = ComparableHashMap::new();
        tree.put(rootId, node);
        Self { root: rootId, tree }
    }
    pub fn getRoot(&self) -> i32 {
        self.root
    }
    pub fn addNode(
        &mut self,
        id: i32,
        name: Option<&str>,
        parent: i32,
        length: i64,
        rank: Option<&str>,
    ) -> HtsResult<()> {
        argument(
            name.is_some() && rank.is_some(),
            "Passed a null argument to addNode()",
        )?;
        argument(id != NULL_NODE, "Passed invalid node ID to addNode()")?;
        argument(parent != NULL_NODE, "Passed invalid parent ID to addNode()")?;
        argument(
            self.root != id,
            "Tried to set root attributes using addNode()",
        )?;
        if !self.tree.containsKey(&id) {
            self.tree.put(id, PSTreeNode::new());
        }
        let node = self.tree.getMut(&id).expect("node inserted");
        node.setName(name.map(str::to_owned));
        node.setRank(rank.map(str::to_owned));
        node.setParent(parent);
        node.setLength(length);
        if !self.tree.containsKey(&parent) {
            self.tree.put(parent, PSTreeNode::new());
        }
        self.tree
            .getMut(&parent)
            .expect("parent inserted")
            .addChild(id);
        Ok(())
    }
    fn traverse(&self) -> HtsResult<ComparableHashMap<i32, ()>> {
        let mut queue = VecDeque::from([self.root]);
        let mut visited = ComparableHashMap::withCapacity(self.tree.size() as i32)
            .map_err(|e| Failure(3, e.message()))?;
        while let Some(id) = queue.pop_front() {
            if visited.containsKey(&id) {
                return Err(UserException::BadInput(format!("Tree contains a cycle. Attempted to visit node {id} twice during a breadth-first traversal.")));
            }
            let node = self.tree.get(&id).ok_or_else(|| {
                UserException::BadInput(format!(
                    "Could not find node {id} while traversing the tree"
                ))
            })?;
            queue.extend(node.getChildren());
            visited.put(id, ());
        }
        Ok(visited)
    }
    /// Return removed IDs in the original HashSet(Collection) iteration order.
    pub fn removeUnreachableNodes(&mut self) -> HtsResult<Vec<i32>> {
        let reachable = self.traverse()?;
        let capacity = ((self.tree.size() as f32 / 0.75) as i32 + 1).max(16);
        let mut unreachable =
            ComparableHashMap::withCapacity(capacity).map_err(|e| Failure(3, e.message()))?;
        for &id in self.tree.keySet() {
            unreachable.put(id, ());
        }
        // AbstractSet.removeAll chooses ordinary removal when this set is larger.
        // Preserve that choice, since iterator removal retains HashMap tree-bin order.
        if unreachable.size() > reachable.size() {
            for id in reachable.keySet() {
                unreachable.remove(id);
            }
        } else {
            let mut keys = unreachable.keyIterator();
            while let Some(id) = keys.next() {
                if reachable.containsKey(&id) {
                    keys.remove();
                }
            }
        }
        let retained = reachable.keySet().copied().collect();
        self.retainNodes(&retained)?;
        Ok(unreachable.keySet().copied().collect())
    }
    pub fn checkStructure(&mut self) -> HtsResult<()> {
        for (&id, node) in self.tree.entrySet() {
            for child in node.getChildren() {
                let n = self.tree.get(&child).ok_or_else(|| {
                    UserException::BadInput(format!(
                        "Malformed tree detected. Node {id} has non-existent child {child}"
                    ))
                })?;
                if n.getParent() != id {
                    return Err(UserException::BadInput(format!("Malformed tree detected. Node {id} has child {child}, whose parent is {} instead of {id}", n.getParent())));
                }
            }
            let parent = node.getParent();
            if parent != NULL_NODE {
                let n = self.tree.get(&parent).ok_or_else(|| {
                    UserException::BadInput(format!(
                        "Malformed tree detected. Node {id} has non-existent parent {parent}"
                    ))
                })?;
                if !n.getChildren().contains(&id) {
                    return Err(UserException::BadInput(format!("Malformed tree detected. Node {id} has parent {parent}, which does not have child {id}")));
                }
            }
        }
        let unreachable = self.removeUnreachableNodes()?;
        if !unreachable.is_empty() {
            return Err(UserException::BadInput(format!("Malformed tree detected. Tree is disconnected. {} of {} nodes were unreachable: {}", unreachable.len(), self.tree.size(), getAbbreviatedNodeListString(unreachable))));
        }
        Ok(())
    }
    pub fn getLCA(&self, nodes: &[i32]) -> HtsResult<i32> {
        argument(
            !nodes.is_empty(),
            "Queried lowest common ancestor of a null set",
        )?;
        let paths = nodes
            .iter()
            .map(|&n| self.getPathOf(n))
            .collect::<HtsResult<Vec<_>>>()?;
        paths[0]
            .iter()
            .find(|n| paths[1..].iter().all(|p| p.contains(n)))
            .copied()
            .ok_or_else(|| Failure(3, "Could not find common ancester of node set.".into()))
    }
    fn node(&self, id: i32, action: &str) -> HtsResult<&PSTreeNode> {
        self.tree.get(&id).ok_or_else(|| Failure(3, format!("java.lang.IllegalArgumentException: Could not get {action} of node id {id} because it does not exist")))
    }
    pub fn getChildrenOf(&self, id: i32) -> HtsResult<Vec<i32>> {
        Ok(self.node(id, "children")?.getChildren())
    }
    pub fn getNodeIDs(&self) -> Vec<i32> {
        self.tree.keySet().copied().collect()
    }
    pub fn getNameOf(&self, id: i32) -> HtsResult<Option<&str>> {
        Ok(self.node(id, "name")?.getName())
    }
    pub fn getParentOf(&self, id: i32) -> HtsResult<i32> {
        Ok(self.node(id, "parent")?.getParent())
    }
    pub fn getLengthOf(&self, id: i32) -> HtsResult<i64> {
        Ok(self.node(id, "length")?.getLength())
    }
    pub fn getRankOf(&self, id: i32) -> HtsResult<Option<&str>> {
        Ok(self.node(id, "rank")?.getRank())
    }
    pub fn hasNode(&self, id: i32) -> bool {
        self.tree.containsKey(&id)
    }
    pub fn retainNodes(&mut self, keep: &HashSet<i32>) -> HtsResult<()> {
        argument(keep.contains(&self.root), "Cannot remove root")?;
        let mut newTree = ComparableHashMap::withCapacity(keep.len() as i32)
            .map_err(|e| Failure(3, e.message()))?;
        for (&id, node) in self.tree.entrySet() {
            if keep.contains(&id) {
                let mut copy = node.copy();
                for child in node.getChildren() {
                    if !keep.contains(&child) {
                        copy.removeChild(child);
                    }
                }
                if !keep.contains(&node.getParent()) {
                    copy.setParent(NULL_NODE);
                }
                newTree.put(id, copy);
            }
        }
        self.tree = newTree;
        Ok(())
    }
    pub fn setNameOf(&mut self, id: i32, name: Option<&str>) -> HtsResult<()> {
        argument(
            self.hasNode(id),
            format!("Could not set name of node id {id} because it does not exist"),
        )?;
        argument(name.is_some(), "Cannot set node name to null")?;
        argument(id != self.root, "Cannot set name of root")?;
        self.tree
            .getMut(&id)
            .unwrap()
            .setName(name.map(str::to_owned));
        Ok(())
    }
    pub fn setRankOf(&mut self, id: i32, rank: Option<&str>) -> HtsResult<()> {
        argument(
            self.hasNode(id),
            format!("Could not set rank of node id {id} because it does not exist"),
        )?;
        argument(rank.is_some(), "Cannot set node rank to null")?;
        argument(id != self.root, "Cannot set rank of root")?;
        self.tree
            .getMut(&id)
            .unwrap()
            .setRank(rank.map(str::to_owned));
        Ok(())
    }
    pub fn setLengthOf(&mut self, id: i32, length: i64) -> HtsResult<()> {
        argument(
            self.hasNode(id),
            format!("Could not set rank of node id {id} because it does not exist"),
        )?;
        argument(id != self.root, "Cannot set rank of root")?;
        self.tree.getMut(&id).unwrap().setLength(length);
        Ok(())
    }
    pub fn getPathOf(&self, mut id: i32) -> HtsResult<Vec<i32>> {
        let mut visited = HashSet::new();
        let mut path = Vec::new();
        while id != NULL_NODE {
            if !visited.insert(id) {
                return Err(UserException::BadInput(format!(
                    "The tree contains a cycle at node {id}"
                )));
            }
            let n = self.tree.get(&id).ok_or_else(|| {
                UserException::BadInput(format!(
                    "Parent node {id} not found in tree while getting path"
                ))
            })?;
            path.push(id);
            id = n.getParent();
        }
        Ok(path)
    }
    pub fn equals(&self, other: &Self) -> bool {
        self.root == other.root
            && self.tree.size() == other.tree.size()
            && self
                .tree
                .entrySet()
                .all(|(id, n)| other.tree.get(id).is_some_and(|m| n.equals(m)))
    }
    pub fn hashCode(&self) -> i32 {
        self.root.wrapping_mul(31).wrapping_add(
            self.tree
                .entrySet()
                .fold(0i32, |s, (id, n)| s.wrapping_add(id ^ n.hashCode())),
        )
    }
    pub fn toString(&self) -> String {
        getAbbreviatedNodeListString(self.getNodeIDs())
    }
    pub(crate) fn serialize<W: IoWrite>(&self, out: &mut KryoOutput<W>) -> io::Result<()> {
        out.writeString(Some(&self.root.to_string()))?;
        out.writeInt(crate::sv_aligned_assembly::javaLength(self.tree.size())?)?;
        for (id, node) in self.tree.entrySet() {
            out.writeInt(*id)?;
            node.serialize(out)?;
        }
        Ok(())
    }
    pub(crate) fn deserialize(input: &mut impl Read) -> HtsResult<Self> {
        let root = crate::ps_taxonomy_database::readTaxId(input)?;
        let count = readCount(input)?;
        let mut tree = ComparableHashMap::withCapacity(count as i32).expect("nonnegative count");
        for _ in 0..count {
            let id = readInt(input)?;
            tree.put(id, PSTreeNode::deserialize(input)?);
        }
        Ok(Self { root, tree })
    }
}

#[cfg(test)]
mod taxonomy_tests {
    use super::*;
    #[test]
    fn taxonomy_tree_paths_lca_mutation_and_invalid_parent_links() {
        let mut tree = PSTree::new(1);
        tree.addNode(4, Some("child"), 2, 17, Some("species"))
            .unwrap();
        tree.addNode(2, Some("parent"), 1, 0, Some("genus"))
            .unwrap();
        tree.addNode(3, Some("sibling"), 1, 0, Some("genus"))
            .unwrap();
        tree.checkStructure().unwrap();
        assert_eq!(tree.getPathOf(4).unwrap(), [4, 2, 1]);
        assert_eq!(tree.getLCA(&[4, 3]).unwrap(), 1);
        assert!(tree
            .addNode(1, Some("new root"), 1, 0, Some("root"))
            .is_err());
        assert!(tree.setNameOf(1, Some("new root")).is_err());
        tree.addNode(4, Some("changed"), 3, 18, Some("species"))
            .unwrap();
        assert!(tree.checkStructure().is_err());
    }
    #[test]
    fn taxonomy_disconnected_diagnostic_matches_gatk47_hashset_order() {
        // Observed with the original GATK 4.7 PSTree, including its post-pruning count.
        let mut tree = PSTree::new(1);
        for k in (0..25).rev() {
            tree.addNode(
                1000 + k,
                Some("node"),
                1000 + (k + 1) % 25,
                0,
                Some("species"),
            )
            .unwrap();
        }
        assert_eq!(tree.checkStructure().unwrap_err().1,
            "Bad input: Malformed tree detected. Tree is disconnected. 25 of 1 nodes were unreachable: [1024, 1000, 1001, 1002, 1003, 1004, 1005, 1006, 1007, 1008, 1009, 1010, 1011, 1012, 1013, 1014, 1015, 1016, 1017, 1018]");
    }
    #[test]
    fn taxonomy_existing_abbreviated_formatter_keeps_original_contract() {
        assert_eq!(
            getAbbreviatedNodeListString([Some(2), None, Some(-1)]),
            "[2, null, -1]"
        );
        assert_eq!(
            getAbbreviatedNodeListString(0..22),
            (0..20)
                .map(|v| v.to_string())
                .collect::<Vec<_>>()
                .join(", ")
                .chars()
                .fold(String::from("["), |mut s, c| {
                    s.push(c);
                    s
                })
                + "]"
        );
    }
}
