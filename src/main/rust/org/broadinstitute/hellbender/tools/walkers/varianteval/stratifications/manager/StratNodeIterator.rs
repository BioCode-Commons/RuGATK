//! Preorder over the root, then the complete subtree of each child in turn.
use super::strat_node::StratNode;

pub(super) struct StratNodeIterator<'a> {
    current: Option<StratNode<'a>>,
    // Keep just the active path. No iterators are built for future siblings.
    pending: Vec<(StratNode<'a>, usize)>,
}

impl<'a> StratNodeIterator<'a> {
    pub(super) fn new(root: StratNode<'a>, depth: usize) -> Self {
        Self {
            current: Some(root),
            pending: Vec::with_capacity(depth),
        }
    }
}

impl<'a> Iterator for StratNodeIterator<'a> {
    type Item = StratNode<'a>;

    fn next(&mut self) -> Option<Self::Item> {
        let node = self.current.take()?;
        if !node.isLeaf() {
            self.pending.push((node, 0));
        }
        while let Some((parent, index)) = self.pending.last_mut() {
            if let Some(child) = parent.getSubnodes().nth(*index) {
                *index += 1;
                self.current = Some(child);
                break;
            }
            self.pending.pop();
        }
        Some(node)
    }
}
