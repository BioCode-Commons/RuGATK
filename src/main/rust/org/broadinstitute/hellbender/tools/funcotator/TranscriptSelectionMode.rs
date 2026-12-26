use super::gencode::Tx;
use std::{
    cmp::{Ordering, Reverse},
    collections::HashSet,
};
pub(super) struct Selection {
    pub user: HashSet<String>,
    pub prefer_mane: bool,
    pub best_effect: bool,
    pub splice_window: i32,
}
impl Selection {
    pub fn compare(&self, a: &Tx, b: &Tx, position: i32) -> Ordering {
        let user = |t: &Tx| {
            !self
                .user
                .contains(t.id.split('.').next().unwrap_or_default())
        };
        let mane = |t: &Tx| self.prefer_mane && !t.mane;
        let severity = |t: &Tx| t.classification(position, self.splice_window);
        let common = |t: &Tx| (!t.coding, t.level, t.appris);
        user(a)
            .cmp(&user(b))
            .then_with(|| {
                if self.best_effect {
                    severity(a).cmp(&severity(b))
                } else {
                    Ordering::Equal
                }
            })
            .then_with(|| mane(a).cmp(&mane(b)))
            .then_with(|| common(a).cmp(&common(b)))
            .then_with(|| {
                if self.best_effect {
                    Ordering::Equal
                } else {
                    severity(a).cmp(&severity(b))
                }
            })
            .then_with(|| Reverse(a.length).cmp(&Reverse(b.length)))
            .then_with(|| a.id.cmp(&b.id))
    }
}
