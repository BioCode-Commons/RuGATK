use ruhtsjdk::htsjdk::variant::variantcontext::JexlVCMatchExp;
use std::cmp::Ordering;

pub(super) struct SortableJexlVCMatchExp(pub JexlVCMatchExp);

impl SortableJexlVCMatchExp {
    pub(super) fn compareTo(&self, other: &Self) -> Ordering {
        // The Java TreeSet orders names by UTF-16 code unit.
        self.0
            .name()
            .encode_utf16()
            .cmp(other.0.name().encode_utf16())
    }
}
