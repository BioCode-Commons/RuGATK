//! SVLocatable's span and intrachromosomal predicate apply equally to
//! borrowed projections used by stratification and to retained calls.
use super::{ActiveCall, SVCallRecord, Type};

pub(crate) trait SVLocatable {
    fn getContigA(&self) -> &str;
    fn getPositionA(&self) -> i32;
    fn getContigB(&self) -> &str;
    fn getPositionB(&self) -> i32;
    fn getType(&self) -> Type;

    fn getLengthOnReference(&self) -> i32 {
        if !self.isIntrachromosomal() {
            return 0;
        }
        let (a, b) = (self.getPositionA(), self.getPositionB());
        a.max(b).wrapping_sub(a.min(b)).wrapping_add(1)
    }
    fn isIntrachromosomal(&self) -> bool {
        self.getContigA() == self.getContigB()
    }
}
impl SVLocatable for ActiveCall {
    fn getContigA(&self) -> &str {
        self.site.getContig()
    }
    fn getPositionA(&self) -> i32 {
        self.site.getStart()
    }
    fn getContigB(&self) -> &str {
        &self.contigB
    }
    fn getPositionB(&self) -> i32 {
        self.positionB
    }
    fn getType(&self) -> Type {
        self.svType
    }
}
impl SVLocatable for SVCallRecord<'_> {
    fn getContigA(&self) -> &str {
        self.contigA
    }
    fn getPositionA(&self) -> i32 {
        self.positionA
    }
    fn getContigB(&self) -> &str {
        &self.contigB
    }
    fn getPositionB(&self) -> i32 {
        self.positionB
    }
    fn getType(&self) -> Type {
        self.svType
    }
}
