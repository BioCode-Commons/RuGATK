use super::Tx;
#[derive(Clone, Copy)]
pub(super) struct FlankSettings {
    pub five_prime: i32,
    pub three_prime: i32,
}
impl FlankSettings {
    pub(super) fn max(&self) -> i32 {
        self.five_prime.max(self.three_prime)
    }
    pub(super) fn classify(&self, tx: &Tx, start: i32, end: i32) -> Option<&'static str> {
        let left = end < tx.start;
        let distance = if left { tx.start - end } else { start - tx.end };
        if distance <= 0 {
            return None;
        }
        if left != tx.reverse {
            (distance <= self.five_prime).then_some("FIVE_PRIME_FLANK")
        } else {
            (distance <= self.three_prime).then_some("THREE_PRIME_FLANK")
        }
    }
}
