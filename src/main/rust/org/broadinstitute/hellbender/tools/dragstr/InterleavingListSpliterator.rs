//! Java stream reduction order. trySplit returns the odd subsequence as
//! the left input and retains the even subsequence on the right.
#![allow(non_snake_case)]
#[derive(Copy, Clone)]
struct InterleavingListSpliterator {
    next: usize,
    increment: usize,
    remaining: usize,
}
impl InterleavingListSpliterator {
    fn trySplit(&mut self) -> Option<Self> {
        if self.remaining < 2 {
            return None;
        }
        let start = self.next + self.increment;
        self.increment *= 2;
        let remaining = self.remaining / 2;
        self.remaining -= remaining;
        Some(Self {
            next: start,
            increment: self.increment,
            remaining,
        })
    }
    fn visit(mut self, target: usize, out: &mut Vec<usize>) {
        if self.remaining > target {
            if let Some(left) = self.trySplit() {
                left.visit(target, out);
                self.visit(target, out);
                return;
            }
        }
        out.extend((0..self.remaining).map(|i| self.next + self.increment * i));
    }
}
pub(crate) fn reduction_order(n: usize, threads: usize) -> Vec<usize> {
    let mut result = Vec::with_capacity(n);
    let threshold = (n / (threads.max(1) * 4)).max(1);
    InterleavingListSpliterator {
        next: 0,
        increment: 1,
        remaining: n,
    }
    .visit(threshold, &mut result);
    result
}
