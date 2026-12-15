//! Repeat counts at read boundaries used by DRAGstr PairHMM scoring.
#![allow(non_snake_case)]
use crate::{
    pairhmm_input_score_imputator::PairHMMRead,
    reference_types::{Failure, HtsResult},
};
use jni::{objects::JIntArray, JNIEnv};

pub struct DragstrReadSTRAnalyzer {
    repeatsByPeriodAndPosition: Vec<Vec<i32>>,
    periodWithMostRepeats: Vec<i32>,
}
fn outside() -> Failure {
    Failure(
        3,
        "java.lang.IllegalArgumentException: cannot query outside requested boundaries".into(),
    )
}

impl DragstrReadSTRAnalyzer {
    pub fn ofRead(read: &mut PairHMMRead<'_, '_>, maxPeriod: i32) -> HtsResult<Self> {
        let bases = read.0.getBasesNoCopy()?;
        Self::of(read.0.env, &bases, maxPeriod)
    }
    pub fn of(env: &mut JNIEnv, bases: &[u8], maxPeriod: i32) -> HtsResult<Self> {
        if maxPeriod <= 0 {
            return Err(Failure(
                3,
                "java.lang.IllegalArgumentException: the input max period must be 1 or greater"
                    .into(),
            ));
        }
        if bases.is_empty() {
            return Err(Failure(
                3,
                "java.lang.ArrayIndexOutOfBoundsException: Index -1 out of bounds for length 0"
                    .into(),
            ));
        }
        let mut result = Self {
            repeatsByPeriodAndPosition: vec![vec![0; bases.len()]; maxPeriod as usize],
            periodWithMostRepeats: vec![1; bases.len()],
        };
        result.analyzeBases(env, bases)?;
        Ok(result)
    }
    pub fn numberOfRepeats(&self, position: i32, period: i32) -> HtsResult<i32> {
        if period <= 0 || period as usize > self.repeatsByPeriodAndPosition.len() {
            return Ok(0);
        }
        self.repeatsByPeriodAndPosition[period as usize - 1]
            .get(position as usize)
            .copied()
            .ok_or_else(outside)
    }
    pub fn mostRepeatedPeriod(&self, position: i32) -> HtsResult<i32> {
        self.periodWithMostRepeats.get(position as usize).copied().ok_or_else(|| Failure(3,format!("java.lang.IllegalArgumentException: cannot query outside requested boundaries [0, {}): {position}",self.periodWithMostRepeats.len())))
    }
    pub fn numberOfMostRepeats(&self, position: i32) -> HtsResult<i32> {
        let period = self
            .periodWithMostRepeats
            .get(position as usize)
            .ok_or_else(outside)?;
        Ok(self.repeatsByPeriodAndPosition[*period as usize - 1][position as usize])
    }
    fn analyzeBases(&mut self, env: &mut JNIEnv, bases: &[u8]) -> HtsResult<()> {
        let rows = &mut self.repeatsByPeriodAndPosition;
        Self::calculateRepeatsForPeriodOne(bases, &mut rows[0]);
        let mut run = vec![0; bases.len() + 1];
        let mut heap = vec![0; rows.len() + 1];
        let array = env.auto_local(env.new_int_array(heap.len() as i32)?);
        for (idx, row) in rows.iter_mut().enumerate().skip(1) {
            Self::calculateRepeatsForPeriodTwoAndAbove(
                env,
                bases,
                idx + 1,
                &mut run,
                &mut heap,
                &array,
                row,
            )?;
        }
        // A tie keeps the shorter period.
        let mut most = rows[0].clone();
        for (idx, row) in rows.iter().enumerate().skip(1) {
            for (pos, &count) in row.iter().enumerate() {
                if count > most[pos] {
                    most[pos] = count;
                    self.periodWithMostRepeats[pos] = idx as i32 + 1;
                }
            }
        }
        Ok(())
    }
    fn calculateRepeatsForPeriodTwoAndAbove(
        env: &mut JNIEnv,
        bases: &[u8],
        period: usize,
        run: &mut [i32],
        heap: &mut [i32],
        array: &JIntArray,
        output: &mut [i32],
    ) -> HtsResult<()> {
        let n = bases.len();
        if n < period {
            output.fill(0);
            return Ok(());
        }
        run[n - period + 1..n].fill(0);
        run[n - period] = 1;
        let (mut carry, mut matched) = (1, 0);
        for p in (0..n - period).rev() {
            if bases[p] == bases[p + period] {
                matched += 1;
                if matched == period {
                    carry += 1;
                    matched = 0;
                }
            } else {
                carry = 1;
                matched = 0;
            }
            run[p] = carry;
        }
        for cycle in 0..period {
            let mut p = cycle;
            while p < n {
                let count = run[p];
                for _ in 1..count {
                    p += period;
                    run[p] = count;
                }
                p += period;
            }
        }
        if run[0] > 1 {
            run[0] -= 1;
        }
        let size = period + 1;
        heap[..size].fill(0);
        heap[0] = run[0];
        let mut current = heap[0];
        let stop = period.min(n - 1);
        for p in 0..stop {
            heap[p + 1] = run[p + 1];
            current = current.max(heap[p + 1]);
            output[p] = current;
            Self::fixHeap(&mut heap[..size], p + 1);
        }
        // One extra run to the right of the read, as in the Java sliding window.
        run[n] = 1;
        for (out, p) in (stop..n).enumerate() {
            let old = run[out];
            let next = run[p + 1];
            if next != old {
                env.set_int_array_region(array, 0, heap)?;
                let idx = env
                    .call_static_method(
                        "org/apache/commons/lang3/ArrayUtils",
                        "indexOf",
                        "([II)I",
                        &[array.into(), old.into()],
                    )?
                    .i()?;
                if idx < 0 {
                    return Err(Failure(3,format!("java.lang.ArrayIndexOutOfBoundsException: Index -1 out of bounds for length {}",heap.len())));
                }
                heap[idx as usize] = next;
                Self::fixHeap(&mut heap[..size], idx as usize);
                current = heap[0];
            }
            output[p] = current;
        }
        Ok(())
    }
    fn fixHeap(heap: &mut [i32], idx: usize) {
        if idx == 0 || heap[(idx - 1) / 2] > heap[idx] {
            Self::fixHeapDown(heap, idx);
        } else {
            Self::fixHeapUp(heap, idx);
        }
    }
    fn fixHeapUp(heap: &mut [i32], mut idx: usize) {
        let value = heap[idx];
        while idx > 0 {
            let parent = (idx - 1) / 2;
            if heap[parent] >= value {
                break;
            }
            heap[idx] = heap[parent];
            idx = parent;
        }
        heap[idx] = value;
    }
    fn fixHeapDown(heap: &mut [i32], mut idx: usize) {
        let value = heap[idx];
        while idx * 2 + 1 < heap.len() {
            let left = idx * 2 + 1;
            let right = left + 1;
            let child = if right < heap.len() && heap[right] > heap[left] {
                right
            } else {
                left
            };
            if heap[child] <= value {
                break;
            }
            heap[idx] = heap[child];
            idx = child;
        }
        heap[idx] = value;
    }
    fn calculateRepeatsForPeriodOne(bases: &[u8], output: &mut [i32]) {
        let last = bases.len() - 1;
        output[last] = 1;
        for p in (0..last).rev() {
            output[p] = if bases[p] == bases[p + 1] {
                output[p + 1] + 1
            } else {
                1
            };
        }
        let mut prev = output[0];
        for p in 1..bases.len() {
            if bases[p] == bases[p - 1] {
                output[p] = prev;
            } else {
                if prev < output[p] {
                    output[p - 1] = output[p];
                }
                prev = output[p];
            }
        }
    }
}
