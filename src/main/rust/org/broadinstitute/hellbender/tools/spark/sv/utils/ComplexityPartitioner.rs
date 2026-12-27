//! Stable partition assignment in descending order of read complexity.
#![allow(non_snake_case)]
use crate::failure::{Failure, HtsResult};

pub struct ComplexityPartitioner {
    partitions: Vec<usize>,
}

impl ComplexityPartitioner {
    pub fn new(complexities: &[i32]) -> Self {
        let mut tags: Vec<_> = (0..complexities.len()).collect();
        // Arrays.sort(Integer[], Comparator) is stable. Within a tie the
        // smaller interval ID retains its lower partition number.
        tags.sort_by(|&a, &b| complexities[b].cmp(&complexities[a]));
        let mut partitions = vec![0; tags.len()];
        for (partition, tag) in tags.into_iter().enumerate() {
            partitions[tag] = partition;
        }
        Self { partitions }
    }
    pub fn numPartitions(&self) -> usize {
        self.partitions.len()
    }
    pub fn getPartition(&self, key: i32) -> HtsResult<usize> {
        self.partitions.get(key as usize).copied().ok_or_else(|| Failure(
            3, format!("java.lang.ArrayIndexOutOfBoundsException: Index {key} out of bounds for length {}", self.partitions.len())
        ))
    }
}
