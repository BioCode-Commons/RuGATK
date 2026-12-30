//! Associate decoded CRAM records with Disq's physical container splits.
//! Header-only iteration uses RuHTSJDK, retaining no compressed slice data.
use crate::{failure::{Failure, HtsResult}, variant_walker::native::user};
use ruhtsjdk::htsjdk::samtools::cram::{
    build::CramContainerHeaderIterator,
    io::InputStreamUtils,
};
use ruhtsjdk::htsjdk::samtools::seekablestream::SeekableFileStream;
use std::{collections::VecDeque, path::Path};

pub(super) struct CramRecordPartitions {
    containers: VecDeque<(usize, usize)>,
}
impl CramRecordPartitions {
    pub(super) fn open(path: &Path, split: u64, count: usize) -> HtsResult<Self> {
        let input = InputStreamUtils::fromSeekable(SeekableFileStream::new(path).map_err(user)?);
        let mut headers = CramContainerHeaderIterator::new(input).map_err(user)?;
        let mut containers = VecDeque::new();
        while let Some(container) = headers.next() {
            let container = container.map_err(user)?;
            if container.isEOF() { break; }
            let offset = u64::try_from(container.getContainerByteOffset()).map_err(user)?;
            let records = usize::try_from(container.getContainerHeader().getNumberOfRecords()).map_err(user)?;
            if records != 0 {
                // Disq ceilings each split boundary to the next container;
                // a container at the boundary belongs to the following split.
                let partition = ((offset / split) as usize).min(count - 1);
                containers.push_back((partition, records));
            }
        }
        headers.close().map_err(user)?;
        Ok(Self { containers })
    }

    pub(super) fn next_partition(&mut self) -> HtsResult<usize> {
        let Some((partition, remaining)) = self.containers.front_mut() else {
            return Err(Failure(3, "CRAM decoded record count exceeds its container headers.".into()));
        };
        let partition = *partition;
        *remaining -= 1;
        if *remaining == 0 { self.containers.pop_front(); }
        Ok(partition)
    }

    pub(super) fn finish(self) -> HtsResult<()> {
        if self.containers.is_empty() { Ok(()) } else {
            Err(Failure(3, "CRAM decoded record count differs from its container headers.".into()))
        }
    }
}
