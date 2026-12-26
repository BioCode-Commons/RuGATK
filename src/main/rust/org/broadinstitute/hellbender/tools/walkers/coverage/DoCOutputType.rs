//! Output names and enum order from DoCOutputType.java.
#![allow(non_snake_case, non_camel_case_types)]
#[derive(Clone, Copy, Debug, Eq, PartialEq, Ord, PartialOrd)]
pub(crate) enum Partition {
    readgroup, sample, library, platform, center,
    sample_by_platform, sample_by_center, sample_by_platform_by_center,
}

pub(crate) const PARTITIONS: [Partition; 8] = [
    Partition::readgroup, Partition::sample, Partition::library, Partition::platform,
    Partition::center, Partition::sample_by_platform, Partition::sample_by_center,
    Partition::sample_by_platform_by_center,
];

#[derive(Clone, Copy, Debug, Eq, PartialEq, Ord, PartialOrd)]
pub(crate) enum Aggregation {
    locus, interval, gene, cumulative,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq, Ord, PartialOrd)]
pub(crate) enum FileType {
    summary, statistics, coverage_counts, coverage_proportions,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq, Ord, PartialOrd)]
pub(crate) struct DoCOutputType {
    pub(crate) partition: Option<Partition>,
    pub(crate) aggregation: Aggregation,
    pub(crate) fileType: FileType,
}

impl DoCOutputType {
    pub(crate) fn getFilePath(self, baseName: &str) -> String {
        let Some(partition) = self.partition else {
            return baseName.to_owned();
        };
        if baseName.trim_matches(|c| c <= ' ') == "/dev/null" {
            return "/dev/null".to_owned();
        }
        let partitionType = if partition == Partition::readgroup {
            "read_group".to_owned()
        } else {
            format!("{partition:?}")
        };
        if matches!(self.fileType, FileType::coverage_counts | FileType::coverage_proportions)
            || matches!(self.aggregation, Aggregation::interval | Aggregation::gene)
        {
            format!("{baseName}.{partitionType}_{:?}_{:?}", self.aggregation, self.fileType)
        } else {
            format!("{baseName}.{partitionType}_{:?}", self.fileType)
        }
    }
}
