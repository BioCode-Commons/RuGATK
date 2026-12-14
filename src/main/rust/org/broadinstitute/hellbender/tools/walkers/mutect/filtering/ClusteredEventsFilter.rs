//! ClusteredEventsFilter.isArtifact after the release JDK stream takes the ECNTH maximum.
#![allow(non_snake_case)]

pub fn isArtifact(
    maximumHaplotypeEvents: i32,
    maxEventsInHaplotype: i32,
    regionEventCounts: i32,
    maxEventsInRegion: i32,
) -> bool {
    maximumHaplotypeEvents > maxEventsInHaplotype || regionEventCounts > maxEventsInRegion
}
