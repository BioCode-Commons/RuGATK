#![allow(non_snake_case)]
pub struct AssemblyRegionArgumentCollection {
    pub minAssemblyRegionSize: i32,
    pub maxAssemblyRegionSize: i32,
    pub assemblyRegionPadding: i32,
    pub maxReadsPerAlignmentStart: i32,
    pub activeProbThreshold: f64,
    pub maxProbPropagationDistance: i32,
}
impl Default for AssemblyRegionArgumentCollection {
    fn default() -> Self {
        Self {
            minAssemblyRegionSize: 50,
            maxAssemblyRegionSize: 300,
            assemblyRegionPadding: 100,
            maxReadsPerAlignmentStart: 50,
            activeProbThreshold: 0.002,
            maxProbPropagationDistance: 50,
        }
    }
}
