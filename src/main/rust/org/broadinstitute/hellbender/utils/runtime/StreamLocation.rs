//! Declaration order determines the order of stdin sources and output sinks.
#[derive(Copy, Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum StreamLocation {
    Buffer,
    File,
    Standard,
}
