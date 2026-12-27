#![allow(non_snake_case)]
pub const DEFAULT_READSHARD_SIZE: i32 = 5000;
pub const DEFAULT_READSHARD_PADDING_SIZE: i32 = 100;
pub struct AssemblyRegionReadShardArgumentCollection {
    pub readShardSize: i32,
    pub readShardPadding: i32,
}
impl Default for AssemblyRegionReadShardArgumentCollection {
    fn default() -> Self {
        Self {
            readShardSize: DEFAULT_READSHARD_SIZE,
            readShardPadding: DEFAULT_READSHARD_PADDING_SIZE,
        }
    }
}
