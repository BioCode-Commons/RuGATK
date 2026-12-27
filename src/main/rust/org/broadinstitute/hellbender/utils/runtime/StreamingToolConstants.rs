//! Wire constants shared with the streaming tool's companion process.

pub const STREAMING_ACK_MESSAGE: &str = "ack";
pub const STREAMING_NCK_MESSAGE: &str = "nck";
pub const STREAMING_NCK_WITH_MESSAGE_MESSAGE: &str = "nkm";
pub const STREAMING_ACK_MESSAGE_SIZE: usize = 3;
pub const STREAMING_NCK_WITH_MESSAGE_MESSAGE_LEN_SIZE: usize = 4;
pub const STREAMING_NCK_WITH_MESSAGE_MAX_MESSAGE_LENGTH: usize = 9999;
