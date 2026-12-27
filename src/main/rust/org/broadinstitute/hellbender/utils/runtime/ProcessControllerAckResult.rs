//! Positive and negative acknowledgements from a streaming tool.
#![allow(non_snake_case)]

use crate::streaming_tool_constants::{
    STREAMING_ACK_MESSAGE, STREAMING_NCK_MESSAGE, STREAMING_NCK_WITH_MESSAGE_MESSAGE,
};

#[derive(Debug)]
pub struct ProcessControllerAckResult {
    isPositiveAck: bool,
    message: Option<String>,
}

impl ProcessControllerAckResult {
    pub fn new(isPositiveAck: bool) -> Self {
        Self {
            isPositiveAck,
            message: None,
        }
    }

    pub fn withMessage(nckMessage: Option<String>) -> Self {
        Self {
            isPositiveAck: false,
            message: nckMessage,
        }
    }

    pub fn isPositiveAck(&self) -> bool {
        self.isPositiveAck
    }

    pub fn hasMessage(&self) -> bool {
        !self.isPositiveAck() && self.message.as_ref().is_some_and(|m| !m.is_empty())
    }

    pub fn getDisplayMessage(&self) -> String {
        if self.isPositiveAck() {
            format!("{STREAMING_ACK_MESSAGE} received\n\n")
        } else if let Some(message) = self.message.as_deref().filter(|m| !m.is_empty()) {
            // The Java format inserts the separator after both line feeds.
            format!("{STREAMING_NCK_WITH_MESSAGE_MESSAGE} received\n\n: {message}")
        } else {
            format!("{STREAMING_NCK_MESSAGE} received\n\n")
        }
    }
}
