//! The transport under every service family (S0a; frozen at gate G1, see docs/BOUNDARY.md):
//! the message format (`wire`), the channel abstraction (`channel`), exception tokens and
//! Rust-thrown exceptions (`throwable`), the effect log (`effects`), the per-run `session`,
//! and recording and replay of traffic (`replay`).
