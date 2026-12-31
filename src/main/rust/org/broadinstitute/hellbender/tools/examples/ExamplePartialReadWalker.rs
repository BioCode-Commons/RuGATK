//! Stop before printing the first accepted record with the requested name.
use super::{
    open_output, write_error, write_read, Failure, HtsResult, Output, ParsedArguments,
    ReadTraversal, SAMRecord,
};
use std::io::Write;
pub(super) const STOP_ON_READ_NAME: &str = "stop-on-read-name";
fn apply(output: &mut Output, read: SAMRecord) -> HtsResult<()> {
    let name = read
        .tryGetReadName()
        .map_err(|e| Failure(3, e.to_string()))?
        .unwrap_or("null");
    write_read(output, &read, format_args!("Read {name}"))
}
pub(super) fn run(args: &ParsedArguments<'_>, reads: ReadTraversal<'_>) -> HtsResult<()> {
    let stop = args.get(STOP_ON_READ_NAME);
    reads.traverse_partial(
        args,
        |_| open_output(args),
        |_| Ok(()),
        apply,
        |out| out.flush().map_err(write_error),
        |_, read| read.getReadName() == stop,
    )
}
