//! GATK's executor for the Picard command-line program supplied by the release.

// Picard returns its own status on normal completion (including help and
// parse errors). GATK prints that value and maps nonzero statuses to 4.
// An uncaught tool exception follows Main's separate failure path.
#[cfg(feature = "native-picard")]
pub(crate) fn instanceMain(
    name: &str,
    args: impl Iterator<Item = std::ffi::OsString>,
) -> std::process::ExitCode {
    use crate::gkl_bgzf::{with_compression, Level};
    use std::process::ExitCode;

    let decoded: Vec<_> = args.map(rupicard::cli::decode_argument).collect();
    let result = rupicard::cli::run_gatk_with_encoder(name, &decoded, |use_jdk, run| {
        // Picard has already resolved the launcher's defaults and any
        // COMPRESSION_LEVEL override. Preserve the writer's chosen level.
        with_compression(Level::Writer, use_jdk, run)
    });
    match result {
        // On success ViewSam closes its AsciiWriter over System.out before
        // GATK handles the result. A status line would corrupt the SAM stream.
        // Parse failures and help return before that writer is opened.
        Ok(0) if name == "ViewSam" => ExitCode::SUCCESS,
        Ok(code) => {
            println!("Tool returned:\n{code}");
            if code == 0 { ExitCode::SUCCESS } else { ExitCode::from(4) }
        }
        Err(message) => {
            eprintln!("{message}");
            ExitCode::from(3)
        }
    }
}
