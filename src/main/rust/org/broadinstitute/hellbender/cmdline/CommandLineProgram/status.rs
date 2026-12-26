//! Shared tool status text for JNI and native command dispatch.
#![allow(non_snake_case)]
pub(crate) enum ToolStatus {
    #[cfg_attr(not(feature = "htsjdk-jni"), allow(dead_code))]
    Beta,
    Experimental,
}

pub(crate) fn getToolStatusWarning(name: &str, status: ToolStatus, useTerminalColor: bool) -> String {
    let (red, reset) = if useTerminalColor {
        ("\x1b[1m\x1b[31m", "\x1b[0m")
    } else {
        ("", "")
    };
    let edge = "!".repeat(60);
    let description = match status {
        ToolStatus::Beta => "a BETA tool and is not yet ready for use in production",
        ToolStatus::Experimental => "an EXPERIMENTAL tool and should not be used for production",
    };
    format!("\n\n{red}   {edge}\n\n   Warning: {name} is {description}\n\n   {edge}{reset}\n\n")
}

#[cfg(feature = "jvm-free")]
pub(crate) fn warnOnToolStatus(name: &str, status: ToolStatus) {
    let date = rupicard_jdk::java::util::date::now_string();
    let time = date.split_ascii_whitespace().nth(3).unwrap_or_default();
    let millis = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH).unwrap_or_default().subsec_millis();
    let warning = getToolStatusWarning(name, status, true);
    eprintln!("{time}.{millis:03} WARN  {name} - {warning}");
}
