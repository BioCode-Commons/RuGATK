//! Numeric spelling shared by reports and structural variant segment descriptors.
#![allow(non_snake_case)]

/// Check syntax before numeric conversion. Leading zeroes select octal or hexadecimal.
pub(crate) fn isCreatable(token: &str) -> bool {
    let digits = token.strip_prefix(['+', '-']).unwrap_or(token);
    if digits.starts_with('0') && digits.len() > 1 && !digits.contains('.') {
        match digits.as_bytes()[1] {
            b'x' | b'X' => {
                return digits.len() > 2 && digits[2..].bytes().all(|b| b.is_ascii_hexdigit())
            }
            b'0'..=b'9' => return digits.bytes().all(|b| matches!(b, b'0'..=b'7')),
            _ => {}
        }
    }
    let mut found = false;
    let mut dot = false;
    let mut exponent = false;
    let mut allow_sign = false;
    for (i, b) in digits.bytes().enumerate() {
        match b {
            b'0'..=b'9' => found = true,
            b'.' if !dot && !exponent => dot = true,
            b'e' | b'E' if found && !exponent => {
                exponent = true;
                found = false;
                allow_sign = true;
                continue;
            }
            b'+' | b'-' if allow_sign => {}
            b'f' | b'F' | b'd' | b'D' => return found && i + 1 == digits.len(),
            b'l' | b'L' => return found && !dot && !exponent && i + 1 == digits.len(),
            _ => return false,
        }
        allow_sign = false;
    }
    found
}
