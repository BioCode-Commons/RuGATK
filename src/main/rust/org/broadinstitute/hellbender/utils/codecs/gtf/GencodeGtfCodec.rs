//! Header selection and version-specific validation from GencodeGtfCodec.
pub(crate) fn validateHeader(header: &[String]) -> Option<i32> {
    let prefixes = [
        "##description:",
        "##provider: GENCODE",
        "##contact: gencode",
        "##format: gtf",
        "##date:",
    ];
    if header.len() != prefixes.len()
        || !header
            .iter()
            .zip(prefixes)
            .all(|(line, prefix)| line.starts_with(prefix))
    {
        return None;
    }
    header[0].match_indices("version ").find_map(|(i, word)| {
        let s = &header[0][i + word.len()..];
        let n = s.bytes().take_while(u8::is_ascii_digit).count();
        s[..n].parse().ok()
    })
}
