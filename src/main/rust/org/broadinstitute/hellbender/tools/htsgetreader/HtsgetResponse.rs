//! htsget response metadata and streamed data blocks.
//! The wire schema here is GATK's Jackson model, not HTSJDK's JSONObject model.
#![allow(non_snake_case)]

use crate::{
    failure::{Failure, HtsResult},
    htsget_class::HtsgetClass,
    htsget_format::HtsgetFormat,
};
use ruhtsjdk::htsjdk::samtools::util::htsget::{HtsgetBlock, HtsgetResponseError};
use ruhtsjdk::htsjdk::samtools::util::nio::DeleteOnExitPathHook;
use rupicard_jdk::java::{lang::j_str::JStr, util::hash_map::StringValueMap};
use std::{borrow::Cow, io::Read, sync::Arc};

type Headers = StringValueMap<(String, Option<String>)>;

/// Hold the file open through the copy. The last owner of the invocation's
/// registry performs cleanup only after all its file handles are closed.
struct DownloadedBlock {
    file: std::fs::File,
    _cleanup: Arc<DeleteOnExitPathHook>,
}

impl Read for DownloadedBlock {
    fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
        self.file.read(buf)
    }
}

impl DownloadedBlock {
    fn create(
        cleanup: Option<&Arc<DeleteOnExitPathHook>>,
        tempDir: Option<&std::path::Path>,
    ) -> std::io::Result<Self> {
        use std::{collections::hash_map::RandomState, fs::OpenOptions, hash::BuildHasher, io};
        let cleanup = cleanup
            .cloned()
            .unwrap_or_else(|| Arc::new(DeleteOnExitPathHook::scoped()));
        let mut options = OpenOptions::new();
        options.create_new(true).read(true).write(true);
        #[cfg(unix)]
        {
            use std::os::unix::fs::OpenOptionsExt;
            options.mode(0o600);
        }
        let defaultDir;
        let dir = if let Some(dir) = tempDir {
            dir
        } else {
            defaultDir = std::env::temp_dir();
            defaultDir.as_path()
        };
        let random = RandomState::new();
        for attempt in 0..128 {
            let id = random.hash_one((std::process::id(), attempt));
            // IOUtils.createTempPath("htsget-temp", "") prepends the dot.
            let path = dir.join(format!("htsget-temp{id}."));
            let file = match options.open(&path) {
                Ok(file) => file,
                Err(e) if e.kind() == io::ErrorKind::AlreadyExists => continue,
                Err(e) => return Err(e),
            };
            if let Err(e) = cleanup.register(&path) {
                drop(file);
                let _ = std::fs::remove_file(&path);
                return Err(io::Error::other(e));
            }
            for suffix in [".idx", ".tbi", ".bai", ".md5"] {
                let mut index = path.as_os_str().to_owned();
                index.push(suffix);
                cleanup.register(index).map_err(io::Error::other)?;
            }
            cleanup
                .register(path.with_extension("bai"))
                .map_err(io::Error::other)?;
            return Ok(Self {
                file,
                _cleanup: cleanup,
            });
        }
        Err(io::Error::new(
            io::ErrorKind::AlreadyExists,
            "No available htsget temporary path",
        ))
    }
}

#[derive(Default)]
pub struct Block {
    // HtsgetBlock::new validates the URI and retains the original spelling.
    uri: Option<HtsgetBlock>,
    headers: Option<Headers>,
    dataClass: Option<HtsgetClass>,
}

impl Block {
    pub fn getUri(&self) -> Option<&str> {
        self.uri.as_ref().map(HtsgetBlock::getUri)
    }

    /// Read-only entry view, in Java HashMap iteration order.
    pub fn getHeaders(&self) -> HtsResult<impl Iterator<Item = (&str, Option<&str>)>> {
        let headers = self.headers.as_ref().ok_or_else(missingHeaders)?;
        Ok(headers.values().map(|(k, v)| (k.as_str(), v.as_deref())))
    }

    pub fn getDataClass(&self) -> Option<HtsgetClass> {
        self.dataClass
    }

    /// Inline data stays in memory. HTTP entities are copied to a private
    /// temporary file and reopened for the consumer after the copy.
    pub fn getData(&self) -> HtsResult<Box<dyn Read + Send>> {
        self.getDataIn(None, None, None)
    }

    pub(crate) fn getDataIn(
        &self,
        cleanup: Option<&Arc<DeleteOnExitPathHook>>,
        pending: Option<&crate::http_utils::PendingRequest<'_>>,
        tempDir: Option<&std::path::Path>,
    ) -> HtsResult<Box<dyn Read + Send>> {
        let uri = self.uri.as_ref().ok_or_else(|| {
            nullPointer(concat!(
                "Cannot invoke \"java.net.URI.getScheme()\" because the return value of ",
                "\"org.broadinstitute.hellbender.tools.htsgetreader.HtsgetResponse$Block.getUri()\" is null"
            ))
        })?;
        let raw = uri.getUri();
        let scheme = raw
            .split_once(':')
            .filter(|(name, _)| !name.contains(['/', '?', '#']))
            .map(|(name, _)| name)
            .ok_or_else(|| {
                nullPointer(r#"Cannot invoke "String.hashCode()" because "<local1>" is null"#)
            })?;
        match scheme {
            "data" => {
                let Some((_, data)) = raw.rsplit_once(";base64,") else {
                    return Err(Failure(
                        2,
                        format!("data URI must be base64 encoded: {raw}"),
                    ));
                };
                if !data.is_ascii() {
                    return Err(unsupported());
                }
                uri.getData().map_err(|error| match error {
                    HtsgetResponseError::IllegalArgument(message) => {
                        Failure(3, format!("java.lang.IllegalArgumentException: {message}"))
                    }
                    _ => unsupported(),
                })
            }
            "http" | "https" => {
                use crate::http_utils::HttpUtils;
                use std::io::{self, Seek, Write};
                let headers = self
                    .getHeaders()?
                    .map(|(k, v)| (k.to_owned(), v.unwrap_or_default().to_owned()))
                    .collect::<Vec<_>>();
                let retrieve = |_| Failure(2, "Could not retrieve data from block".into());
                let mut response = HttpUtils::getClient()
                    .executeWithCancellation(raw, &headers, pending)
                    .map_err(retrieve)?;
                let create = |e| {
                    Failure(3, format!(
                    "org.broadinstitute.hellbender.exceptions.GATKException: Cannot create temp file: {e}"
                ))
                };
                let mut block = DownloadedBlock::create(cleanup, tempDir).map_err(create)?;
                if matches!(response.status, 204 | 205 | 304) {
                    return Err(nullPointer(
                        r#"Cannot invoke "org.apache.http.HttpEntity.getContent()" because the return value of "org.apache.http.client.methods.CloseableHttpResponse.getEntity()" is null"#,
                    ));
                }
                if response
                    .getHeaderField("Content-Encoding")
                    .is_some_and(|s| !s.eq_ignore_ascii_case("identity"))
                {
                    return Err(unsupported());
                }
                let write = |_| Failure(2, "Could not write to temp file".into());
                io::copy(&mut response.body, &mut block.file).map_err(write)?;
                block.file.flush().map_err(write)?;
                block.file.rewind().map_err(retrieve)?;
                Ok(Box::new(block))
            }
            _ => Err(Failure(
                2,
                format!("Unrecognized URI scheme in data block: {scheme}"),
            )),
        }
    }

    fn parse(input: &mut ResponseJson<'_>) -> HtsResult<Self> {
        let mut block = Self::default();
        input.object(|input, name| {
            if name.eq_ignore_ascii_case("url") {
                // FromStringDeserializer.Std uses String.trim before URI.create.
                block.uri = input.scalarText()?
                    .map(|raw| HtsgetBlock::new(javaTrim(&raw), None, None).map_err(|_| malformed()))
                    .transpose()?;
            } else if name.eq_ignore_ascii_case("class") {
                block.dataClass = input.enumValue(HtsgetClass::values(), HtsgetClass::name)?;
            } else if name.eq_ignore_ascii_case("headers") {
                block.headers = if input.null() {
                    None
                } else {
                    let mut headers = Headers::default();
                    input.object(|input, key| {
                        let value = input.nullableString()?;
                        headers.put(Some(JStr::from(key)), (key.to_owned(), value));
                        Ok(())
                    })?;
                    Some(headers)
                };
            } else {
                return Err(malformed());
            }
            Ok(())
        })?;
        Ok(block)
    }
}

#[derive(Default)]
pub struct HtsgetResponse {
    format: Option<HtsgetFormat>,
    blocks: Option<Vec<Option<Block>>>,
    md5: Option<String>,
}

impl HtsgetResponse {
    pub fn getFormat(&self) -> Option<HtsgetFormat> {
        self.format
    }

    pub fn getBlocks(&self) -> HtsResult<&[Option<Block>]> {
        self.blocks.as_deref().ok_or_else(|| {
            nullPointer(r#"Cannot invoke "Object.getClass()" because "list" is null"#)
        })
    }

    pub fn getMd5(&self) -> Option<&str> {
        self.md5.as_deref()
    }

    pub fn parse(raw: &str) -> HtsResult<Self> {
        Self::parseNullable(raw)?.ok_or_else(|| Failure(3, "java.lang.NullPointerException".into()))
    }

    pub fn parseNullable(raw: &str) -> HtsResult<Option<Self>> {
        ResponseJson::read(raw, |input, response: &mut Self, name| {
            if name.eq_ignore_ascii_case("format") {
                response.format = input.enumValue(HtsgetFormat::values(), HtsgetFormat::name)?;
            } else if name.eq_ignore_ascii_case("md5") {
                response.md5 = input.nullableString()?;
            } else if name.eq_ignore_ascii_case("urls") {
                response.blocks = input.blocks()?;
            } else {
                return Err(malformed());
            }
            Ok(())
        })
    }
}

fn missingHeaders() -> Failure {
    nullPointer(r#"Cannot invoke "Object.getClass()" because "m" is null"#)
}

fn nullPointer(message: &str) -> Failure {
    Failure(3, format!("java.lang.NullPointerException: {message}"))
}

// The ticket reader supplies the URI when reporting a Jackson mapping error.
// Keep unsupported transport encodings and non-Unicode strings distinct.
pub(crate) fn malformed() -> Failure {
    Failure(2, "Malformed htsget JSON response.".into())
}

pub(crate) fn unsupported() -> Failure {
    Failure(69, "Unsupported or malformed local htsget JSON response.".into())
}

fn javaTrim(text: &str) -> &str {
    text.trim_matches(|c: char| c <= ' ')
}

pub(crate) struct ResponseJson<'a> {
    rest: &'a str,
}

impl<'a> ResponseJson<'a> {
    pub(crate) fn read<T: Default>(
        raw: &'a str,
        mut field: impl FnMut(&mut Self, &mut T, &str) -> HtsResult<()>,
    ) -> HtsResult<Option<T>> {
        let mut input = Self { rest: raw };
        // ObjectMapper handles a bare VALUE_NULL before UNWRAP_ROOT_VALUE.
        // A null *inside* the wrapper still goes through BeanDeserializer.
        if input.null() {
            if input.rest.starts_with(|c: char| c == '_' || c == '$' || c.is_alphanumeric()) {
                return Err(malformed());
            }
            return Ok(None);
        }
        input.expect('{')?;
        if input.string()? != "htsget" {
            return Err(malformed());
        }
        input.expect(':')?;
        let mut response = T::default();
        input.object(|input, key| field(input, &mut response, key))?;
        input.expect('}')?;
        // Jackson 2.17.2 does not enable FAIL_ON_TRAILING_TOKENS here.
        Ok(Some(response))
    }

    fn whitespace(&mut self) {
        self.rest = self.rest.trim_start_matches([' ', '\t', '\r', '\n']);
    }

    fn take(&mut self, token: char) -> bool {
        self.whitespace();
        if let Some(tail) = self.rest.strip_prefix(token) {
            self.rest = tail;
            true
        } else {
            false
        }
    }

    fn expect(&mut self, token: char) -> HtsResult<()> {
        self.take(token).then_some(()).ok_or_else(malformed)
    }

    fn null(&mut self) -> bool {
        self.whitespace();
        if let Some(tail) = self.rest.strip_prefix("null") {
            self.rest = tail;
            true
        } else {
            false
        }
    }

    fn object(&mut self, mut field: impl FnMut(&mut Self, &str) -> HtsResult<()>) -> HtsResult<()> {
        self.expect('{')?;
        if self.take('}') {
            return Ok(());
        }
        loop {
            let key = self.string()?;
            self.expect(':')?;
            field(self, &key)?;
            if self.take('}') {
                return Ok(());
            }
            self.expect(',')?;
        }
    }

    fn blocks(&mut self) -> HtsResult<Option<Vec<Option<Block>>>> {
        if self.null() {
            return Ok(None);
        }
        self.expect('[')?;
        let mut blocks = Vec::new();
        if !self.take(']') {
            loop {
                blocks.push(if self.null() { None } else { Some(Block::parse(self)?) });
                if self.take(']') { break; }
                self.expect(',')?;
            }
        }
        Ok(Some(blocks))
    }

    pub(crate) fn nullableString(&mut self) -> HtsResult<Option<String>> {
        Ok(self.scalarText()?.map(Cow::into_owned))
    }

    // StringDeserializer and the URI deserializer use getValueAsString.
    // In particular, keep the original exponent, sign and fractional zeroes.
    fn scalarText(&mut self) -> HtsResult<Option<Cow<'a, str>>> {
        if self.null() {
            return Ok(None);
        }
        let text = if self.rest.starts_with('"') {
            self.string()?
        } else if let Some(tail) = self.rest.strip_prefix("true") {
            self.rest = tail;
            Cow::Borrowed("true")
        } else if let Some(tail) = self.rest.strip_prefix("false") {
            self.rest = tail;
            Cow::Borrowed("false")
        } else {
            Cow::Borrowed(self.number()?)
        };
        Ok(Some(text))
    }

    // EnumDeserializer accepts ordinals for these enums. Its quoted form
    // must start with an ASCII digit, and only zero itself may start with 0.
    // ACCEPT_CASE_INSENSITIVE_PROPERTIES affects property names alone.
    fn enumValue<T: Copy>(
        &mut self, values: &[T], name: fn(T) -> &'static str,
    ) -> HtsResult<Option<T>> {
        if self.null() {
            return Ok(None);
        }
        let ordinal = if self.rest.starts_with('"') {
            let text = self.string()?;
            let token = javaTrim(&text);
            if let Some(value) = values.iter().copied().find(|&value| name(value) == token) {
                return Ok(Some(value));
            }
            if !token.as_bytes().first().is_some_and(u8::is_ascii_digit)
                || (token.starts_with('0') && token.len() > 1)
            {
                return Err(malformed());
            }
            token.parse::<usize>().map_err(|_| malformed())?
        } else {
            let token = self.number()?;
            // A JSON integer -0 has intValue 0. A floating token, even if
            // mathematically integral, is not a VALUE_NUMBER_INT.
            if token == "-0" { 0 } else { token.parse::<usize>().map_err(|_| malformed())? }
        };
        values.get(ordinal).copied().map(Some).ok_or_else(malformed)
    }

    fn number(&mut self) -> HtsResult<&'a str> {
        fn digits(bytes: &[u8], index: &mut usize) -> HtsResult<()> {
            let start = *index;
            while bytes.get(*index).is_some_and(u8::is_ascii_digit) {
                *index += 1;
            }
            if *index == start { Err(malformed()) } else { Ok(()) }
        }

        let bytes = self.rest.as_bytes();
        let mut index = usize::from(bytes.first() == Some(&b'-'));
        if bytes.get(index) == Some(&b'0') {
            index += 1;
            if bytes.get(index).is_some_and(u8::is_ascii_digit) {
                return Err(malformed());
            }
        } else {
            digits(bytes, &mut index)?;
        }
        if bytes.get(index) == Some(&b'.') {
            index += 1;
            digits(bytes, &mut index)?;
        }
        if matches!(bytes.get(index), Some(b'e' | b'E')) {
            index += 1;
            if matches!(bytes.get(index), Some(b'+' | b'-')) {
                index += 1;
            }
            digits(bytes, &mut index)?;
        }
        let (token, tail) = self.rest.split_at(index);
        self.rest = tail;
        Ok(token)
    }

    // Ordinary field names borrow the original text. Allocate only for
    // escapes or when a field value must survive the input buffer.
    fn string(&mut self) -> HtsResult<Cow<'a, str>> {
        self.expect('"')?;
        let mut result = String::new();
        loop {
            let end = self.rest.bytes().position(|b| b < 32 || matches!(b, b'"' | b'\\'))
                .ok_or_else(malformed)?;
            let (text, tail) = self.rest.split_at(end);
            self.rest = &tail[1..];
            match tail.as_bytes()[0] {
                b'"' if result.is_empty() => return Ok(Cow::Borrowed(text)),
                b'"' => {
                    result.push_str(text);
                    return Ok(Cow::Owned(result));
                }
                b'\\' => {
                    result.push_str(text);
                    result.push(self.escape()?);
                }
                _ => return Err(malformed()),
            }
        }
    }

    fn escape(&mut self) -> HtsResult<char> {
        let escaped = self.rest.chars().next().ok_or_else(malformed)?;
        self.rest = &self.rest[escaped.len_utf8()..];
        match escaped {
            '"' | '\\' | '/' => Ok(escaped),
            'b' => Ok('\u{8}'),
            'f' => Ok('\u{c}'),
            'n' => Ok('\n'),
            'r' => Ok('\r'),
            't' => Ok('\t'),
            'u' => {
                let first = self.hexUnit()?;
                let scalar = if (0xd800..=0xdbff).contains(&first) {
                    self.rest = self.rest.strip_prefix("\\u").ok_or_else(unsupported)?;
                    let second = self.hexUnit()?;
                    if !(0xdc00..=0xdfff).contains(&second) { return Err(unsupported()); }
                    0x10000 + ((first - 0xd800) << 10) + (second - 0xdc00)
                } else {
                    first
                };
                char::from_u32(scalar).ok_or_else(unsupported)
            }
            _ => Err(malformed()),
        }
    }

    fn hexUnit(&mut self) -> HtsResult<u32> {
        let digits = self.rest.get(..4).ok_or_else(malformed)?;
        if !digits.bytes().all(|b| b.is_ascii_hexdigit()) { return Err(malformed()); }
        self.rest = &self.rest[4..];
        u32::from_str_radix(digits, 16).map_err(|_| malformed())
    }
}
