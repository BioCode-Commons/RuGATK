//! Shared HTTP client for htsget tickets and data blocks.
#![allow(non_snake_case)]
use rupicard_zlib::gzip_input::GzipReader;
use ruhtsjdk::htsjdk::samtools::util::{
    HttpMethod, HttpRequest, HttpResponse, HttpTransport, NativeHttpTransport,
};
use std::{
    collections::HashMap,
    io::{self, Read},
    sync::{
        atomic::{AtomicBool, AtomicUsize, Ordering},
        Arc, Condvar, Mutex, OnceLock,
    },
    thread,
    time::Duration,
};

pub struct HttpUtils;

impl HttpUtils {
    pub fn getClient() -> &'static CloseableHttpClient {
        static CLIENT: OnceLock<CloseableHttpClient> = OnceLock::new();
        CLIENT.get_or_init(|| CloseableHttpClient {
            transport: NativeHttpTransport,
            strategy: ServiceUnavailableRetryStrategy {
                interval: Mutex::new(1),
            },
            active: Mutex::new(HashMap::new()),
            available: Condvar::new(),
        })
    }
}

/// Apache's execution count is one-based. Only the count restarts on
/// a new request. The interval belongs to the shared strategy instance.
pub struct ServiceUnavailableRetryStrategy {
    interval: Mutex<i32>,
}

impl ServiceUnavailableRetryStrategy {
    pub fn retryRequest(&self, statusCode: Option<u16>, executionCount: i32) -> bool {
        executionCount <= 4 && statusCode.is_none_or(|s| (500..600).contains(&s))
    }

    pub fn getRetryInterval(&self) -> i64 {
        let mut interval = self.interval.lock().unwrap_or_else(|e| e.into_inner());
        let current = *interval;
        *interval = current.wrapping_mul(2);
        i64::from(current)
    }
}

pub struct CloseableHttpClient {
    transport: NativeHttpTransport,
    strategy: ServiceUnavailableRetryStrategy,
    active: Mutex<HashMap<String, usize>>,
    available: Condvar,
}

// Preserve the default Apache manager's concurrency bounds. The underlying
// RuHTSJDK transport controls socket lifetime and redirect handling.
struct Lease {
    client: &'static CloseableHttpClient,
    route: String,
}

impl Drop for Lease {
    fn drop(&mut self) {
        let mut active = self.client.active.lock().unwrap_or_else(|e| e.into_inner());
        if let Some(count) = active.get_mut(&self.route) {
            *count -= 1;
            if *count == 0 {
                active.remove(&self.route);
            }
        }
        self.client.available.notify_all();
    }
}

struct ResponseBody {
    // Drop the entity before notifying waiters that its slot is free.
    open: Option<(Box<dyn Read + Send>, Lease)>,
}

impl Read for ResponseBody {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        if buf.is_empty() {
            return Ok(0);
        }
        let Some((source, _)) = self.open.as_mut() else { return Ok(0) };
        let result = source.read(buf);
        match &result {
            Ok(0) => self.open = None,
            Err(e) if !matches!(
                e.kind(),
                io::ErrorKind::Interrupted | io::ErrorKind::WouldBlock
            ) => self.open = None,
            _ => {}
        }
        result
    }
}

// Apache HttpClient's decompressed entity opens its decoder on the first
// read. In particular, a bad gzip header on a block must surface while
// copying to the temporary file, not while obtaining the HTTP response.
struct GzipEntity {
    source: Option<Box<dyn Read + Send>>,
    reader: Option<GzipReader<Box<dyn Read + Send>>>,
}

impl Read for GzipEntity {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        if buf.is_empty() {
            return Ok(0);
        }
        if let Some(source) = self.source.take() {
            self.reader = Some(GzipReader::new(source, 512)?);
        }
        let reader = self.reader.as_mut().ok_or_else(|| {
            io::Error::new(io::ErrorKind::InvalidData, "Failed to open gzip entity")
        })?;
        reader.read(buf)
    }
}

// HttpRequestExecutor.canResponseHaveBody for a GET.
fn hasEntity(status: u16) -> bool {
    status >= 200 && !matches!(status, 204 | 205 | 304)
}

// Decode just the HTTP content coding. The delivered bytes can themselves
// be a compressed genomics file, including a partial BGZF block.
fn decodeContent(mut response: HttpResponse) -> HttpResponse {
    let mut encodings = response.headers.iter()
        .filter(|(name, _)| name.eq_ignore_ascii_case("Content-Encoding"))
        .map(|(_, value)| value.as_str());
    let Some(first) = encodings.next() else {
        return response;
    };
    if let Some(second) = encodings.next() {
        // getHeaderField returns the last occurrence. Keep the whole
        // coding list visible to the ticket and block guards so that a
        // final "identity" cannot silently hide a preceding coding.
        let mut combined = format!("{first}, {second}");
        for encoding in encodings {
            combined.push_str(", ");
            combined.push_str(encoding);
        }
        response.headers.retain(|(name, _)| !name.eq_ignore_ascii_case("Content-Encoding"));
        response.headers.push(("Content-Encoding".into(), combined));
        return response;
    }
    let coding = first.trim_matches([' ', '\t']);
    if !(coding.eq_ignore_ascii_case("gzip") || coding.eq_ignore_ascii_case("x-gzip"))
        || response.getHeaderField("Content-Length")
            .is_some_and(|value| value.trim().parse::<u64>() == Ok(0))
    {
        return response;
    }
    // Only these three fields describe the encoded entity. The ticket
    // parser still needs the original Content-Type and its charset.
    response.headers.retain(|(name, _)| {
        !name.eq_ignore_ascii_case("Content-Encoding")
            && !name.eq_ignore_ascii_case("Content-Length")
            && !name.eq_ignore_ascii_case("Content-MD5")
    });
    response.body = Box::new(GzipEntity { source: Some(response.body), reader: None });
    response
}

/// Entity decoding failures remain distinct from unsupported encodings.
/// The caller maps transport I/O to the same error as a failed execute.
pub(crate) enum TextError {
    Io(io::Error),
    Unsupported,
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Charset {
    Utf8,
    Ascii,
    Latin1,
    Utf16,
    Utf16BE,
    Utf16LE,
}

impl Charset {
    fn parse(name: &str) -> Result<Self, TextError> {
        let is = |alias: &str| name.eq_ignore_ascii_case(alias);
        if is("UTF-8") || is("UTF8") {
            Ok(Self::Utf8)
        } else if is("US-ASCII") || is("ASCII") {
            Ok(Self::Ascii)
        } else if is("ISO-8859-1") || is("ISO_8859-1") || is("latin1") {
            Ok(Self::Latin1)
        } else if is("UTF-16") {
            Ok(Self::Utf16)
        } else if is("UTF-16BE") {
            Ok(Self::Utf16BE)
        } else if is("UTF-16LE") {
            Ok(Self::Utf16LE)
        } else {
            Err(TextError::Unsupported)
        }
    }

    fn decode(self, bytes: Vec<u8>) -> String {
        match self {
            Self::Utf8 => String::from_utf8(bytes)
                .unwrap_or_else(|e| String::from_utf8_lossy(e.as_bytes()).into_owned()),
            Self::Ascii => bytes.into_iter().map(|b| {
                if b.is_ascii() { char::from(b) } else { char::REPLACEMENT_CHARACTER }
            }).collect(),
            Self::Latin1 => bytes.into_iter().map(char::from).collect(),
            Self::Utf16 | Self::Utf16BE | Self::Utf16LE => {
                // Only UTF-16 consumes an initial byte-order marker. With
                // no marker, Java's UTF-16 decoder defaults to big endian.
                let (little, data) = match (self, bytes.as_slice()) {
                    (Self::Utf16, [0xff, 0xfe, rest @ ..]) => (true, rest),
                    (Self::Utf16, [0xfe, 0xff, rest @ ..]) => (false, rest),
                    (Self::Utf16LE, data) => (true, data),
                    (_, data) => (false, data),
                };
                let mut pairs = data.chunks_exact(2);
                let mut text = String::with_capacity(data.len() / 2);
                let mut high: Option<u32> = None;
                for pair in pairs.by_ref() {
                    let chunk = [pair[0], pair[1]];
                    let unit = if little { u16::from_le_bytes(chunk) } else { u16::from_be_bytes(chunk) };
                    if let Some(lead) = high.take() {
                        // The JDK decoder consumes the entire malformed pair.
                        let scalar = if (0xdc00..=0xdfff).contains(&unit) {
                            0x10000_u32 + ((lead - 0xd800) << 10) + (u32::from(unit) - 0xdc00)
                        } else {
                            u32::from(char::REPLACEMENT_CHARACTER)
                        };
                        text.push(char::from_u32(scalar).unwrap_or(char::REPLACEMENT_CHARACTER));
                    } else if (0xd800..=0xdbff).contains(&unit) {
                        high = Some(u32::from(unit));
                    } else {
                        text.push(char::from_u32(u32::from(unit)).unwrap_or(char::REPLACEMENT_CHARACTER));
                    }
                }
                if high.is_some() || !pairs.remainder().is_empty() {
                    text.push(char::REPLACEMENT_CHARACTER);
                }
                text
            }
        }
    }
}

// Split Content-Type parameters only outside quoted strings.
fn contentCharset(content: &str) -> Result<Option<Charset>, TextError> {
    let (mut quoted, mut escaped) = (false, false);
    let fields = content.split(|c| {
        if escaped {
            escaped = false;
        } else if quoted && c == '\\' {
            escaped = true;
        } else if c == '"' {
            quoted = !quoted;
        } else if !quoted && c == ';' {
            return true;
        }
        false
    });
    let mut declared = None;
    for field in fields.skip(1) {
        let Some((name, value)) = field.split_once('=') else { continue };
        if name.trim().eq_ignore_ascii_case("charset") {
            let value = value.trim();
            let value = value.strip_prefix('"').and_then(|s| s.strip_suffix('"')).unwrap_or(value);
            let charset = Charset::parse(value)?;
            if declared.is_some_and(|previous| previous != charset) {
                return Err(TextError::Unsupported);
            }
            declared = Some(charset);
        }
    }
    Ok(declared)
}

/// Decode the textual entity only. Binary consumers retain the streaming
/// body. A missing entity is distinct from an entity of length zero.
pub(crate) fn readTextEntity(mut response: HttpResponse) -> Result<Option<String>, TextError> {
    if !hasEntity(response.status) {
        return Ok(None);
    }
    // Content-Encoding is consulted before EntityUtils.toString. A
    // declared Content-Type charset then overrides this fallback.
    let fallback = match response.getHeaderField("Content-Encoding") {
        None => Charset::Utf8,
        Some(coding) if coding.eq_ignore_ascii_case("identity") => Charset::Utf8,
        Some(coding) => Charset::parse(coding)?,
    };
    let charset = match response.getHeaderField("Content-Type") {
        Some(content) => contentCharset(content)?.unwrap_or(fallback),
        None => fallback,
    };
    let mut bytes = Vec::new();
    response.body.read_to_end(&mut bytes).map_err(TextError::Io)?;
    Ok(Some(charset.decode(bytes)))
}

/// Assign the first attempt for each block in ticket order. A later
/// worker must not jump the queue simply because it reached the client
/// first. Different origins remain independent.
pub(crate) struct PendingRequest<'a> {
    cancelled: &'a AtomicBool,
    route: Arc<Route>,
    position: usize,
}

struct Route {
    name: String,
    next: AtomicUsize,
}

impl CloseableHttpClient {
    pub(crate) fn queue<'a, 'b>(
        urls: impl Iterator<Item = Option<&'b str>>,
        cancelled: &'a AtomicBool,
    ) -> Vec<Option<PendingRequest<'a>>> {
        let mut routes = HashMap::new();
        urls.map(|url| {
            let url = url.filter(|s| s.starts_with("http:") || s.starts_with("https:"))?;
            let (route, count) = routes.entry(Self::route(url)).or_insert_with_key(|name| {
                (
                    Arc::new(Route {
                        name: name.clone(),
                        next: AtomicUsize::new(0),
                    }),
                    0,
                )
            });
            let pending = PendingRequest {
                cancelled,
                route: route.clone(),
                position: *count,
            };
            *count += 1;
            Some(pending)
        })
        .collect()
    }

    pub(crate) fn cancelPending(&self, cancelled: &AtomicBool) {
        let _lock = self.active.lock().unwrap_or_else(|e| e.into_inner());
        cancelled.store(true, Ordering::Release);
        self.available.notify_all();
    }

    fn route(url: &str) -> String {
        let (scheme, target) = url.split_once("://").unwrap_or(("", url));
        let authority = target.split(['/', '?', '#']).next().unwrap_or("");
        let host = authority.rsplit('@').next().unwrap_or("");
        let scheme = scheme.to_ascii_lowercase();
        let standard = if scheme == "https" { ":443" } else { ":80" };
        format!(
            "{scheme}://{}",
            host.strip_suffix(standard)
                .unwrap_or(host)
                .to_ascii_lowercase()
        )
    }

    fn acquire(
        &'static self,
        url: &str,
        pending: Option<&PendingRequest<'_>>,
        first: bool,
    ) -> io::Result<Lease> {
        let route = pending.map_or_else(|| Self::route(url), |p| p.route.name.clone());
        let mut active = self.active.lock().unwrap_or_else(|e| e.into_inner());
        loop {
            if pending.is_some_and(|p| p.cancelled.load(Ordering::Acquire)) {
                return Err(io::Error::new(
                    io::ErrorKind::Interrupted,
                    "Block download interrupted",
                ));
            }
            let ready = !first
                || pending.is_none_or(|p| p.position == p.route.next.load(Ordering::Relaxed));
            if ready
                && active.get(&route).copied().unwrap_or(0) < 2
                && active.values().sum::<usize>() < 20
            {
                break;
            }
            active = self
                .available
                .wait(active)
                .unwrap_or_else(|e| e.into_inner());
        }
        *active.entry(route.clone()).or_default() += 1;
        if let Some(p) = pending.filter(|_| first) {
            p.route.next.fetch_add(1, Ordering::Relaxed);
            self.available.notify_all();
        }
        Ok(Lease {
            client: self,
            route,
        })
    }

    /// Both production callers issue GET requests. The client returns the
    /// final status and entity even for an HTTP error. Only the ticket
    /// reader interprets the status; a block copies the decoded entity.
    pub fn execute(
        &'static self,
        url: &str,
        headers: &[(String, String)],
    ) -> io::Result<HttpResponse> {
        self.executeWithCancellation(url, headers, None)
    }

    pub(crate) fn executeWithCancellation(
        &'static self,
        url: &str,
        headers: &[(String, String)],
        pending: Option<&PendingRequest<'_>>,
    ) -> io::Result<HttpResponse> {
        let mut executionCount = 1;
        loop {
            let lease = self.acquire(url, pending, executionCount == 1)?;
            let mut get = HttpRequest::new(HttpMethod::Get, url);
            get.headers.extend_from_slice(headers);
            let response = self.transport.execute(get).map_err(|e| e.intoIOError())?;
            if !self
                .strategy
                .retryRequest(Some(response.status), executionCount)
            {
                if !hasEntity(response.status) {
                    // No streaming entity owns this connection. Closing the
                    // transport body first lets this request release its slot.
                    let mut response = response;
                    response.body = Box::new(io::empty());
                    return Ok(response);
                }
                let mut response = decodeContent(response);
                response.body = Box::new(ResponseBody {
                    open: Some((response.body, lease)),
                });
                return Ok(response);
            }
            drop(response);
            drop(lease);
            let interval = self.strategy.getRetryInterval();
            if interval > 0 {
                let delay = Duration::from_millis(interval as u64);
                if let Some(p) = pending {
                    let active = self.active.lock().unwrap_or_else(|e| e.into_inner());
                    let _wait = self
                        .available
                        .wait_timeout_while(active, delay, |_| !p.cancelled.load(Ordering::Acquire))
                        .unwrap_or_else(|e| e.into_inner());
                } else {
                    thread::sleep(delay);
                }
            }
            executionCount += 1;
        }
    }
}
