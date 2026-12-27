//! Offline htsget request construction for GATK 4.7.0.0.
#![allow(non_snake_case)]

use crate::{
    failure::{Failure, HtsResult},
    htsget_class::HtsgetClass,
    htsget_format::HtsgetFormat,
    htsget_request_field::HtsgetRequestField,
    simple_interval::SimpleInterval,
};
use ruhtsjdk::htsjdk::samtools::util::FileExtensions;
use rupicard_jdk::java::{
    lang::j_str::JStr,
    util::{hash_map::StringValueMap, regex::pattern::Pattern},
};
use std::{borrow::Borrow, collections::BTreeSet};

pub struct HtsgetRequestBuilder {
    endpoint: String,
    id: String,
    format: Option<HtsgetFormat>,
    dataClass: Option<HtsgetClass>,
    interval: Option<SimpleInterval>,
    // EnumSet iterates in declaration order. The two HashSets iterate in
    // Java hash table order, including after resize and treeification.
    fields: BTreeSet<HtsgetRequestField>,
    tags: StringValueMap<String>,
    notags: StringValueMap<String>,
}

impl HtsgetRequestBuilder {
    /// The endpoint is the string representation of a parsed java.net.URI.
    pub fn new(endpoint: impl Into<String>, id: impl Into<String>) -> Self {
        Self {
            endpoint: endpoint.into(),
            id: id.into(),
            format: None,
            dataClass: None,
            interval: None,
            fields: BTreeSet::new(),
            tags: StringValueMap::default(),
            notags: StringValueMap::default(),
        }
    }

    pub fn getEndpoint(&self) -> &str {
        &self.endpoint
    }

    pub fn getID(&self) -> &str {
        &self.id
    }

    pub fn getFormat(&self) -> Option<HtsgetFormat> {
        self.format
    }

    pub fn getDataClass(&self) -> Option<HtsgetClass> {
        self.dataClass
    }

    pub fn getInterval(&self) -> Option<&SimpleInterval> {
        self.interval.as_ref()
    }

    pub fn getFields(&self) -> &BTreeSet<HtsgetRequestField> {
        &self.fields
    }

    pub fn getTags(&self) -> impl Iterator<Item = &str> {
        self.tags.values().map(String::as_str)
    }

    pub fn getNoTags(&self) -> impl Iterator<Item = &str> {
        self.notags.values().map(String::as_str)
    }

    pub fn setFormat(&mut self, format: impl Into<Option<HtsgetFormat>>) {
        self.format = format.into();
    }

    pub fn setDataClass(&mut self, dataClass: impl Into<Option<HtsgetClass>>) {
        self.dataClass = dataClass.into();
    }

    pub fn setInterval(&mut self, interval: impl Into<Option<SimpleInterval>>) {
        self.interval = interval.into();
    }

    pub fn addField(&mut self, field: HtsgetRequestField) {
        self.fields.insert(field);
    }

    pub fn addFields<T: Borrow<HtsgetRequestField>>(
        &mut self,
        fields: impl IntoIterator<Item = T>,
    ) {
        for field in fields {
            self.addField(*field.borrow());
        }
    }

    pub fn addTag(&mut self, tag: impl Into<String>) {
        let tag = tag.into();
        self.tags.put(Some(JStr::from(&tag)), tag);
    }

    pub fn addTags<T: Into<String>>(&mut self, tags: impl IntoIterator<Item = T>) {
        for tag in tags {
            self.addTag(tag);
        }
    }

    pub fn addNotag(&mut self, notag: impl Into<String>) {
        let notag = notag.into();
        self.notags.put(Some(JStr::from(&notag)), notag);
    }

    pub fn addNotags<T: Into<String>>(&mut self, notags: impl IntoIterator<Item = T>) {
        for notag in notags {
            self.addNotag(notag);
        }
    }

    pub fn withFormat(mut self, format: impl Into<Option<HtsgetFormat>>) -> Self {
        self.setFormat(format);
        self
    }

    pub fn withDataClass(mut self, dataClass: impl Into<Option<HtsgetClass>>) -> Self {
        self.setDataClass(dataClass);
        self
    }

    pub fn withInterval(mut self, interval: impl Into<Option<SimpleInterval>>) -> Self {
        self.setInterval(interval);
        self
    }

    pub fn withField(mut self, field: HtsgetRequestField) -> Self {
        self.addField(field);
        self
    }

    pub fn withFields<T: Borrow<HtsgetRequestField>>(
        mut self,
        fields: impl IntoIterator<Item = T>,
    ) -> Self {
        self.addFields(fields);
        self
    }

    pub fn withTag(mut self, tag: impl Into<String>) -> Self {
        self.addTag(tag);
        self
    }

    pub fn withTags<T: Into<String>>(mut self, tags: impl IntoIterator<Item = T>) -> Self {
        self.addTags(tags);
        self
    }

    pub fn withNotag(mut self, notag: impl Into<String>) -> Self {
        self.addNotag(notag);
        self
    }

    pub fn withNotags<T: Into<String>>(mut self, notags: impl IntoIterator<Item = T>) -> Self {
        self.addNotags(notags);
        self
    }

    pub fn validateRequest(&self) -> HtsResult<()> {
        if self.dataClass == Some(HtsgetClass::header)
            && (self.interval.is_some()
                || !self.fields.is_empty()
                || !self.tags.is_empty()
                || !self.notags.is_empty())
        {
            return Err(Failure(
                2,
                "Invalid request: no query parameters except `format` may be specified when class=header".into(),
            ));
        }

        if let Some(format) = self.format {
            // In the original condition the format check binds only to SAM.
            // Every explicit format triggers the BAM branch, including BAM.
            if self.id.ends_with(FileExtensions::BAM)
                || (self.id.ends_with(FileExtensions::SAM)
                    && !matches!(format, HtsgetFormat::BAM | HtsgetFormat::CRAM))
                || (FileExtensions::VCF_LIST
                    .iter()
                    .any(|ext| self.id.ends_with(*ext))
                    && !matches!(format, HtsgetFormat::VCF | HtsgetFormat::BCF))
            {
                return Err(Failure(
                    2,
                    format!("Specified format: {format} is incompatible with id's file extension"),
                ));
            }
        }

        if !self.notags.is_empty() {
            let intersections = self
                .getTags()
                .filter(|tag| self.notags.contains(&Some(JStr::from(*tag))))
                .collect::<Vec<_>>()
                .join(", ");
            if !intersections.is_empty() {
                return Err(Failure(2, format!(
                    "Invalid request: tags and notags overlap in the following fields: {intersections}"
                )));
            }
        }
        Ok(())
    }

    pub fn toURI(&self) -> HtsResult<String> {
        self.validateRequest()?;
        let mut builder = RequestUri::new(&self.endpoint, &self.id)?;
        if let Some(format) = self.format {
            builder.queryParam("format", format.name());
        }
        if let Some(dataClass) = self.dataClass {
            builder.queryParam("class", dataClass.name());
        }
        if let Some(interval) = &self.interval {
            builder.queryParam("referenceName", interval.getContig());
            builder.queryParam("start", &interval.getGA4GHStart().to_string());
            builder.queryParam("end", &interval.getGA4GHEnd().to_string());
        }
        if !self.fields.is_empty() {
            let fields = self.fields.iter().map(|f| f.name()).collect::<Vec<_>>();
            builder.queryParam("fields", &fields.join(","));
        }
        if !self.tags.is_empty() {
            builder.queryParam("tags", &self.getTags().collect::<Vec<_>>().join(","));
        }
        if !self.notags.is_empty() {
            builder.queryParam("notags", &self.getNoTags().collect::<Vec<_>>().join(","));
        }
        builder.build()
    }
}

/// The javax.ws.rs UriBuilder operations used by HtsgetRequestBuilder.
/// Jersey receives an already parsed endpoint and appends one path and
/// single-valued query parameters before calling build() without values.
struct RequestUri<'a> {
    authority: &'a str,
    path: String,
    query: String,
    fragment: &'a str,
}

impl<'a> RequestUri<'a> {
    fn new(endpoint: &'a str, id: &str) -> HtsResult<Self> {
        let (endpoint, fragment) = endpoint.split_once('#').unwrap_or((endpoint, ""));
        let (location, query) = endpoint.split_once('?').unwrap_or((endpoint, ""));
        let location = match location.split_once(':') {
            Some((scheme, rest)) if !scheme.contains('/') => {
                if !rest.starts_with('/') {
                    return Err(illegalArgument("Schema specific part is opaque."));
                }
                rest
            }
            _ => location,
        };
        let (authority, rawPath) = match location.strip_prefix("//") {
            Some(net) => net.split_at(net.find('/').unwrap_or(net.len())),
            None => ("", location),
        };
        let mut path = String::with_capacity(rawPath.len() + id.len() + 1);
        path.push_str(rawPath);
        if !id.is_empty() {
            // Resolve only the joining slash. Internal slashes, dot segments
            // and valid escapes in the record identifier survive unchanged.
            let id = if path.ends_with('/') {
                id.strip_prefix('/').unwrap_or(id)
            } else {
                if !path.is_empty() && !id.starts_with('/') {
                    path.push('/');
                }
                id
            };
            contextualEncode(&mut path, id, Component::Path);
        }
        Ok(Self {
            authority,
            path,
            query: query.to_owned(),
            fragment,
        })
    }

    fn queryParam(&mut self, key: &str, value: &str) {
        if !self.query.is_empty() {
            self.query.push('&');
        }
        self.query.push_str(key);
        self.query.push('=');
        contextualEncode(&mut self.query, value, Component::QueryParam);
    }

    fn build(self) -> HtsResult<String> {
        let mut uri = String::from("https:");
        if !self.authority.is_empty() {
            uri.push_str("//");
            appendAuthority(&mut uri, self.authority);
            if !self.path.starts_with('/')
                && !(self.path.is_empty() && self.query.is_empty() && self.fragment.is_empty())
            {
                uri.push('/');
            }
        }
        appendTemplate(&mut uri, &self.path)?;
        let queryStart = uri.len();
        if !self.query.is_empty() {
            uri.push('?');
            appendTemplate(&mut uri, &self.query)?;
        }
        if !self.fragment.is_empty() {
            uri.push('#');
            // UriBuilder.fromUri(URI) retains getRawFragment() verbatim.
            // No fragment(...) setter is called by HtsgetRequestBuilder.
            uri.push_str(self.fragment);
        }
        if uri == "https:" || uri.starts_with("https:#") {
            return Err(Failure(3, format!(
                "javax.ws.rs.core.UriBuilderException: java.net.URISyntaxException: Expected scheme-specific part at index 6: {uri}"
            )));
        }
        if let Some(pos) = uri.find(['{', '}']) {
            // With a relative endpoint the imposed scheme can yield an
            // opaque URI. java.net.URI then treats '?' as part of the SSP.
            let part = if !uri.starts_with("https:/") {
                "opaque part"
            } else if pos >= queryStart {
                "query"
            } else {
                "path"
            };
            let index = uri[..pos].encode_utf16().count();
            return Err(Failure(3, format!(
                "javax.ws.rs.core.UriBuilderException: java.net.URISyntaxException: Illegal character in {part} at index {index}: {uri}"
            )));
        }
        Ok(uri)
    }
}

fn illegalArgument(message: impl std::fmt::Display) -> Failure {
    Failure(3, format!("java.lang.IllegalArgumentException: {message}"))
}

fn appendAuthority(out: &mut String, authority: &str) {
    let (user, server) = authority.split_once('@').unwrap_or(("", authority));
    let (host, port) = match server.rsplit_once(':') {
        Some((host, port)) if !port.contains(']') => (host, port),
        _ => (server, ""),
    };
    // A registry-based authority has no separate URI host or port. Jersey
    // uses its raw representation in that case.
    let literal = host.starts_with('[') && host.ends_with(']');
    let hostname = !host.is_empty()
        && host.trim_end_matches('.').split('.').all(|label| {
            !label.is_empty()
                && !label.starts_with('-')
                && !label.ends_with('-')
                && label
                    .bytes()
                    .all(|c| c.is_ascii_alphanumeric() || c == b'-')
        });
    let port = if port.is_empty() {
        None
    } else if let Ok(n) = port.parse::<i32>() {
        if !port.bytes().all(|b| b.is_ascii_digit()) {
            out.push_str(authority);
            return;
        }
        Some(n)
    } else {
        out.push_str(authority);
        return;
    };
    if !literal && !hostname {
        out.push_str(authority);
        return;
    }
    if !user.is_empty() {
        // As with the fragment, this is already a raw URI component.
        out.push_str(user);
        out.push('@');
    }
    out.push_str(host);
    if let Some(port) = port {
        out.push(':');
        out.push_str(&port.to_string());
    }
}

#[derive(Clone, Copy, Eq, PartialEq)]
enum Component {
    Path,
    QueryParam,
}

fn contextualEncode(out: &mut String, value: &str, kind: Component) {
    const HEX: &[u8] = b"0123456789ABCDEF";
    let mut template = false;
    for (i, c) in value.char_indices() {
        let safe = c.is_ascii_alphanumeric()
            || "-._~".contains(c)
            || match kind {
                Component::Path => "!$&'()*+,;=:@/".contains(c),
                Component::QueryParam => false,
            };
        let escaped = c == '%'
            && value
                .as_bytes()
                .get(i + 1..i + 3)
                .is_some_and(|pair| pair.iter().all(u8::is_ascii_hexdigit));
        if matches!(c, '{' | '}') {
            template = c == '{';
            out.push(c);
        } else if safe || escaped || template {
            out.push(c);
        } else if c == ' ' && kind == Component::QueryParam {
            out.push('+');
        } else {
            for &byte in &value.as_bytes()[i..i + c.len_utf8()] {
                out.push('%');
                out.push(HEX[usize::from(byte >> 4)] as char);
                out.push(HEX[usize::from(byte & 15)] as char);
            }
        }
    }
}

fn javaWhitespace(c: char) -> bool {
    matches!(c, '\u{1c}'..='\u{1f}')
        || (c.is_whitespace() && !matches!(c, '\u{85}' | '\u{a0}' | '\u{2007}' | '\u{202f}'))
}

fn nameStart(c: char) -> bool {
    if c.is_ascii() {
        return c == '_' || c.is_ascii_alphanumeric();
    }
    // UriTemplateParser reads UTF-16 chars, so a surrogate cannot start a name.
    if c.len_utf16() != 1 {
        return false;
    }
    static LETTER_OR_DIGIT: std::sync::OnceLock<Pattern> = std::sync::OnceLock::new();
    let pattern = LETTER_OR_DIGIT.get_or_init(|| {
        Pattern::compile(r"\p{javaLetterOrDigit}").expect("Java character property")
    });
    let mut buf = [0; 4];
    pattern
        .matches(c.encode_utf8(&mut buf))
        .is_ok_and(|m| m.is_some())
}

/// UriTemplate.createURI parses a whole component before resolving names.
/// build() has no positional arguments, so optional query and matrix variables
/// disappear, while the first required variable fails after syntax validation.
fn appendTemplate(out: &mut String, value: &str) -> HtsResult<()> {
    if !value.contains('{') {
        out.push_str(value);
        return Ok(());
    }
    let terminated = || {
        illegalArgument(format!(
        "Invalid syntax in the template \"{value}\". Check if a path parameter is terminated with a \"}}\"."
    ))
    };
    let illegal = |i: usize, c: char, reason: &str| {
        let pos = value[..i].encode_utf16().count();
        illegalArgument(format!(
            "Illegal character \"{c}\" at position {pos} is not allowed {reason} a name in a path template \"{value}\"."
        ))
    };
    let mut chars = value.char_indices();
    let mut names = Vec::<(&str, bool)>::new();
    while let Some((_, c)) = chars.next() {
        if c != '{' {
            out.push(c);
            continue;
        }
        let (mut start, mut first) = chars
            .by_ref()
            .find(|&(_, c)| !javaWhitespace(c))
            .ok_or_else(terminated)?;
        let prefix = first;
        let optional = matches!(prefix, '?' | ';');
        if optional {
            (start, first) = chars.next().ok_or_else(terminated)?;
        }
        if !nameStart(first) {
            return Err(illegal(start, first, "as a start of"));
        }
        let (end, delimiter) = chars
            .by_ref()
            .find(|&(_, c)| !(nameStart(c) || matches!(c, '-' | '.') || (optional && c == ',')))
            .ok_or_else(terminated)?;
        let name = &value[start..end];
        let spaced = delimiter == ' ';
        let (pos, delimiter) = if spaced {
            chars
                .by_ref()
                .find(|&(_, c)| !javaWhitespace(c))
                .ok_or_else(terminated)?
        } else {
            (end, delimiter)
        };
        let mut explicit = false;
        if delimiter == ':' && (!optional || spaced) {
            // Braces in regex quantifiers also count towards nesting.
            let mut depth = 1;
            let (close, _) = chars
                .by_ref()
                .find(|&(_, c)| {
                    match c {
                        '{' => depth += 1,
                        '}' => depth -= 1,
                        _ => {}
                    }
                    depth == 0
                })
                .ok_or_else(terminated)?;
            let expr = value[pos + 1..close].trim_matches(|c| c <= ' ');
            explicit = !expr.is_empty();
            if explicit && !optional && Pattern::compile(expr).is_err() {
                return Err(illegalArgument(format!(
                    "Invalid syntax for the expression \"{expr}\" associated with the name \"{name}\" in a path template \"{value}\"."
                )));
            }
        } else if delimiter != '}' {
            let reason = if spaced { "after" } else { "as a part of" };
            return Err(illegal(pos, delimiter, reason));
        }
        if !optional {
            if names
                .iter()
                .any(|&(other, regex)| name == other && (regex || explicit))
            {
                return Err(illegalArgument(format!(
                    "The name \"{name}\" is declared more than once with different regular expressions in a path template \"{value}\"."
                )));
            }
            names.push((name, explicit));
        }
        // The resolver uses Java's default ASCII \w character class.
        if !name.is_ascii() {
            out.push('{');
            if optional {
                out.push(prefix);
            }
            out.push_str(name);
            out.push('}');
        }
    }
    if let Some((name, _)) = names.into_iter().find(|(name, _)| name.is_ascii()) {
        return Err(illegalArgument(format!(
            "The template variable '{name}' has no value"
        )));
    }
    Ok(())
}
