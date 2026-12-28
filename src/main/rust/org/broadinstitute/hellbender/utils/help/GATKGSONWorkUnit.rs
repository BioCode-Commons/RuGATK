use super::{CompiledArgument, DocletEnvironment, GATKDocWorkUnit, NamedArgumentDefinition};
use rupicard_barclay::help::{null_pointer, Property, StringMap};
use rupicard_jdk::java::lang::{double, throwable::{JResult, JavaException}};
use std::borrow::Cow;
use std::fmt::Write;

/// Barclay GSONArgument uses strings for the bounds and required flag.
/// A present deprecation detail, even an empty one, denotes a deprecated field.
pub struct GSONArgument<'a> {
    pub summary: &'a str,
    pub name: String,
    pub synonyms: String,
    pub argumentType: Cow<'a, str>,
    pub required: &'static str,
    pub fulltext: &'a str,
    pub defaultValue: &'a str,
    pub minValue: Cow<'static, str>,
    pub maxValue: Cow<'static, str>,
    pub minRecValue: Cow<'static, str>,
    pub maxRecValue: Cow<'static, str>,
    pub kind: &'static str,
    pub deprecationDetail: Option<&'a str>,
    pub options: &'a [StringMap],
}

impl<'a> GSONArgument<'a> {
    pub fn new(arg: &NamedArgumentDefinition<'a>) -> Self {
        Self::fromDefinition(arg.clone())
    }

    pub(super) fn fromDefinition<D: Into<Cow<'a, str>>>(arg: NamedArgumentDefinition<'a, D>) -> Self {
        fn number(value: Option<f64>) -> Cow<'static, str> {
            value.map_or(Cow::Borrowed("NA"), |x| Cow::Owned(double::toString(x)))
        }
        let bounds = arg.numericBounds;
        let kind = arg.docKindOfArg();
        let argumentType = arg.docType.into();
        let defaultValue = if argumentType == "String" && arg.defaultValue.is_empty() {
            "\"\""
        } else {
            arg.defaultValue
        };
        let short = !arg.shortName.is_empty();
        let long = !arg.longName.is_empty();
        Self {
            summary: arg.doc,
            name: if long { format!("--{}", arg.longName) } else { format!("-{}", arg.shortName) },
            synonyms: if short && long { format!("-{}", arg.shortName) } else { "NA".into() },
            argumentType,
            required: if arg.optional { "no" } else { "yes" },
            fulltext: arg.fulltext,
            defaultValue,
            minValue: number(bounds.map(|b| b.minValue)),
            maxValue: number(bounds.map(|b| b.maxValue)),
            minRecValue: number(bounds.map(|b| b.minRecommendedValue)
                .filter(|&x| x != f64::NEG_INFINITY)),
            maxRecValue: number(bounds.map(|b| b.maxRecommendedValue)
                .filter(|&x| x != f64::INFINITY)),
            kind,
            deprecationDetail: arg.deprecationDetail,
            options: arg.options,
        }
    }

    pub(super) fn positional(
        arg: &'a CompiledArgument<'_>, env: &'a DocletEnvironment,
    ) -> JResult<Self> {
        Ok(Self {
            summary: arg.doc, name: "[NA - Positional]".into(), synonyms: "NA".into(),
            argumentType: Cow::Owned(arg.fieldType.argumentTypeString()?),
            required: "yes", fulltext: arg.doc, defaultValue: "NA",
            minValue: Cow::Borrowed("NA"), maxValue: Cow::Borrowed("NA"),
            minRecValue: Cow::Borrowed("NA"), maxRecValue: Cow::Borrowed("NA"),
            kind: "positional", deprecationDetail: arg.deprecationDetail,
            options: arg.getPossibleValues(env),
        })
    }

    pub(super) fn sortKey(&self) -> Vec<u16> {
        if self.kind == "positional" {
            "Positional".encode_utf16().collect()
        } else {
            self.name.strip_prefix("--").or_else(|| self.name.strip_prefix('-'))
                .unwrap_or(&self.name).to_lowercase().encode_utf16().collect()
        }
    }

    pub(super) fn sortArguments(args: &mut [Self]) {
        args.sort_by_cached_key(Self::sortKey);
    }

    fn write(&self, json: &mut Gson) {
        json.object(|json| {
            for (key, value) in [
                ("summary", self.summary), ("name", self.name.as_str()),
                ("synonyms", self.synonyms.as_str()), ("type", self.argumentType.as_ref()),
                ("required", self.required), ("fulltext", self.fulltext),
                ("defaultValue", self.defaultValue), ("minValue", self.minValue.as_ref()),
                ("maxValue", self.maxValue.as_ref()), ("minRecValue", self.minRecValue.as_ref()),
                ("maxRecValue", self.maxRecValue.as_ref()), ("kind", self.kind),
            ] {
                json.text(key, value);
            }
            json.boolean("deprecated", self.deprecationDetail.is_some());
            if let Some(detail) = self.deprecationDetail {
                json.text("deprecationDetail", detail);
            }
            json.array("options", self.options, |json, fields| {
                json.object(|json| {
                    for (k, v) in fields.entries() { json.text(k, v); }
                });
            });
        });
    }

    pub fn toJson(&self) -> String {
        let mut json = Gson::default();
        self.write(&mut json);
        json.out
    }
}

/// GSONWorkUnit fields refer to the final template bindings, not to
/// DocumentedFeature defaults before custom bindings have been applied.
pub struct GATKGSONWorkUnit<'a> {
    pub summary: &'a str,
    pub arguments: Option<&'a Property>,
    pub description: &'a str,
    pub name: &'a str,
    pub group: &'a str,
    pub beta: bool,
    pub experimental: bool,
    pub deprecated: bool,
    pub walkerType: Option<&'a str>,
}

pub(super) fn asText(property: &Property) -> JResult<&str> {
    match property {
        Property::Text(text) => Ok(text),
        Property::Rows(_) => Err(JavaException {
            class: "java.lang.ClassCastException",
            message: Some("Expected a string documentation binding".into()),
        }),
    }
}

impl<'a> GATKGSONWorkUnit<'a> {
    pub fn new(unit: &'a GATKDocWorkUnit<'_>) -> JResult<Self> {
        let get = |key: &str| -> JResult<&'a str> {
            let value = unit.work.root.get(key).ok_or_else(|| null_pointer(
                r#"Cannot invoke "Object.toString()" because the return value of "org.broadinstitute.barclay.help.DocWorkUnit.getProperty(String)" is null"#
            ))?;
            asText(value)
        };
        Ok(Self {
            summary: get("summary")?,
            arguments: unit.work.root.get("gson-arguments"),
            description: get("description")?,
            name: get("name")?,
            group: get("group")?,
            beta: get("beta")?.eq_ignore_ascii_case("true"),
            experimental: get("experimental")?.eq_ignore_ascii_case("true"),
            deprecated: get("deprecated")?.eq_ignore_ascii_case("true"),
            walkerType: None,
        })
    }

    pub fn setWalkerType(&mut self, walkerType: Option<&'a str>) {
        self.walkerType = walkerType;
    }

    /// The typed arguments replace the flat Rows view for JSON. A missing
    /// argument list is omitted, while a present empty list renders as [].
    pub fn toJsonWithArguments(&self, arguments: Option<&[GSONArgument<'_>]>) -> String {
        let mut json = Gson::default();
        json.object(|json| {
            // Gson visits the subclass fields before the inherited fields.
            if let Some(walker) = self.walkerType { json.text("walkerType", walker); }
            json.text("summary", self.summary);
            if let Some(arguments) = arguments {
                json.array("arguments", arguments, |json, argument| argument.write(json));
            }
            json.text("description", self.description);
            json.text("name", self.name);
            json.text("group", self.group);
            json.boolean("beta", self.beta);
            json.boolean("experimental", self.experimental);
            json.boolean("deprecated", self.deprecated);
        });
        json.out
    }
}

/// GsonBuilder.setPrettyPrinting() with the default HTML-safe string escapes.
#[derive(Default)]
struct Gson {
    out: String,
    depth: usize,
    first: bool,
}

impl Gson {
    fn quoted(&mut self, text: &str) {
        self.out.push('"');
        for c in text.chars() {
            match c {
                '"' => self.out.push_str("\\\""),
                '\\' => self.out.push_str("\\\\"),
                '\t' => self.out.push_str("\\t"),
                '\n' => self.out.push_str("\\n"),
                '\r' => self.out.push_str("\\r"),
                '\u{08}' => self.out.push_str("\\b"),
                '\u{0c}' => self.out.push_str("\\f"),
                '\0'..='\u{1f}' | '<' | '>' | '&' | '=' | '\'' | '\u{2028}' | '\u{2029}' => {
                    write!(&mut self.out, "\\u{:04x}", c as u32).expect("String write");
                }
                _ => self.out.push(c),
            }
        }
        self.out.push('"');
    }

    fn indent(&mut self) {
        self.out.push('\n');
        for _ in 0..self.depth { self.out.push_str("  "); }
    }

    fn item(&mut self) {
        if !self.first { self.out.push(','); }
        self.first = false;
        self.indent();
    }

    fn field(&mut self, name: &str) {
        self.item();
        self.quoted(name);
        self.out.push_str(": ");
    }

    fn text(&mut self, name: &str, value: &str) {
        self.field(name);
        self.quoted(value);
    }

    fn boolean(&mut self, name: &str, value: bool) {
        self.field(name);
        self.out.push_str(if value { "true" } else { "false" });
    }

    fn object(&mut self, fields: impl FnOnce(&mut Self)) {
        self.out.push('{');
        self.depth += 1;
        self.first = true;
        fields(self);
        self.depth -= 1;
        if !self.first { self.indent(); }
        self.first = false;
        self.out.push('}');
    }

    fn array<T>(&mut self, name: &str, values: &[T], write: impl Fn(&mut Self, &T)) {
        self.field(name);
        self.out.push('[');
        self.depth += 1;
        self.first = true;
        for value in values {
            self.item();
            write(self, value);
        }
        self.depth -= 1;
        if !values.is_empty() { self.indent(); }
        self.first = false;
        self.out.push(']');
    }
}
