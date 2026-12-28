use super::GATKHelpDocWorkUnitHandler;
use crate::runtime_utils_native::toolDisplayName;
use rupicard_barclay::help::{Class, DocWorkUnit, DocumentedFeature, Element, StringMap};
use rupicard_jdk::java::lang::throwable::JResult;
use std::borrow::Cow;
use std::collections::HashMap;

/// The compiler supplies the DocCommentTree rendering and its TEXT nodes
/// separately. A field can exist without having a documentation comment.
pub struct SourceField<'s> {
    pub name: &'s str,
    pub comment: Option<&'s str>,
    pub textNodes: &'s [&'s str],
}

/// Compiler source metadata in ElementScanner and DocTreeScanner order.
/// Inline tags carry the tag name without '@' and the rendered content nodes.
pub struct SourceClass<'s> {
    pub description: Option<&'s str>,
    pub firstSentence: &'s [&'s str],
    pub inlineTags: &'s [(&'s str, &'s [&'s str])],
    pub fields: &'s [SourceField<'s>],
}

pub struct ClassDocumentation {
    pub description: String,
    pub element: Element,
    text: HashMap<String, String>,
}

/// Class.getEnumConstants() order and the two sources of option summaries.
/// A class may be on the classpath but absent from the documentation source.
pub enum EnumDocumentation<'s> {
    ClpEnum(&'s [(&'s str, &'s str)]),
    Source {
        constants: &'s [&'s str],
        publicFields: &'s [&'s str],
        elements: Option<&'s [SourceField<'s>]>,
    },
}

#[derive(Default)]
pub struct DocletEnvironment {
    classes: HashMap<String, ClassDocumentation>,
    enums: HashMap<String, Vec<StringMap>>,
}

impl DocletEnvironment {
    /// Binary names retain '$' for nested classes. Later matching field
    /// elements replace earlier ones, as in Barclay FieldScanner.
    pub fn addClass(&mut self, binaryName: &str, source: SourceClass<'_>) {
        let mut element = Element::default();
        element.first_sentence = source.firstSentence.concat();
        for &(name, parts) in source.inlineTags {
            element.inline_tags.push((
                name.to_owned(), parts.iter().map(|&s| s.to_owned()).collect(),
            ));
        }
        let mut text = HashMap::new();
        for field in source.fields {
            element.declared_fields.push((
                field.name.to_owned(), field.comment.unwrap_or_default().to_owned(),
            ));
            text.insert(field.name.to_owned(), field.textNodes.join(" "));
        }
        self.classes.insert(binaryName.to_owned(), ClassDocumentation {
            description: source.description.unwrap_or_default().to_owned(), element, text,
        });
    }

    pub fn getTypeElement(&self, binaryName: &str) -> Option<&ClassDocumentation> {
        self.classes.get(binaryName)
    }

    /// Resolve enum labels once, including for collections of the same enum.
    /// ENUM_CONSTANT elements are separate from the class's FIELD elements.
    pub fn addEnum(&mut self, binaryName: &str, values: EnumDocumentation<'_>) {
        let mut rows = Vec::new();
        let mut add = |name: &str, summary: String| {
            let mut row = StringMap::default();
            row.put("name", name.to_owned());
            row.put("summary", summary);
            rows.push(row);
        };
        match values {
            EnumDocumentation::ClpEnum(constants) => {
                for &(name, summary) in constants { add(name, summary.to_owned()); }
            }
            EnumDocumentation::Source { constants, publicFields, elements: Some(fields) } => {
                for &name in constants {
                    let summary = if !publicFields.contains(&name) {
                        "No documentation available".to_owned()
                    } else {
                        fields.iter().rev().find(|f| f.name == name)
                            .map(|f| f.textNodes.join(" ")).unwrap_or_default()
                    };
                    add(name, summary);
                }
            }
            EnumDocumentation::Source { elements: None, .. } => {}
        }
        self.enums.insert(binaryName.to_owned(), rows);
    }

    pub fn docForEnumArgument(&self, binaryName: &str) -> &[StringMap] {
        self.enums.get(binaryName).map(Vec::as_slice).unwrap_or_default()
    }

    /// A matched but undocumented field has empty text. Only a missing
    /// field triggers the second lookup in the argument's declaring class.
    pub fn getDocCommentForField(
        &self, enclosing: &str, declaring: &str, field: &str,
    ) -> &str {
        self.classes.get(enclosing).and_then(|c| c.text.get(field))
            .or_else(|| self.classes.get(declaring).and_then(|c| c.text.get(field)))
            .map_or("", String::as_str)
    }
}

/// Loaded class information in the order supplied by the compiler.
pub struct CompiledFeature<'a> {
    pub binaryName: &'a str,
    pub class: &'a Class,
    pub feature: &'a DocumentedFeature,
    pub enabled: bool,
    pub hidden: bool,
    pub concrete: bool,
    pub deprecationDetail: Option<&'a str>,
    pub extraDocs: &'a [&'a str],
}

impl CompiledFeature<'_> {
    pub fn includeInDocs(&self, showHidden: bool) -> bool {
        self.enabled && self.concrete && (!self.hidden || showHidden)
    }

    pub fn getDestinationFilename(&self, extension: &str) -> String {
        format!("{}.{extension}", self.binaryName.replace('.', "_"))
    }
}

pub struct GATKDocWorkUnit<'a> {
    pub work: DocWorkUnit<'a, GATKHelpDocWorkUnitHandler<'a>>,
    name: Cow<'a, str>,
}

impl<'a> GATKDocWorkUnit<'a> {
    pub fn new(
        handler: GATKHelpDocWorkUnitHandler<'a>,
        classElement: Option<&'a Element>,
        clazz: Option<&'a Class>,
        feature: Option<&'a DocumentedFeature>,
    ) -> JResult<Self> {
        let env = handler.doclet.is_some_and(|doclet| doclet.has_environment());
        let work = DocWorkUnit::create(handler, env, classElement, clazz, feature)?;
        let name = toolDisplayName(Some(work.class))?;
        Ok(Self { work, name })
    }

    pub fn getName(&self) -> &str { &self.name }

    pub fn compareTo(&self, other: &GATKDocWorkUnit<'_>) -> i32 {
        self.compareName(other.getName())
    }

    // String.compareTo returns the difference of the first unequal UTF-16
    // units, or the difference of the lengths if one string is a prefix.
    pub fn compareName(&self, other: &str) -> i32 {
        let mut a = self.getName().encode_utf16();
        let mut b = other.encode_utf16();
        loop {
            match (a.next(), b.next()) {
                (Some(x), Some(y)) if x == y => {}
                (Some(x), Some(y)) => return i32::from(x) - i32::from(y),
                (Some(_), None) => return 1 + a.count() as i32,
                (None, Some(_)) => return -1 - b.count() as i32,
                (None, None) => return 0,
            }
        }
    }
}
