use super::{DocletEnvironment, GATKDocWorkUnit, GSONArgument};
use rupicard_barclay::help::{
    custom_bindings, null_pointer, ClassKind, HelpDoclet, Property, Rows, StringMap,
};
use rupicard_jdk::java::lang::throwable::{JResult, JavaException};
use std::borrow::Cow;

/// Generic field types retain their arguments. A raw Java collection has
/// no type arguments, which the WDL conversion must distinguish from a list.
pub enum FieldType<'a> {
    Class {
        name: &'a str,
        arguments: &'a [FieldType<'a>],
        isEnum: bool,
    },
    GenericArray(&'a FieldType<'a>),
    Wildcard(&'a str),
    Unknown(&'a str),
}

impl FieldType<'_> {
    pub fn argumentTypeString(&self) -> JResult<String> {
        match self {
            Self::Class { name, arguments, .. } => {
                let mut text = name.rsplit(['.', '$']).next().unwrap_or(name).to_owned();
                if !arguments.is_empty() {
                    text.push('[');
                    for (index, argument) in arguments.iter().enumerate() {
                        if index != 0 { text.push(','); }
                        text.push_str(&argument.argumentTypeString()?);
                    }
                    text.push(']');
                }
                Ok(text)
            }
            Self::GenericArray(t) => Ok(format!("{}[]", t.argumentTypeString()?)),
            Self::Wildcard(t) => Err(JavaException {
                class: "java.lang.RuntimeException",
                message: Some(format!("We don't support wildcards in arguments: {t}").into()),
            }),
            Self::Unknown(t) => Err(JavaException {
                class: "org.broadinstitute.barclay.help.DocException",
                message: Some(format!("Unknown type: {t}").into()),
            }),
        }
    }
}

/// The optional flag is the resolved NamedArgumentDefinition.isOptional()
/// after evaluating field defaults. Full names may be empty in annotations.
pub struct NamedField<'a> {
    pub fullName: &'a str,
    pub shortName: &'a str,
    pub optional: bool,
    pub common: bool,
    pub advanced: bool,
    pub hidden: bool,
    pub controlledByPlugin: bool,
    pub mutexTargets: &'a [&'a str],
}

/// Registered arguments in parser order. A positional definition has no
/// NamedField. Element counts come from the respective parser definitions.
pub struct CompiledArgument<'a> {
    pub declaringClass: &'a str,
    pub fieldName: &'a str,
    pub fieldType: FieldType<'a>,
    pub collection: bool,
    pub minElements: i32,
    pub maxElements: i32,
    pub named: Option<NamedField<'a>>,
    pub doc: &'a str,
    pub defaultValue: &'a str,
    pub numericBounds: Option<NumericBounds>,
    pub deprecationDetail: Option<&'a str>,
}

impl CompiledArgument<'_> {
    pub fn getLongName(&self) -> &str {
        self.named.as_ref().map(|n| n.fullName).filter(|s| !s.is_empty())
            .unwrap_or(self.fieldName)
    }

    pub fn isVisible(&self, showHidden: bool) -> bool {
        self.named.as_ref().is_none_or(|n| {
            !n.controlledByPlugin && (!n.hidden || showHidden)
        })
    }

    pub fn getDocCommentForField<'s>(
        &'s self, env: &'s DocletEnvironment, enclosing: &str,
    ) -> &'s str {
        if self.named.is_none() { self.doc }
        else { env.getDocCommentForField(enclosing, self.declaringClass, self.fieldName) }
    }

    pub fn getPossibleValues<'s>(&self, env: &'s DocletEnvironment) -> &'s [StringMap] {
        let mut target = &self.fieldType;
        if self.collection {
            if let FieldType::Class { arguments, .. } = target {
                match *arguments {
                    [] => {}
                    [FieldType::Class { arguments: nested, .. }] if nested.is_empty() => {
                        target = &arguments[0];
                    }
                    _ => return &[],
                }
            }
        }
        match target {
            FieldType::Class { name, isEnum: true, .. } => env.docForEnumArgument(name),
            _ => &[],
        }
    }

    pub fn exclusiveOf(&self) -> Cow<'_, str> {
        match self.named.as_ref().map(|n| n.mutexTargets) {
            None | Some([]) => Cow::Borrowed("NA"),
            Some([value]) => Cow::Borrowed(*value),
            Some(values) => Cow::Owned(values.join(", ")),
        }
    }

    pub fn attributes(&self) -> &'static str {
        let Some(named) = &self.named else { return "NA"; };
        match (!named.optional, self.deprecationDetail.is_some()) {
            (true, true) => "required, deprecated",
            (true, false) => "required",
            (false, true) => "deprecated",
            (false, false) => "NA",
        }
    }
}

/// Templates group the same sorted arguments into overlapping categories.
/// Gson consumes the sorted values without the template-only field metadata.
pub struct TemplateArguments<'a> {
    pub all: Vec<GSONArgument<'a>>,
    metadata: Vec<&'a CompiledArgument<'a>>,
}

impl<'a> TemplateArguments<'a> {
    pub fn get<'s>(&'s self, kind: &'s str)
        -> impl Iterator<Item = (&'s GSONArgument<'a>, &'a CompiledArgument<'a>)> + 's
    {
        self.all.iter().zip(self.metadata.iter().copied()).filter(move |(arg, _)| {
            kind == "all" || kind == arg.kind ||
                (kind == "deprecated" && arg.deprecationDetail.is_some())
        })
    }
}

/// Present only when the resolved field value implements java.lang.Number.
#[derive(Clone, Copy)]
pub struct NumericBounds {
    pub minValue: f64,
    pub maxValue: f64,
    pub minRecommendedValue: f64,
    pub maxRecommendedValue: f64,
}

/// Resolved metadata from Barclay. The comment and enum option summaries
/// come from the source reader or ClpEnum, independently of the annotation.
#[derive(Clone)]
pub struct NamedArgumentDefinition<'a, D = &'a str> {
    pub longName: &'a str,
    pub shortName: &'a str,
    pub doc: &'a str,
    pub docType: D,
    pub fulltext: &'a str,
    pub defaultValue: &'a str,
    pub numericBounds: Option<NumericBounds>,
    pub optional: bool,
    pub common: bool,
    pub advanced: bool,
    pub hidden: bool,
    pub controlledByPlugin: bool,
    pub deprecationDetail: Option<&'a str>,
    pub options: &'a [StringMap],
}

impl<D> NamedArgumentDefinition<'_, D> {
    pub(super) fn docKindOfArg(&self) -> &'static str {
        if self.controlledByPlugin { "dependent" }
        else if !self.optional { "required" }
        else if self.common { "common" }
        else if self.advanced { "advanced" }
        else if self.hidden { "hidden" }
        else { "optional" }
    }
}

#[derive(Clone, Copy)]
pub struct GATKHelpDocWorkUnitHandler<'a> {
    pub doclet: Option<&'a dyn HelpDoclet>,
}

impl<'a> GATKHelpDocWorkUnitHandler<'a> {
    pub fn new(doclet: Option<&'a dyn HelpDoclet>) -> Self { Self { doclet } }

    pub fn getTagFilterPrefix(&self) -> &'static str { "GATK" }

    pub fn addCommandLineArgumentBindings<'s>(
        &self, arguments: &[NamedArgumentDefinition<'s>], showHiddenFeatures: bool,
    ) -> Vec<GSONArgument<'s>> {
        let mut result: Vec<_> = arguments.iter()
            .filter(|arg| !arg.controlledByPlugin && (!arg.hidden || showHiddenFeatures))
            .map(GSONArgument::new)
            .collect();
        GSONArgument::sortArguments(&mut result);
        result
    }

    pub fn processCompiledArguments<'s>(
        &self, env: &'s DocletEnvironment, enclosing: &str,
        definitions: &'s [CompiledArgument<'s>], showHiddenFeatures: bool,
    ) -> JResult<TemplateArguments<'s>> {
        let mut result = Vec::with_capacity(definitions.len());
        if let Some(positional) = definitions.iter().find(|arg| arg.named.is_none()) {
            result.push((GSONArgument::positional(positional, env)?, positional));
        }
        for arg in definitions {
            let Some(named) = &arg.named else { continue; };
            if !arg.isVisible(showHiddenFeatures) { continue; }
            let definition = NamedArgumentDefinition {
                longName: arg.getLongName(),
                shortName: named.shortName,
                doc: arg.doc,
                docType: arg.fieldType.argumentTypeString()?,
                fulltext: arg.getDocCommentForField(env, enclosing),
                defaultValue: arg.defaultValue,
                numericBounds: arg.numericBounds,
                optional: named.optional,
                common: named.common,
                advanced: named.advanced,
                hidden: named.hidden,
                controlledByPlugin: named.controlledByPlugin,
                deprecationDetail: arg.deprecationDetail,
                options: arg.getPossibleValues(env),
            };
            result.push((GSONArgument::fromDefinition(definition), arg));
        }
        result.sort_by_cached_key(|(arg, _)| arg.sortKey());
        let (all, metadata) = result.into_iter().unzip();
        Ok(TemplateArguments { all, metadata })
    }

    pub fn getTemplateName(&self, workUnit: Option<&GATKDocWorkUnit<'_>>) -> JResult<&'static str> {
        let unit = workUnit.ok_or_else(|| null_pointer(
            r#"Cannot invoke "org.broadinstitute.barclay.help.DocWorkUnit.getClazz()" because "workUnit" is null"#
        ))?;
        Ok(match unit.work.class.kind {
            ClassKind::Metric => "metrics.template.html",
            _ => "generic.template.html",
        })
    }

    pub fn addCustomBindings(&self, current: Option<&mut GATKDocWorkUnit<'_>>) -> JResult<()> {
        let work = custom_bindings(
            self.doclet, current.map(|unit| &mut unit.work), self.getTagFilterPrefix(),
        )?;
        match work.class.kind {
            ClassKind::Command => {
                let properties = work.class.program.as_ref().ok_or_else(|| null_pointer(
                    r#"Cannot invoke "org.broadinstitute.barclay.argparser.CommandLineProgramProperties.summary()" because "clpProperties" is null"#
                ))?;
                // GATK keeps the short summary and the full Picard text separately.
                work.root.put("picardsummary", Property::Text(properties.summary.clone()));
            }
            ClassKind::Metric => {
                work.root.put("summary", Property::Text(work.summary.clone()));
                let metrics = Rows::default();
                for name in &work.class.public_fields {
                    if let Some(comment) = work.element.field_comment(name) {
                        let mut row = StringMap::default();
                        row.put("name", name.clone());
                        row.put("summary", comment.to_owned());
                        metrics.borrow_mut().push(row);
                    }
                }
                work.root.put("metrics", Property::Rows(metrics));
            }
            ClassKind::Other => {}
        }
        Ok(())
    }
}
