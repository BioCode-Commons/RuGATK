//! GATK extensions for production WDL and input JSON templates.
use super::{GATKWDLDoclet, WorkUnit};
use crate::gatk_help_doclet::{CompiledArgument, DocletEnvironment, FieldType};
use rupicard_barclay::help::{
    null_pointer, Bindings, ClassKind, Property, StringMap,
};
use rupicard_jdk::java::{
    lang::throwable::{JResult, JavaException},
    util::{linked_hash_map::LinkedHashMap, linked_hash_set::LinkedHashSet},
};
use std::borrow::Cow;

pub struct NamedArgument<'a> {
    pub longName: &'a str,
    pub declaringClass: &'a str,
    pub className: &'a str,
    pub collection: Option<&'a str>,
    pub enumType: bool,
    pub workflowOutput: bool,
    pub docType: &'a str,
    pub summary: &'a str,
}

pub struct ArgumentBindings {
    pub actualName: String,
    pub name: String,
    pub summary: String,
    pub wdlType: String,
}

#[derive(Clone, Copy, Default)]
pub struct WorkflowInput<'a> {
    pub requiredCompanions: &'a [&'a str],
    pub optionalCompanions: &'a [&'a str],
    pub localizationOptional: bool,
}

#[derive(Clone, Copy, Default)]
pub struct WorkflowOutput<'a> {
    pub requiredCompanions: &'a [&'a str],
    pub optionalCompanions: &'a [&'a str],
}

pub const POSITIONAL_ARGS: &str = "--positionalArgs";

/// The annotations belong to the underlying field, including for positional
/// declarations. The parser supplies at most one positional declaration.
pub struct CompiledWorkflowArgument<'a> {
    pub argument: &'a CompiledArgument<'a>,
    pub workflowInput: Option<WorkflowInput<'a>>,
    pub workflowOutput: Option<WorkflowOutput<'a>>,
}

pub struct PositionalArgument<'a> {
    pub argument: &'a CompiledArgument<'a>,
    pub name: &'static str,
    pub wdlName: &'static str,
    pub wdlType: String,
    pub wdlInputType: String,
    pub defaultValue: String,
    pub options: &'a [StringMap],
}

pub struct ArgumentSource<'a> {
    pub field: &'a CompiledArgument<'a>,
    pub fulltext: &'a str,
    pub options: &'a [StringMap],
}

pub struct CompiledBindings<'a> {
    pub workflow: WorkflowBindings,
    pub positional: Option<PositionalArgument<'a>>,
    sources: Vec<ArgumentSource<'a>>,
}

impl<'a> CompiledBindings<'a> {
    pub fn namedArguments(&self) -> impl Iterator<Item = (&WorkflowArgument, &ArgumentSource<'a>)> {
        self.workflow.arguments.iter().zip(&self.sources)
    }
}

/// Resolved Barclay metadata. The default is the documentation value before
/// WDL quoting. The original workflowOutput flag also denotes an output
/// when the annotation has no companion files.
pub struct ArgumentDefinition<'a> {
    pub argument: &'a NamedArgument<'a>,
    pub required: bool,
    pub defaultValue: &'a str,
    pub hidden: bool,
    pub controlledByPlugin: bool,
    pub workflowInput: Option<WorkflowInput<'a>>,
    pub workflowOutput: Option<WorkflowOutput<'a>>,
}

pub struct WorkflowArgument {
    pub actualName: String,
    pub name: String,
    pub summary: String,
    pub wdlType: String,
    pub wdlInputType: String,
    pub required: bool,
    pub defaultValue: String,
}

/// Typed template bindings for one work unit. Output maps and localization
/// use insertion order, companion maps use Java HashMap iteration order.
pub struct WorkflowBindings {
    pub arguments: Vec<WorkflowArgument>,
    pub runtimeOutputs: LinkedHashMap<String, String>,
    pub requiredOutputs: LinkedHashMap<String, String>,
    pub requiredCompanions: Bindings<Vec<StringMap>>,
    pub optionalCompanions: Bindings<Vec<StringMap>>,
    pub localizationOptional: LinkedHashSet<String>,
}

impl WorkflowBindings {
    fn new() -> Self {
        Self {
            arguments: Vec::new(),
            runtimeOutputs: LinkedHashMap::new(),
            requiredOutputs: LinkedHashMap::new(),
            requiredCompanions: Bindings::default(),
            optionalCompanions: Bindings::default(),
            localizationOptional: LinkedHashSet::withCapacity(16).expect("valid capacity"),
        }
    }

    fn createCompanionMapEntry(target: &str, companion: String) -> StringMap {
        let mut row = StringMap::default();
        row.put("name", companion);
        row.put("summary", format!("Companion resource for {}", &target[2..]));
        row
    }

    fn addOutput(&mut self, name: &str, wdlType: &str, required: bool) {
        self.runtimeOutputs.put(name.to_owned(), wdlType.to_owned());
        if required {
            self.requiredOutputs.put(name.to_owned(), wdlType.to_owned());
        }
    }

    fn propagateWorkflowAttributes(
        &mut self,
        input: Option<WorkflowInput<'_>>,
        output: Option<WorkflowOutput<'_>>,
        targetName: &str, targetType: &str, targetRequired: bool,
    ) {
        let mut required = Vec::new();
        let mut optional = Vec::new();
        let mut record = |companion: String, isRequired: bool| {
            let row = Self::createCompanionMapEntry(targetName, companion);
            if isRequired && targetRequired {
                required.push(row);
            } else {
                optional.push(row);
            }
        };
        if let Some(input) = input {
            if input.localizationOptional {
                self.localizationOptional.add(targetName.to_owned());
            }
            for (names, isRequired) in [
                (input.requiredCompanions, true), (input.optionalCompanions, false),
            ] {
                for name in names {
                    let option = format!("--{name}");
                    if input.localizationOptional {
                        self.localizationOptional.add(option.clone());
                    }
                    record(option, isRequired);
                }
            }
        }
        if let Some(output) = output {
            self.addOutput(targetName, targetType, targetRequired);
            for (names, isRequired) in [
                (output.requiredCompanions, true), (output.optionalCompanions, false),
            ] {
                for name in names {
                    let option = format!("--{name}");
                    self.addOutput(&option, targetType, isRequired && targetRequired);
                    record(option, isRequired);
                }
            }
        }
        // Barclay installs empty lists too, even for unannotated arguments.
        self.requiredCompanions.put(targetName, required);
        self.optionalCompanions.put(targetName, optional);
    }
}

#[derive(Clone, Copy)]
pub struct GATKWDLWorkUnitHandler<'a> {
    pub doclet: &'a GATKWDLDoclet,
}

impl<'a> GATKWDLWorkUnitHandler<'a> {
    pub fn new(doclet: &'a GATKWDLDoclet) -> Self { Self { doclet } }
    pub fn getTemplateName(&self) -> &'static str { "wdlToolTemplate.wdl.ftl" }
    pub fn getDestinationFilename(&self, unit: &WorkUnit<'_>) -> String {
        format!("{}.wdl", unit.doc.class.simple_name)
    }
    pub fn getJSONFilename(&self, unit: &WorkUnit<'_>) -> String {
        format!("{}Inputs.json", unit.doc.class.simple_name)
    }

    pub fn transformToWDLType(class: &str) -> Option<(&str, &'static str)> {
        let kind = match class {
            "org.broadinstitute.hellbender.engine.GATKPath"
            | "org.broadinstitute.hellbender.engine.FeatureInput" | "java.io.File" => "File",
            "htsjdk.samtools.util.Iso8601Date" | "java.util.Date"
            | "picard.illumina.parser.ReadStructure" | "java.lang.String"
            | "java.net.URI" | "java.net.URL" => "String",
            "boolean" | "java.lang.Boolean" => "Boolean",
            "byte" | "java.lang.Byte" | "int" | "java.lang.Integer" | "long" | "java.lang.Long" => "Int",
            "float" | "java.lang.Float" | "double" | "java.lang.Double" => "Float",
            _ => return None,
        };
        Some((simpleName(class), kind))
    }

    pub fn transformToWDLCollectionType(class: &str) -> Option<(&str, &'static str)> {
        match class {
            "java.util.Collection" | "java.util.List" | "java.util.ArrayList"
            | "java.util.Set" | "java.util.EnumSet" => Some((simpleName(class), "Array")),
            _ => None,
        }
    }

    pub fn convertJavaTypeToWDLType(
        workflowOutput: bool, argumentClass: &str, enumType: bool, docType: &str, source: &str,
    ) -> JResult<String> {
        let unknown = |class| JavaException {
            class,
            message: Some(format!(
                "Don't know how to convert Java type class {argumentClass} in {source} to a corresponding WDL type. The WDL generator type converter code must be updated to support this Java type."
            ).into()),
        };
        if argumentClass == "org.broadinstitute.hellbender.engine.FeatureInput" {
            if !docType.contains("FeatureInput") {
                return Err(unknown("org.broadinstitute.hellbender.exceptions.GATKException"));
            }
            // GATK replaces only the first FeatureInput[alphanumeric-or-?]
            // and then applies the output rule to the entire resulting type.
            let mut converted = docType.to_owned();
            for (offset, matched) in docType.match_indices("FeatureInput[") {
                let start = offset + matched.len();
                let Some(end) = docType[start..].find(']') else { break; };
                if end > 0 && docType[start..start + end].bytes()
                    .all(|c| c.is_ascii_alphanumeric() || c == b'?')
                {
                    converted.replace_range(offset..start + end + 1, "File");
                    break;
                }
            }
            if workflowOutput && converted == "File" { converted = "String".into(); }
            return Ok(converted);
        }
        if let Some((key, kind)) = Self::transformToWDLType(argumentClass) {
            let replacement = if workflowOutput && kind == "File" { "String" } else { kind };
            return Ok(docType.replace(key, replacement));
        }
        if enumType { return Ok(docType.replace(simpleName(argumentClass), "String")); }
        Err(unknown("java.lang.RuntimeException"))
    }

    fn argumentDocType<'s>(arg: &NamedArgument<'s>) -> JResult<Option<Cow<'s, str>>> {
        if arg.declaringClass == "org.broadinstitute.barclay.argparser.SpecialArgumentsCollection" {
            return Ok(None);
        }
        let doc = if let Some(collection) = arg.collection {
            let (key, replacement) = Self::transformToWDLCollectionType(collection)
                .ok_or_else(|| JavaException {
                    class: "java.lang.IllegalArgumentException",
                    message: Some(format!("Unrecognized collection type {collection} for argument {} in work unit {}.Argument collection type must be one of List or Set.", arg.longName, arg.declaringClass).into()),
                })?;
            Cow::Owned(arg.docType.replace(key, replacement))
        } else {
            Cow::Borrowed(arg.docType)
        };
        Ok(Some(doc))
    }

    fn bindNamedArgument(
        arg: &NamedArgument<'_>, doc: &str, asOutputInput: bool,
    ) -> JResult<ArgumentBindings> {
        let mut name = arg.longName.replace('-', "_");
        if matches!(name.as_str(),
            "after" | "alias" | "Array" | "as" | "boolean" | "call" | "else" | "equal" |
            "float" | "if" | "import" | "in" | "input" | "integer" | "meta" | "none" |
            "not" | "null" | "object" | "output" | "parameter_meta" | "runtime" | "scatter" |
            "string" | "struct" | "task" | "then" | "version" | "workflow"
        ) { name.push_str("_arg"); }
        let wdlType = Self::convertJavaTypeToWDLType(
            asOutputInput, arg.className, arg.enumType, doc, arg.declaringClass,
        )?;
        Ok(ArgumentBindings {
            actualName: format!("--{}", arg.longName),
            name: format!("--{name}"),
            summary: arg.summary.replace(['"', '\'', '\n'], ""),
            wdlType,
        })
    }

    /// Retain the original single-argument API, whose type is the input type.
    pub fn processNamedArgument(&self, arg: &NamedArgument<'_>) -> JResult<Option<ArgumentBindings>> {
        let Some(doc) = Self::argumentDocType(arg)? else { return Ok(None); };
        Self::bindNamedArgument(arg, &doc, arg.workflowOutput).map(Some)
    }

    fn defaultValueAsJSON(wdlType: &str, value: &str) -> String {
        if matches!(value, "null" | "\"\"") {
            return value.to_owned();
        }
        if value == "[]" {
            return "null".into();
        }
        if wdlType == "Array[String]" && value.starts_with('[') && value.ends_with(']') {
            // Java String.split(",") discards trailing empty tokens. String.trim
            // removes only characters up to and including the ASCII space.
            let items = value[1..value.len() - 1].trim_end_matches(',');
            let mut json = String::from("[");
            if !items.is_empty() {
                for (i, part) in items.split(',').enumerate() {
                    if i != 0 { json.push(','); }
                    json.push('"');
                    json.push_str(part.trim_matches(|c: char| c <= ' '));
                    json.push('"');
                }
            }
            json.push(']');
            return json;
        }
        if wdlType == "String" || (wdlType == "Float" &&
            (value.eq_ignore_ascii_case("Infinity") || value.eq_ignore_ascii_case("Nan")))
        {
            return format!("\"{value}\"");
        }
        value.to_owned()
    }

    fn propagateArgument(
        definition: &ArgumentDefinition<'_>, bindings: &mut WorkflowBindings,
    ) -> JResult<()> {
        let arg = definition.argument;
        let Some(doc) = Self::argumentDocType(arg)? else { return Ok(()); };
        let output = definition.workflowOutput.or_else(|| {
            arg.workflowOutput.then(WorkflowOutput::default)
        });
        let ArgumentBindings { actualName, name, summary, wdlType } =
            Self::bindNamedArgument(arg, &doc, false)?;
        // Output paths are supplied as strings but emitted as files. Retain
        // GATK's separate conversion rule for parameterized file arguments.
        let wdlInputType = if output.is_some() &&
            matches!(Self::transformToWDLType(arg.className), Some((_, "File")))
        {
            Self::convertJavaTypeToWDLType(true, arg.className, arg.enumType, &doc, arg.declaringClass)?
        } else {
            wdlType.clone()
        };
        let argument = WorkflowArgument {
            required: definition.required || name == POSITIONAL_ARGS,
            defaultValue: Self::defaultValueAsJSON(&wdlType, definition.defaultValue),
            actualName, name, summary, wdlType, wdlInputType,
        };
        bindings.propagateWorkflowAttributes(
            definition.workflowInput, output, &argument.name, &argument.wdlType, argument.required,
        );
        bindings.arguments.push(argument);
        Ok(())
    }

    /// Named definitions must be supplied in parser order, before template sorting.
    pub fn addCommandLineArgumentBindings(
        &self, definitions: &[ArgumentDefinition<'_>],
    ) -> JResult<WorkflowBindings> {
        let mut bindings = WorkflowBindings::new();
        for definition in definitions {
            if definition.controlledByPlugin || (definition.hidden && !self.doclet.showHiddenFeatures) {
                continue;
            }
            Self::propagateArgument(definition, &mut bindings)?;
        }
        // Barclay sorts the displayed list only, leaving output order intact.
        bindings.arguments.sort_by_cached_key(|arg| {
            arg.name[2..].to_lowercase().encode_utf16().collect::<Vec<_>>()
        });
        Ok(bindings)
    }

    /// Resolve the element class separately from the outer collection class.
    /// Java validates generic arity before attempting the type conversion.
    fn fieldClasses<'s>(
        field: &'s CompiledArgument<'_>,
    ) -> JResult<(&'s str, bool, Option<&'s str>)> {
        let unsupported = |class, detail: String| JavaException {
            class, message: Some(detail.into()),
        };
        let runtime = "java.lang.RuntimeException";
        let FieldType::Class { name, arguments, isEnum } = &field.fieldType else {
            return Err(unsupported(runtime, format!(
                "WDL generation can't find class {} for class {}",
                field.fieldType.argumentTypeString()?, field.declaringClass,
            )));
        };
        if !field.collection { return Ok((*name, *isEnum, None)); }
        let kind = match *name {
            "java.util.List" | "java.util.Collection" | "java.util.Set" => "interface",
            _ => "class",
        };
        if Self::transformToWDLCollectionType(name).is_none() {
            return Err(unsupported("java.lang.IllegalArgumentException", format!(
                "Unrecognized collection type {kind} {name} for argument {} in work unit class {}.Argument collection type must be one of List or Set.",
                field.fieldName, field.declaringClass,
            )));
        }
        if arguments.is_empty() {
            return Err(unsupported(runtime, format!(
                "Generic type must have a ParameterizedType (class {kind} {name} for argument {}/class {})",
                field.fieldName, field.declaringClass,
            )));
        }
        if arguments.len() != 1 {
            return Err(unsupported(runtime, format!(
                "Generating WDL for tools with arguments that have types that require multiple type parameters is not supported (class {kind} {name} for arg {} in class {} has multiple type parameters).",
                field.fieldName, field.declaringClass,
            )));
        }
        let FieldType::Class { name: inner, arguments: nested, isEnum } = &arguments[0] else {
            return Err(unsupported(runtime, format!(
                "WDL generation can't find class {} for class {}",
                arguments[0].argumentTypeString()?, field.declaringClass,
            )));
        };
        if nested.len() > 1 {
            return Err(unsupported(runtime, format!(
                "Generating WDL for tools with args with multiple type parameters is not supported (class {kind} {name} for arg {} in class {} has multiple type parameters).",
                field.fieldName, field.declaringClass,
            )));
        }
        Ok((*inner, *isEnum, Some(*name)))
    }

    fn processPositionalArguments<'s>(
        definition: &CompiledWorkflowArgument<'s>, bindings: &mut WorkflowBindings,
        env: &'s DocletEnvironment,
    ) -> JResult<PositionalArgument<'s>> {
        let arg = definition.argument;
        let mut docType = arg.fieldType.argumentTypeString()?;
        let (class, isEnum, collection) = Self::fieldClasses(arg)?;
        if let Some((key, value)) = collection.and_then(Self::transformToWDLCollectionType) {
            docType = docType.replace(key, value);
        }
        let source = format!("class {}", arg.declaringClass);
        let wdlType = Self::convertJavaTypeToWDLType(false, class, isEnum, &docType, &source)?;
        let wdlInputType = if definition.workflowOutput.is_some() {
            Self::convertJavaTypeToWDLType(true, class, isEnum, &docType, &source)?
        } else {
            wdlType.clone()
        };
        // Barclay leaves the displayed name unchanged but uses a separate
        // key for workflow resources. Positional arguments are required.
        bindings.propagateWorkflowAttributes(
            definition.workflowInput, definition.workflowOutput, POSITIONAL_ARGS, &wdlType, true,
        );
        Ok(PositionalArgument {
            argument: arg, name: "[NA - Positional]", wdlName: POSITIONAL_ARGS,
            defaultValue: Self::defaultValueAsJSON(&wdlType, "NA"), wdlType, wdlInputType,
            options: arg.getPossibleValues(env),
        })
    }

    pub fn processCompiledArguments<'s>(
        &self, env: &'s DocletEnvironment, enclosing: &str,
        definitions: &[CompiledWorkflowArgument<'s>],
    ) -> JResult<CompiledBindings<'s>> {
        let mut workflow = WorkflowBindings::new();
        let positional = definitions.iter()
            .find(|d| d.argument.named.is_none())
            .map(|d| Self::processPositionalArguments(d, &mut workflow, env)).transpose()?;
        let mut named = Vec::with_capacity(definitions.len());
        for definition in definitions {
            let arg = definition.argument;
            let Some(flags) = &arg.named else { continue; };
            if arg.declaringClass == "org.broadinstitute.barclay.argparser.SpecialArgumentsCollection"
                || !arg.isVisible(self.doclet.showHiddenFeatures)
            {
                continue;
            }
            let doc = arg.fieldType.argumentTypeString()?;
            let (className, enumType, collection) = Self::fieldClasses(arg)?;
            let source = format!("class {}", arg.declaringClass);
            let field = NamedArgument {
                longName: arg.getLongName(), declaringClass: &source,
                className, collection, enumType, docType: &doc,
                workflowOutput: definition.workflowOutput.is_some(), summary: arg.doc,
            };
            let resolved = ArgumentDefinition {
                argument: &field, required: !flags.optional,
                defaultValue: if doc == "String" && arg.defaultValue.is_empty() {
                    "\"\""
                } else { arg.defaultValue },
                hidden: flags.hidden, controlledByPlugin: flags.controlledByPlugin,
                workflowInput: definition.workflowInput, workflowOutput: definition.workflowOutput,
            };
            Self::propagateArgument(&resolved, &mut workflow)?;
            named.push(ArgumentSource {
                field: arg, fulltext: arg.getDocCommentForField(env, enclosing),
                options: arg.getPossibleValues(env),
            });
        }
        let mut pairs: Vec<_> = workflow.arguments.drain(..).zip(named).collect();
        pairs.sort_by_cached_key(|(arg, _)| {
            arg.name[2..].to_lowercase().encode_utf16().collect::<Vec<_>>()
        });
        let mut sources = Vec::with_capacity(pairs.len());
        for (argument, source) in pairs {
            workflow.arguments.push(argument);
            sources.push(source);
        }
        Ok(CompiledBindings { workflow, positional, sources })
    }

    pub fn addCustomBindings(&self, unit: &mut WorkUnit<'_>) -> JResult<()> {
        // Barclay skips the source scanner entirely when the tag prefix is empty.
        let doc = &mut unit.doc;
        if doc.class.kind == ClassKind::Command {
            let properties = doc.class.program.as_ref().ok_or_else(|| null_pointer(
                r#"Cannot invoke "org.broadinstitute.barclay.argparser.CommandLineProgramProperties.summary()" because "clpProperties" is null"#
            ))?;
            doc.root.put("picardsummary", Property::Text(properties.summary.clone()));
        }
        if let Some(dir) = self.doclet.getBuildDir() {
            doc.root.put("buildDir", Property::Text(dir.to_owned()));
        }
        Ok(())
    }
}

fn simpleName(name: &str) -> &str {
    name.rsplit(['.', '$']).next().unwrap_or(name)
}
