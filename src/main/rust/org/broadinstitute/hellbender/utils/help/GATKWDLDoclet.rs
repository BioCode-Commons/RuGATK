//! Production workflow exports using the Barclay work unit and GATK templates.
#![allow(non_snake_case)]

#[path = "GATKWDLWorkUnitHandler.rs"]
mod handler;
pub use handler::{
    ArgumentBindings, ArgumentDefinition, ArgumentSource, CompiledBindings,
    CompiledWorkflowArgument, GATKWDLWorkUnitHandler, NamedArgument, PositionalArgument,
    WorkflowArgument, WorkflowBindings, WorkflowInput, WorkflowOutput, POSITIONAL_ARGS,
};

use crate::gatk_help_doclet::{
    addHighLevelBindings, addIndexBindings, indexDataMap, CompiledFeature, DocSettings,
    DocletEnvironment,
};
use crate::help_constants::getSuperCategoryProperty;
use rupicard_barclay::help::{Class, DocWorkUnit, DocumentedFeature, Element, HelpDoclet, Rows, StringMap};
use rupicard_jdk::java::lang::throwable::{JResult, JavaException};
use std::collections::HashSet;
use std::path::Path;

pub const OPT_BUILD_DIR: &str = "-build-dir";
const DOC_EXCEPTION: &str = "org.broadinstitute.barclay.help.DocException";

pub struct WorkflowProperties<'a> {
    pub memory: &'a str,
    pub disks: &'a str,
    pub cpu: i32,
    pub preEmptible: i32,
    pub bootDiskSizeGb: i32,
}

pub struct WorkUnit<'a> {
    pub doc: DocWorkUnit<'a, GATKWDLWorkUnitHandler<'a>>,
    pub workflowProperties: StringMap,
    pub arguments: Vec<ArgumentBindings>,
}

pub struct WorkflowDocumentationInput<'a> {
    pub feature: CompiledFeature<'a>,
    pub workflow: Option<&'a WorkflowProperties<'a>>,
    pub arguments: &'a [CompiledWorkflowArgument<'a>],
    pub defaultPlugins: &'a [(&'a str, Rows)],
}

/// WDL has a distinct input type for file outputs. Keep the complete
/// resource and argument bindings available to every production template.
pub enum WorkflowTemplate<'s, 'a> {
    Tool {
        template: &'s str,
        unit: &'s WorkUnit<'a>,
        bindings: &'s CompiledBindings<'a>,
    },
    Index {
        template: &'static str,
        data: &'s Rows,
        groups: &'s Rows,
        timestamp: &'s str,
        version: &'s str,
    },
}

#[derive(Default)]
pub struct GATKWDLDoclet {
    pub source_available: bool,
    pub showHiddenFeatures: bool,
    buildDir: Option<String>,
}

impl HelpDoclet for GATKWDLDoclet {
    fn has_environment(&self) -> bool { self.source_available }
}

impl GATKWDLDoclet {
    pub fn getIndexFileExtension(&self) -> &'static str { "html" }
    pub fn getIndexTemplateName(&self) -> &'static str { "wdlIndexTemplate.html.ftl" }
    pub fn getBuildDir(&self) -> Option<&str> { self.buildDir.as_deref() }

    pub fn getSupportedOptions<'a>(&self, inherited: &[&'a str]) -> Vec<&'a str> {
        let mut options = inherited.to_vec();
        if !options.contains(&OPT_BUILD_DIR) { options.push(OPT_BUILD_DIR); }
        options
    }

    pub fn process(&mut self, option: &str, arguments: &[String]) -> JResult<bool> {
        if option != OPT_BUILD_DIR { return Ok(false); }
        self.buildDir = Some(arguments.first().ok_or_else(|| JavaException {
            class: "java.lang.IndexOutOfBoundsException",
            message: Some("Index 0 out of bounds for length 0".into()),
        })?.clone());
        Ok(true)
    }

    pub fn createWorkUnit<'a>(
        &'a self, element: &'a Element, class: &'a Class, feature: &'a DocumentedFeature,
        hidden: bool, concrete: bool, workflow: Option<&WorkflowProperties<'_>>,
    ) -> JResult<Option<WorkUnit<'a>>> {
        self.createWorkUnitForClass(element, class, feature, hidden, concrete, workflow, &class.simple_name)
    }

    fn createWorkUnitForClass<'a>(
        &'a self, element: &'a Element, class: &'a Class, feature: &'a DocumentedFeature,
        hidden: bool, concrete: bool, workflow: Option<&WorkflowProperties<'_>>, binaryName: &str,
    ) -> JResult<Option<WorkUnit<'a>>> {
        if !concrete || (hidden && !self.showHiddenFeatures) { return Ok(None); }
        let Some(props) = workflow else { return Ok(None); };
        if class.program.is_none() {
            return Err(JavaException {
                class: DOC_EXCEPTION,
                message: Some(format!(
                    "WorkflowProperties can only be applied to classes that are annotated with CommandLineProgramProperties (class {binaryName})"
                ).into()),
            });
        }
        let doc = DocWorkUnit::create(
            GATKWDLWorkUnitHandler::new(self), self.has_environment(),
            Some(element), Some(class), Some(feature),
        )?;
        let mut workflowProperties = StringMap::default();
        workflowProperties.put("memoryRequirements", props.memory.to_owned());
        workflowProperties.put("diskRequirements", props.disks.to_owned());
        workflowProperties.put("cpuRequirements", props.cpu.to_string());
        workflowProperties.put("preemptibleRequirements", props.preEmptible.to_string());
        workflowProperties.put("bootdisksizegbRequirements", props.bootDiskSizeGb.to_string());
        Ok(Some(WorkUnit { doc, workflowProperties, arguments: Vec::new() }))
    }

    /// Build the shared index first and resolve all work units before
    /// invoking the renderer. WDL deliberately ignores extraDocs links.
    pub fn processDocs<'a>(
        &'a mut self, env: &'a DocletEnvironment, inputs: &'a [WorkflowDocumentationInput<'a>],
        settings: &DocSettings<'_>, destination: &Path,
        mut export: impl FnMut(&Path, WorkflowTemplate<'_, 'a>) -> JResult<()>,
    ) -> JResult<()> {
        self.source_available = true;
        self.showHiddenFeatures = settings.showHiddenFeatures;
        let mut units = Vec::new();
        for input in inputs {
            let info = &input.feature;
            if !info.enabled { continue; }
            let Some(source) = env.getTypeElement(info.binaryName) else { continue; };
            if let Some(unit) = self.createWorkUnitForClass(
                &source.element, info.class, info.feature, info.hidden, info.concrete,
                input.workflow, info.binaryName,
            )? {
                units.push((input, source, unit));
            }
        }
        // The standard DocWorkUnit used by WDL orders by the simple name.
        units.sort_by(|x, y| x.2.doc.class.simple_name.encode_utf16()
            .cmp(y.2.doc.class.simple_name.encode_utf16()));
        units.dedup_by(|x, y| x.2.doc.class.simple_name == y.2.doc.class.simple_name);
        let data = Rows::default();
        let groups = Rows::default();
        let mut seen = HashSet::new();
        for (_, _, unit) in &units {
            let doc = &unit.doc;
            data.borrow_mut().push(indexDataMap(
                &doc.class.simple_name, &doc.summary, &doc.handler.getDestinationFilename(unit),
                &doc.group_name, doc.class,
            ));
            if seen.insert(doc.group_name.clone()) {
                groups.borrow_mut().push(self.getGroupMap(unit));
            }
        }
        let mut prepared = Vec::with_capacity(units.len());
        for (input, source, mut unit) in units {
            let handler = unit.doc.handler;
            let name = unit.doc.class.simple_name.clone();
            addHighLevelBindings(&mut unit.doc, name, source.description.clone());
            let bindings = handler.processCompiledArguments(
                env, input.feature.binaryName, input.arguments,
            )?;
            addIndexBindings(&mut unit.doc, settings, &groups, &data,
                input.feature.deprecationDetail, input.defaultPlugins);
            handler.addCustomBindings(&mut unit)?;
            prepared.push((unit, bindings));
        }
        for (unit, bindings) in &prepared {
            self.processWorkUnitTemplate(unit, destination, |_, template, path| {
                export(path, WorkflowTemplate::Tool { template, unit, bindings })
            })?;
        }
        let index = destination.join(format!("index.{}", self.getIndexFileExtension()));
        export(&index, WorkflowTemplate::Index {
            template: self.getIndexTemplateName(), data: &data, groups: &groups,
            timestamp: settings.buildTimestamp, version: settings.version,
        })
    }

    /// Resolve named argument annotations before opening the first output.
    /// All exports share the typed bindings, including the input and output
    /// types that the legacy WorkUnit.arguments view cannot represent.
    pub fn processWorkUnitTemplateWithArguments(
        &self, unit: &WorkUnit<'_>, definitions: &[ArgumentDefinition<'_>], destination: &Path,
        mut export: impl FnMut(&WorkUnit<'_>, &WorkflowBindings, &str, &Path) -> JResult<()>,
    ) -> JResult<()> {
        let bindings = unit.doc.handler.addCommandLineArgumentBindings(definitions)?;
        self.processWorkUnitTemplate(unit, destination, |unit, template, path| {
            export(unit, &bindings, template, path)
        })
    }

    // The caller owns the template engine. Bindings remain borrowed and
    // rendering proceeds in order, with no subsequent output after a failure.
    pub fn processWorkUnitTemplate(
        &self, unit: &WorkUnit<'_>, destination: &Path,
        mut exportWorkUnitTemplate: impl FnMut(&WorkUnit<'_>, &str, &Path) -> JResult<()>,
    ) -> JResult<()> {
        let handler = unit.doc.handler;
        let base = &unit.doc.class.simple_name;
        for (template, name) in [
            (handler.getTemplateName(), handler.getDestinationFilename(unit)),
            ("wdlJSONTemplate.json.ftl", handler.getJSONFilename(unit)),
            ("wdlToolTemplateAllArgs.wdl.ftl", format!("{base}AllArgs.wdl")),
            ("wdlJSONTemplateAllArgs.json.ftl", format!("{base}AllArgsInputs.json")),
        ] {
            exportWorkUnitTemplate(unit, template, &destination.join(name))?;
        }
        Ok(())
    }

    pub fn getGroupMap(&self, unit: &WorkUnit<'_>) -> StringMap {
        let mut root = unit.doc.group_map();
        root.put("supercat", getSuperCategoryProperty(&unit.doc.group_name).into());
        root
    }
}
