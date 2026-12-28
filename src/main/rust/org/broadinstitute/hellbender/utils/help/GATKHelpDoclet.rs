//! GATK's documentation callbacks over the native Barclay source model.
#![allow(non_snake_case)]

#[path = "GATKDocWorkUnit.rs"]
mod work_unit;
#[path = "GATKGSONWorkUnit.rs"]
mod gson;
#[path = "GATKHelpDocWorkUnitHandler.rs"]
mod handler;

pub use gson::{GATKGSONWorkUnit, GSONArgument};
pub use handler::{
    CompiledArgument, FieldType, GATKHelpDocWorkUnitHandler, NamedArgumentDefinition, NamedField,
    NumericBounds, TemplateArguments,
};
pub use work_unit::{
    ClassDocumentation, CompiledFeature, DocletEnvironment, EnumDocumentation, GATKDocWorkUnit,
    SourceClass, SourceField,
};

use crate::help_constants::getSuperCategoryProperty;
use rupicard_barclay::help::{
    null_pointer, Class, DocWorkUnit, DocumentedFeature, Element, HelpDoclet, Property, Rows, StringMap,
};
use rupicard_jdk::java::lang::throwable::{JResult, JavaException};
use std::collections::{HashMap, HashSet};

pub struct DocumentationInput<'a> {
    pub feature: CompiledFeature<'a>,
    pub arguments: Option<&'a [CompiledArgument<'a>]>,
    /// Resolved plugin display names and ordered name/filename rows.
    pub defaultPlugins: &'a [(&'a str, Rows)],
}

pub struct DocSettings<'a> {
    pub version: &'a str,
    pub buildTimestamp: &'a str,
    pub outputFileExtension: &'a str,
    pub indexFileExtension: &'a str,
    pub showHiddenFeatures: bool,
}

/// The template renderer receives the same typed argument list as Gson.
/// Its work unit includes the source description, tags and shared index rows.
pub enum HelpOutput<'s, 'a> {
    Page {
        template: &'static str,
        unit: &'s GATKDocWorkUnit<'a>,
        arguments: Option<&'s TemplateArguments<'a>>,
    },
    Json(String),
    Index {
        template: &'static str,
        data: &'s Rows,
        groups: &'s Rows,
        timestamp: &'s str,
        version: &'s str,
    },
}

pub(crate) fn indexDataMap(
    name: &str, summary: &str, filename: &str, group: &str, class: &Class,
) -> StringMap {
    let mut row = StringMap::default();
    row.put("name", name.into());
    row.put("summary", summary.into());
    row.put("filename", filename.into());
    row.put("group", group.into());
    row.put("beta", class.beta.to_string());
    row.put("experimental", class.experimental.to_string());
    row.put("deprecated", class.deprecated.to_string());
    row
}

pub(crate) fn addHighLevelBindings<H>(work: &mut DocWorkUnit<'_, H>, name: String, description: String) {
    work.root.put("name", Property::Text(name));
    work.root.put("group", Property::Text(work.group_name.clone()));
    work.root.put("summary", Property::Text(work.summary.clone()));
    work.root.put("beta", Property::Text(work.class.beta.to_string()));
    work.root.put("experimental", Property::Text(work.class.experimental.to_string()));
    work.root.put("deprecated", Property::Text(work.class.deprecated.to_string()));
    work.root.put("description", Property::Text(description));
}

pub(crate) fn addIndexBindings<H>(
    work: &mut DocWorkUnit<'_, H>, settings: &DocSettings<'_>, groups: &Rows, data: &Rows,
    deprecationDetail: Option<&str>, defaultPlugins: &[(&str, Rows)],
) {
    work.root.put("groups", Property::Rows(groups.clone()));
    work.root.put("data", Property::Rows(data.clone()));
    work.root.put("version", Property::Text(settings.version.into()));
    work.root.put("timestamp", Property::Text(settings.buildTimestamp.into()));
    if let Some(detail) = deprecationDetail {
        work.root.put("deprecationDetail", Property::Text(detail.into()));
    }
    for (key, rows) in defaultPlugins {
        work.root.put(key, Property::Rows(rows.clone()));
    }
}

#[derive(Default)]
pub struct GATKHelpDoclet {
    pub source_available: bool,
}

impl HelpDoclet for GATKHelpDoclet {
    fn has_environment(&self) -> bool { self.source_available }
}

impl GATKHelpDoclet {
    pub fn getIndexTemplateName(&self) -> &'static str { "generic.index.template.html" }

    /// Process compiler metadata in Barclay order. Resolve every work unit
    /// before producing the first file, then emit each page before its JSON.
    pub fn processDocs<'a>(
        &'a mut self, env: &'a DocletEnvironment, inputs: &'a [DocumentationInput<'a>],
        settings: &DocSettings<'_>, mut export: impl FnMut(&str, HelpOutput<'_, 'a>) -> JResult<()>,
    ) -> JResult<()> {
        self.source_available = true;
        let mut units = Vec::new();
        for input in inputs {
            let info = &input.feature;
            if !info.includeInDocs(settings.showHiddenFeatures) { continue; }
            let Some(source) = env.getTypeElement(info.binaryName) else { continue; };
            let unit = self.createWorkUnit(Some(&source.element), Some(info.class), Some(info.feature))?;
            units.push((input, source, unit, info.getDestinationFilename(settings.outputFileExtension)));
        }
        // DocumentedFeatureScanner inserts into a TreeSet by display name.
        units.sort_by(|x, y| x.2.compareTo(&y.2).cmp(&0));
        units.dedup_by(|x, y| x.2.compareTo(&y.2) == 0);
        let data = Rows::default();
        let groups = Rows::default();
        let mut seen = HashSet::new();
        let mut byClass = HashMap::new();
        for (input, _, unit, filename) in &units {
            let work = &unit.work;
            data.borrow_mut().push(indexDataMap(
                unit.getName(), &work.summary, filename, &work.group_name, work.class,
            ));
            if seen.insert(work.group_name.clone()) {
                groups.borrow_mut().push(self.getGroupMap(Some(unit))?);
            }
            byClass.insert(input.feature.binaryName, (unit.getName().to_owned(), filename.clone()));
        }
        let mut prepared = Vec::with_capacity(units.len());
        for (input, source, mut unit, filename) in units {
            let info = &input.feature;
            let args = input.arguments.map(|args| {
                unit.work.handler.processCompiledArguments(
                    env, info.binaryName, args, settings.showHiddenFeatures,
                )
            }).transpose()?;
            let name = unit.getName().to_owned();
            addHighLevelBindings(&mut unit.work, name, source.description.clone());
            addIndexBindings(&mut unit.work, settings, &groups, &data,
                info.deprecationDetail, input.defaultPlugins);
            let extra = Rows::default();
            for &class in info.extraDocs {
                let Some((name, filename)) = byClass.get(class) else {
                    return Err(JavaException {
                        class: "org.broadinstitute.barclay.help.DocException",
                        message: Some(format!(
                            "An \"extradocs\" value (class {class}) was specified for ({}), but the target was not included in the source list for this javadoc run, or the target has no documentation.",
                            unit.getName()
                        ).into()),
                    });
                };
                let mut link = StringMap::default();
                link.put("name", name.clone());
                link.put("filename", filename.clone());
                extra.borrow_mut().push(link);
            }
            unit.work.root.put("extradocs", Property::Rows(extra));
            let handler = unit.work.handler;
            handler.addCustomBindings(Some(&mut unit))?;
            prepared.push((input, unit, filename, args));
        }
        for (input, unit, filename, args) in &prepared {
            export(filename, HelpOutput::Page {
                template: unit.work.handler.getTemplateName(Some(unit))?,
                unit, arguments: args.as_ref(),
            })?;
            let gson = self.createGSONWorkUnit(unit, &groups.borrow(), &data.borrow())?;
            export(&input.feature.getDestinationFilename("json"),
                HelpOutput::Json(gson.toJsonWithArguments(args.as_ref().map(|a| a.all.as_slice()))))?;
        }
        export(&format!("index.{}", settings.indexFileExtension), HelpOutput::Index {
            template: self.getIndexTemplateName(), data: &data, groups: &groups,
            timestamp: settings.buildTimestamp, version: settings.version,
        })
    }

    pub fn createWorkUnit<'a>(
        &'a self, classElement: Option<&'a Element>, clazz: Option<&'a Class>,
        documentedFeature: Option<&'a DocumentedFeature>,
    ) -> JResult<GATKDocWorkUnit<'a>> {
        GATKDocWorkUnit::new(
            GATKHelpDocWorkUnitHandler::new(Some(self)), classElement, clazz, documentedFeature,
        )
    }

    // The source reader supplies parsed description and argument metadata.
    // Install the shared Barclay fields before applying GATK-specific tags.
    pub fn bindWorkUnit(
        &self, unit: &mut GATKDocWorkUnit<'_>, description: String, arguments: Option<Rows>,
    ) -> JResult<()> {
        let name = unit.getName().to_owned();
        let work = &mut unit.work;
        addHighLevelBindings(work, name, description);
        if let Some(rows) = arguments {
            work.root.put("gson-arguments", Property::Rows(rows));
        }
        let handler = work.handler;
        handler.addCustomBindings(Some(unit))
    }

    pub fn createGSONWorkUnit<'a>(
        &self, workUnit: &'a GATKDocWorkUnit<'_>,
        _groupMaps: &[StringMap], _featureMaps: &[StringMap],
    ) -> JResult<GATKGSONWorkUnit<'a>> {
        let mut result = GATKGSONWorkUnit::new(workUnit)?;
        result.setWalkerType(workUnit.work.root.get("walkertype").map(gson::asText).transpose()?);
        Ok(result)
    }

    /// Create JSON from a bound work unit and parser metadata. Pass None
    /// when no argument parser exists for the documented feature.
    pub fn renderGSONWorkUnit(
        &self, unit: &GATKDocWorkUnit<'_>,
        definitions: Option<&[NamedArgumentDefinition<'_>]>, showHiddenFeatures: bool,
    ) -> JResult<String> {
        let arguments = definitions.map(|defs| {
            unit.work.handler.addCommandLineArgumentBindings(defs, showHiddenFeatures)
        });
        Ok(self.createGSONWorkUnit(unit, &[], &[])?.toJsonWithArguments(arguments.as_deref()))
    }

    pub fn getGroupMap(&self, unit: Option<&GATKDocWorkUnit<'_>>) -> JResult<StringMap> {
        let work = &unit.ok_or_else(|| null_pointer(
            r#"Cannot invoke "org.broadinstitute.barclay.help.DocWorkUnit.getGroupName()" because "workUnit" is null"#
        ))?.work;
        let mut root = work.group_map();
        root.put("supercat", getSuperCategoryProperty(&work.group_name).to_owned());
        Ok(root)
    }
}
