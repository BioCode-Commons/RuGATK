//! GenotypeGVCFs annotation arguments. Selection resolves before traversal;
//! a specific name to retain is looked up only in getAnnotationsToKeep.
#![allow(non_snake_case)]
#[cfg(feature = "htsjdk-jni")]
use crate::command_line_program::{self as program, Argument, Cardinality, ParsedArguments};
use crate::default_gatk_variant_annotation_argument_collection::DefaultGATKVariantAnnotationArgumentCollection;
#[cfg(feature = "htsjdk-jni")]
use crate::default_gatk_variant_annotation_argument_collection as defaults;
use crate::gatk_annotation_argument_collection::GATKAnnotationArgumentCollection;
#[cfg(feature = "htsjdk-jni")]
use crate::gatk_annotation_plugin_descriptor::GATKAnnotationPluginDescriptor;
#[cfg(feature = "htsjdk-jni")]
use crate::reference_types::{Failure, HtsResult};
#[cfg(feature = "htsjdk-jni")]
use crate::variant_walker::arguments::arg;
#[cfg(feature = "htsjdk-jni")]
use jni::JNIEnv;
#[cfg(feature = "htsjdk-jni")]
use std::ffi::OsStr;

pub const KEEP_SPECIFIED_RAW_COMBINED_ANNOTATION_LONG_NAME: &str =
    "keep-specific-combined-raw-annotation";
pub const KEEP_SPECIFIED_RAW_COMBINED_ANNOTATION_SHORT_NAME: &str = "keep-specific-combined";
#[cfg(feature = "htsjdk-jni")]
use crate::genotype_gvcfs::{KEEP_COMBINED_LONG_NAME as KEEP_COMBINED, KEEP_COMBINED_SHORT_NAME};
#[cfg(feature = "htsjdk-jni")]
pub(crate) const KEEP_SPECIFIC: Argument = arg(
    KEEP_SPECIFIED_RAW_COMBINED_ANNOTATION_LONG_NAME,
    KEEP_SPECIFIED_RAW_COMBINED_ANNOTATION_SHORT_NAME,
    "String",
    Cardinality::ManyOptional,
);

#[derive(Default)]
pub struct GenotypeGVCFsAnnotationArgumentCollection<Names = Vec<String>> {
    pub defaults: DefaultGATKVariantAnnotationArgumentCollection<Names>,
    keepSpecifiedCombined: Names,
}

impl<Names: AsRef<[String]>> GenotypeGVCFsAnnotationArgumentCollection<Names> {
    pub fn getKeepSpecifiedCombinedAnnotationNames(&self) -> &[String] {
        self.keepSpecifiedCombined.as_ref()
    }
}

#[cfg(feature = "jvm-free")]
impl<'a> GenotypeGVCFsAnnotationArgumentCollection<&'a [String]> {
    pub fn fromParsed(
        args: &'a rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments<'_>,
    ) -> Self {
        Self {
            defaults: DefaultGATKVariantAnnotationArgumentCollection::fromParsed(args),
            keepSpecifiedCombined: args.values(KEEP_SPECIFIED_RAW_COMBINED_ANNOTATION_LONG_NAME),
        }
    }

    pub(crate) fn validateMutex(
        args: &rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments<'_>,
    ) -> crate::failure::HtsResult<()> {
        const KEEP_COMBINED: &str = "keep-combined-raw-annotations";
        if args.has(KEEP_COMBINED) && args.has(KEEP_SPECIFIED_RAW_COMBINED_ANNOTATION_LONG_NAME) {
            return Err(crate::failure::Failure(1, format!(
                "Argument '{KEEP_COMBINED}' cannot be used in conjunction with argument(s) {KEEP_SPECIFIED_RAW_COMBINED_ANNOTATION_LONG_NAME}"
            )));
        }
        Ok(())
    }
}

#[cfg(feature = "htsjdk-jni")]
impl GenotypeGVCFsAnnotationArgumentCollection {

    pub(crate) fn fromParsed(values: &[(&Argument, Vec<String>)]) -> Self {
        let keepSpecifiedCombined = values
            .iter()
            .find(|(f, _)| f.name == KEEP_SPECIFIED_RAW_COMBINED_ANNOTATION_LONG_NAME)
            .map(|(_, items)| items.clone())
            .unwrap_or_default();
        Self {
            defaults: DefaultGATKVariantAnnotationArgumentCollection::fromParsed(values),
            keepSpecifiedCombined,
        }
    }

    /// Barclay uses argument presence for mutex checks, including an explicit false.
    pub(crate) fn validateMutex(values: &[(&Argument, Vec<String>)]) -> HtsResult<()> {
        let supplied = |name: &str| values.iter().any(|(f, _)| f.name == name);
        if supplied(KEEP_COMBINED) && supplied(KEEP_SPECIFIED_RAW_COMBINED_ANNOTATION_LONG_NAME) {
            return Err(Failure(1,format!("Argument '{KEEP_COMBINED}' cannot be used in conjunction with argument(s) {KEEP_SPECIFIED_RAW_COMBINED_ANNOTATION_LONG_NAME}")));
        }
        Ok(())
    }

    /// Parse the plugin portion of a GenotypeGVCFs invocation, not the tool's
    /// input and traversal arguments. The full CLI can reuse bindPlugins.
    pub fn parseArgs(
        env: &mut JNIEnv,
        args: &[impl AsRef<OsStr>],
    ) -> HtsResult<Option<(Self, bool, GATKAnnotationPluginDescriptor)>> {
        let raw = program::platformArguments(env, args)?;
        let config = crate::config_factory::initializeConfigurationsFromCommandLineArgs(env, &raw)?;
        let mut plugins = crate::genotype_gvcfs::getPluginDescriptors(&config)?;
        let mut fields = vec![arg(
            KEEP_COMBINED,
            KEEP_COMBINED_SHORT_NAME,
            "Boolean",
            Cardinality::Bool,
        )];
        fields.extend(crate::gatk_tool::cli::ARGUMENTS.iter().filter(|f| matches!(
            f.cardinality, Cardinality::ReadFilter(m) if m.owner.is_none_or(|p| plugins.readFilterDescriptor.discovered.contains(&p))
        )).copied());
        fields.push(KEEP_SPECIFIC);
        fields.extend(defaults::ARGUMENTS);
        fields.extend(crate::gatk_annotation_plugin_descriptor::ARGUMENTS);
        fields.extend(plugins.annotationDescriptor.dependentArguments());
        fields.push(program::GATK_CONFIG_FILE);
        let parsed = match program::parseDecodedArgs(env, &fields, raw) {
            Ok(ParsedArguments::Values(values, _)) => {
                Self::bindPlugins(env, &mut plugins, &fields, &values)
            }
            Ok(ParsedArguments::Help) => {
                plugins
                    .annotationDescriptor
                    .getAllowedValuesForDescriptorHelp("annotations-to-exclude")?;
                return Ok(None);
            }
            Ok(ParsedArguments::Version) => return Ok(None),
            Err(error) => Err(error),
        };
        let (args, keepCombined) = parsed
            .map_err(|error| Self::commandLineFailure(&plugins.annotationDescriptor, error))?;
        Ok(Some((args, keepCombined, plugins.annotationDescriptor)))
    }

    /// Main.mainEntry asks for usage inside its CommandLineException catch.
    /// A descriptor failure at this point escapes that catch and takes the
    /// place of the original diagnostic. Explicit --help uses the normal
    /// runtime exception path instead.
    pub(crate) fn commandLineFailure(
        descriptor: &GATKAnnotationPluginDescriptor,
        error: Failure,
    ) -> Failure {
        if error.0 == 1 {
            if let Err(usage) =
                descriptor.getAllowedValuesForDescriptorHelp("annotations-to-exclude")
            {
                return Failure(1, format!("Exception in thread \"main\" {}", usage.1));
            }
        }
        error
    }

    pub(crate) fn bindPlugins(
        env: &mut JNIEnv,
        plugins: &mut crate::genotype_gvcfs::PluginDescriptors,
        fields: &[Argument],
        values: &[(&Argument, Vec<String>)],
    ) -> HtsResult<(Self, bool)> {
        let reads = &mut plugins.readFilterDescriptor;
        for (field, items) in values {
            if let Cardinality::ReadFilter(meta) = field.cardinality {
                reads.setArgumentValues(env, field, meta, items.clone())?;
            }
        }
        plugins.annotationDescriptor.bindArguments(env, values)?;
        let args = Self::fromParsed(values);
        let keepCombined = values.iter().any(|(field, v)| {
            field.name == KEEP_COMBINED && v.first().is_some_and(|x| x.eq_ignore_ascii_case("true"))
        });
        // Barclay validates plugin dependencies before argument mutexes.
        plugins
            .annotationDescriptor
            .validatePluginArgumentValues(&args, values)?;
        reads.validatePluginArgumentValues(env, fields)?;
        plugins.annotationDescriptor.resolve(env, &args)?;
        Self::validateMutex(values)?;
        reads.validateValues(fields)?;
        Ok((args, keepCombined))
    }
}
impl<Names: AsRef<[String]>> GATKAnnotationArgumentCollection
    for GenotypeGVCFsAnnotationArgumentCollection<Names>
{
    fn getUserEnabledAnnotationNames(&self) -> &[String] {
        self.defaults.getUserEnabledAnnotationNames()
    }
    fn getUserEnabledAnnotationGroups(&self) -> &[String] {
        self.defaults.getUserEnabledAnnotationGroups()
    }
    fn getUserDisabledAnnotationNames(&self) -> &[String] {
        self.defaults.getUserDisabledAnnotationNames()
    }
    fn getDisableToolDefaultAnnotations(&self) -> bool {
        self.defaults.getDisableToolDefaultAnnotations()
    }
    fn getEnableAllAnnotations(&self) -> bool {
        self.defaults.getEnableAllAnnotations()
    }
}
