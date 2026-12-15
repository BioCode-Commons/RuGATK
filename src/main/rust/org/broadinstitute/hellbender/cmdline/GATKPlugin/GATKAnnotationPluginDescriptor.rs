//! Resolve annotation names and groups for the pinned GATK release.
//! Names identify the shared annotation instances owned by the calling engine.
#![allow(non_snake_case)]
use crate::gatk_annotation_argument_collection::GATKAnnotationArgumentCollection;
use crate::read_walker::filter_options::header::{getDuplicatedItems, intersection};
use crate::reference_types::{Failure, HtsResult};
use jni::JNIEnv;
use std::collections::{BTreeMap, BTreeSet};

const PACKAGE: &str = "org.broadinstitute.hellbender.tools.walkers.annotator";

fn packageFor(groups: &[&str]) -> &'static str {
    if groups.contains(&"AS_StandardAnnotation") {
        "org.broadinstitute.hellbender.tools.walkers.annotator.allelespecific"
    } else if groups.contains(&"StandardFlowBasedAnnotation") {
        "org.broadinstitute.hellbender.tools.walkers.annotator.flow"
    } else {
        PACKAGE
    }
}

const OWNER: &str =
    "org.broadinstitute.hellbender.cmdline.GATKPlugin.GATKAnnotationPluginDescriptor";

// GATK 4.7.0.0 default plugin package. populateAnnotationGroups walks the
// class's directly declared interfaces and their parent interfaces, not
// interfaces inherited solely via the superclass.
#[rustfmt::skip]
const ANNOTATIONS:&[(&str,&[&str])]=&[
    ("AS_BaseQualityRankSumTest", &["AS_StandardAnnotation"]),
    ("AS_FisherStrand", &["AS_StandardAnnotation"]),
    ("AS_InbreedingCoeff", &["AS_StandardAnnotation", "AlleleSpecificAnnotation", "InfoFieldAnnotation", "VariantAnnotation"]),
    ("AS_MappingQualityRankSumTest", &["AS_StandardAnnotation"]),
    ("AS_QualByDepth", &["AS_StandardAnnotation", "AlleleSpecificAnnotation", "InfoFieldAnnotation", "ReducibleAnnotation", "VariantAnnotation"]),
    ("AS_RMSMappingQuality", &["AS_StandardAnnotation", "AlleleSpecificAnnotation", "InfoFieldAnnotation", "ReducibleAnnotation", "VariantAnnotation"]),
    ("AS_ReadPosRankSumTest", &["AS_StandardAnnotation"]),
    ("AS_StrandBiasMutectAnnotation", &["AlleleSpecificAnnotation", "InfoFieldAnnotation", "StandardMutectAnnotation", "VariantAnnotation"]),
    ("AS_StrandOddsRatio", &["AS_StandardAnnotation"]),
    ("AlleleFraction", &["GenotypeAnnotation", "VariantAnnotation"]),
    ("AllelePseudoDepth", &["GenotypeAnnotation", "VariantAnnotation"]),
    ("AssemblyComplexity", &["AlleleSpecificAnnotation", "JumboInfoAnnotation", "VariantAnnotation"]),
    ("BaseQuality", &["StandardMutectAnnotation"]),
    ("BaseQualityHistogram", &["InfoFieldAnnotation", "VariantAnnotation"]),
    ("BaseQualityRankSumTest", &["StandardAnnotation"]),
    ("ChromosomeCounts", &["InfoFieldAnnotation", "StandardAnnotation", "VariantAnnotation"]),
    ("ClippingRankSumTest", &[]),
    ("CountNs", &["InfoFieldAnnotation", "VariantAnnotation"]),
    ("Coverage", &["InfoFieldAnnotation", "StandardAnnotation", "StandardMutectAnnotation", "VariantAnnotation"]),
    ("CycleSkipStatus", &["StandardFlowBasedAnnotation"]),
    ("DepthPerAlleleBySample", &["GenotypeAnnotation", "StandardAnnotation", "StandardMutectAnnotation", "VariantAnnotation"]),
    ("DepthPerSampleHC", &["GenotypeAnnotation", "StandardHCAnnotation", "StandardMutectAnnotation", "VariantAnnotation"]),
    ("ExcessHet", &["InfoFieldAnnotation", "StandardAnnotation", "VariantAnnotation"]),
    ("FisherStrand", &["StandardAnnotation"]),
    ("FragmentDepthPerAlleleBySample", &["JumboGenotypeAnnotation", "StandardMutectAnnotation", "VariantAnnotation"]),
    ("FragmentLength", &["StandardMutectAnnotation"]),
    ("GcContent", &["StandardFlowBasedAnnotation"]),
    ("GenotypeSummaries", &["InfoFieldAnnotation", "VariantAnnotation"]),
    ("HaplotypeFilteringAnnotation", &["JumboInfoAnnotation", "VariantAnnotation"]),
    ("HmerIndelLength", &["StandardFlowBasedAnnotation"]),
    ("HmerIndelNuc", &["StandardFlowBasedAnnotation"]),
    ("HmerMotifs", &["StandardFlowBasedAnnotation"]),
    ("InbreedingCoeff", &["InfoFieldAnnotation", "StandardAnnotation", "VariantAnnotation"]),
    ("IndelClassify", &["StandardFlowBasedAnnotation"]),
    ("IndelLength", &["StandardFlowBasedAnnotation"]),
    ("LikelihoodRankSumTest", &[]),
    ("MappingQuality", &["StandardMutectAnnotation"]),
    ("MappingQualityRankSumTest", &["StandardAnnotation"]),
    ("MappingQualityZero", &["InfoFieldAnnotation", "VariantAnnotation"]),
    ("OrientationBiasReadCounts", &["JumboGenotypeAnnotation", "StandardMutectAnnotation", "VariantAnnotation"]),
    ("OriginalAlignment", &["InfoFieldAnnotation", "VariantAnnotation"]),
    ("PossibleDeNovo", &["InfoFieldAnnotation", "VariantAnnotation"]),
    ("QualByDepth", &["InfoFieldAnnotation", "StandardAnnotation", "VariantAnnotation"]),
    ("RMSMappingQuality", &["InfoFieldAnnotation", "ReducibleAnnotation", "StandardAnnotation", "VariantAnnotation"]),
    ("RawGtCount", &["InfoFieldAnnotation", "ReducibleAnnotation", "VariantAnnotation"]),
    ("ReadPosRankSumTest", &["StandardAnnotation"]),
    ("ReadPosition", &["StandardMutectAnnotation"]),
    ("ReferenceBases", &["InfoFieldAnnotation", "VariantAnnotation"]),
    ("SampleList", &["InfoFieldAnnotation", "VariantAnnotation"]),
    ("StrandBiasBySample", &["GenotypeAnnotation", "StandardMutectAnnotation", "VariantAnnotation"]),
    ("StrandOddsRatio", &["StandardAnnotation"]),
    ("TandemRepeat", &["InfoFieldAnnotation", "StandardMutectAnnotation", "VariantAnnotation"]),
    ("TransmittedSingleton", &["InfoFieldAnnotation", "VariantAnnotation"]),
    ("UniqueAltReadCount", &["AlleleSpecificAnnotation", "InfoFieldAnnotation", "VariantAnnotation"]),
    ("VariantType", &["StandardFlowBasedAnnotation"]),
];

use crate::command_line_program::{
    self as program, Argument,
    Cardinality::{Bool, ManyOptional, Optional},
};
use crate::variant_walker::arguments::arg;
const FOUNDER: &str = "founder-id";
const PEDIGREE: &str = "pedigree";
const FLOW: &str = "flow-order-for-annotations";
pub(crate) const ARGUMENTS: [Argument; 3] = [
    arg(FOUNDER, FOUNDER, "String", ManyOptional),
    arg(PEDIGREE, "ped", "GATKPath", Optional),
    arg(FLOW, "", "String", ManyOptional),
];

const PRIOR: &str = "dirichlet-prior-pseudo-count";
const KEEP_PRIOR: &str = "dirichlet-keep-prior-in-count";
const DECAY: &str = "pseudo-count-weight-decay-rate";
const ASSEMBLY: &str = "assembly-complexity-reference-mode";
const GQ: &str = "denovo-parent-gq-threshold";
const DEPTH: &str = "denovo-depth-threshold";
const OLD_RMS: &str = "allow-old-rms-mapping-quality-annotation-data";

/// Argument declarations from the four annotation plugins with dependent
/// options. An explicit value is legal only for a requested predecessor.
pub(crate) const DEPENDENT: &[(Argument, &str)] = &[
    (arg(ASSEMBLY, "", "Boolean", Bool), "AssemblyComplexity"),
    (arg(OLD_RMS, "", "Boolean", Bool), "RMSMappingQuality"),
    (arg(PRIOR, "", "Double", Optional), "AllelePseudoDepth"),
    (arg(KEEP_PRIOR, "", "Boolean", Bool), "AllelePseudoDepth"),
    (arg(DECAY, "", "Double", Optional), "AllelePseudoDepth"),
    (arg(GQ, "", "Integer", Optional), "PossibleDeNovo"),
    (arg(DEPTH, "", "Integer", Optional), "PossibleDeNovo"),
];

pub struct AnnotationArguments {
    pub prior: f64,
    pub keepPriorInCount: bool,
    pub weightDecay: f64,
    pub germlineMode: bool,
    pub parentGQThreshold: i32,
    pub depthThreshold: i32,
    pub allowOlderRawKeyValues: bool,
}

impl Default for AnnotationArguments {
    fn default() -> Self {
        Self {
            prior: 1.0,
            keepPriorInCount: false,
            weightDecay: 1.0,
            germlineMode: false,
            parentGQThreshold: 20,
            depthThreshold: 0,
            allowOlderRawKeyValues: false,
        }
    }
}

pub(crate) fn doubleValue(env: &mut JNIEnv, name: &str, raw: &str) -> HtsResult<f64> {
    let value = env.new_string(raw)?;
    let number = match env.call_static_method(
        "java/lang/Double",
        "valueOf",
        "(Ljava/lang/String;)Ljava/lang/Double;",
        &[(&value).into()],
    ) {
        Ok(n) => n.l()?,
        Err(e) => {
            if crate::reference_types::exception_if(env, "java/lang/NumberFormatException")?
                .is_some()
            {
                return Err(program::ArgumentExceptionSite::InvalidNumber.error(Failure(1,format!("Argument {name} has a bad value: {raw}. Failure constructing 'Double' from the string '{raw}'."))));
            }
            return Err(e.into());
        }
    };
    let n = env.call_method(&number, "doubleValue", "()D", &[])?.d()?;
    if name == DECAY && n < 0.0 {
        let value = crate::reference_types::text(env, &number, "toString")?;
        return Err(program::ArgumentExceptionSite::OutOfRange.error(Failure(
            1,
            format!("Argument {name} has a bad value: {value}. minimum allowed value 0.0"),
        )));
    }
    Ok(n)
}

type Plugin = (&'static str, &'static [&'static str]);

pub struct GATKAnnotationPluginDescriptor {
    packages: Vec<String>,
    discovered: Vec<Plugin>,
    toolDefaultAnnotations: Vec<&'static str>,
    toolDefaultGroups: Vec<String>,
    pub annotationArguments: AnnotationArguments,
    pub pedigree: crate::pedigree_annotation::PedigreeAnnotation,
    pub flow: crate::flow_annotator_base::FlowAnnotatorBase,
    resolvedInstances: BTreeMap<&'static str, &'static str>,
}

impl GATKAnnotationPluginDescriptor {
    pub fn new(toolDefaultGroups: &[&str]) -> Self {
        Self::withPackages(toolDefaultGroups, PACKAGE)
    }

    pub(crate) fn withPackages(toolDefaultGroups: &[&str], configured: &str) -> Self {
        let packages: Vec<String> = configured.split(',').map(|p| p.trim().to_owned()).collect();
        // Only enumerate classes in the pinned release, with the same recursive
        // package boundary as Barclay. Do not invent plugin classes from names.
        let discovered = ANNOTATIONS
            .iter()
            .copied()
            .filter(|(_, groups)| {
                let package = packageFor(groups);
                packages.iter().any(|p| {
                    package == p
                        || package
                            .strip_prefix(p.as_str())
                            .is_some_and(|s| s.starts_with('.'))
                })
            })
            .collect();
        Self {
            packages,
            discovered,
            toolDefaultAnnotations: Vec::new(),
            toolDefaultGroups: toolDefaultGroups.iter().map(|g| g.to_string()).collect(),
            annotationArguments: Default::default(),
            pedigree: Default::default(),
            flow: Default::default(),
            resolvedInstances: BTreeMap::new(),
        }
    }

    pub(crate) fn bindArguments(
        &mut self,
        env: &mut JNIEnv,
        values: &[(&Argument, Vec<String>)],
    ) -> HtsResult<()> {
        for (field, items) in values {
            let value = items.first().map(String::as_str);
            let enabled = || value.is_some_and(|v| v.eq_ignore_ascii_case("true"));
            let plugin = &mut self.annotationArguments;
            match field.name {
                PRIOR => plugin.prior = doubleValue(env, PRIOR, value.unwrap_or("null"))?,
                KEEP_PRIOR => plugin.keepPriorInCount = enabled(),
                DECAY => plugin.weightDecay = doubleValue(env, DECAY, value.unwrap_or("null"))?,
                ASSEMBLY => plugin.germlineMode = enabled(),
                GQ => plugin.parentGQThreshold = program::integerValue(env, field, value)?,
                DEPTH => plugin.depthThreshold = program::integerValue(env, field, value)?,
                OLD_RMS => plugin.allowOlderRawKeyValues = enabled(),
                FOUNDER => self.pedigree.setFounderIds(items),
                PEDIGREE => {
                    program::validateGATKPaths(env, field, items)?;
                    self.pedigree.setPedigreeFile(items.first().cloned());
                }
                FLOW => self.flow.setFlowOrder(items),
                _ => {}
            }
        }
        Ok(())
    }

    pub(crate) fn validatePluginArgumentValues(
        &self,
        args: &impl GATKAnnotationArgumentCollection,
        values: &[(&Argument, Vec<String>)],
    ) -> HtsResult<()> {
        for (field, owner) in DEPENDENT {
            if values.iter().any(|(f, _)| f.name == field.name)
                && !self.isDependentArgumentAllowed(args, owner)
            {
                return Err(Failure(1,format!("Argument \"{}/{}\" is only valid when the argument \"{owner}\" is specified",field.short,field.name)));
            }
        }
        Ok(())
    }

    fn validateSharedArguments(&self, env: &mut JNIEnv) -> HtsResult<()> {
        if self.pedigree.supplied() {
            let mut matched = false;
            for annotation in self
                .getResolvedInstances()
                .filter(|n| crate::pedigree_annotation::ANNOTATIONS.contains(n))
            {
                matched = true;
                self.pedigree.validateArguments(env, annotation)?;
            }
            if !matched {
                return Err(Failure(1,format!("Pedigree argument \"{PEDIGREE}\" or \"{FOUNDER}\" was specified without a pedigree annotation being requested, (eg: {}))",crate::pedigree_annotation::ANNOTATIONS.join(", "))));
            }
        }
        if !self.flow.flowOrder().is_empty()
            && !self
                .getResolvedInstances()
                .any(|n| crate::flow_annotator_base::ANNOTATIONS.contains(&n))
        {
            return Err(Failure(1,format!("Flow argument \"{FLOW}\" was specified without a flow based annotation being requested, (eg: {}))",crate::flow_annotator_base::ANNOTATIONS.join(", "))));
        }
        Ok(())
    }

    pub fn getPluginBaseClass(&self) -> &'static str {
        "org.broadinstitute.hellbender.tools.walkers.annotator.Annotation"
    }

    pub fn getPackageNames(&self) -> &[String] {
        &self.packages
    }
    pub fn getDisplayName(&self) -> &'static str {
        "annotation"
    }

    fn defaultGroupMembers(&self) -> impl Iterator<Item = &'static str> + '_ {
        self.discovered.iter().filter_map(|&(name, groups)| {
            self.toolDefaultGroups
                .iter()
                .any(|g| groups.contains(&g.as_str()))
                .then_some(name)
        })
    }

    pub fn getDefaultInstances(&self) -> impl Iterator<Item = &'static str> + '_ {
        self.toolDefaultAnnotations.iter().copied()
    }

    fn checkDefaultGroups(&self, operation: &str) -> HtsResult<()> {
        if self.toolDefaultGroups.iter().any(|g| {
            !self
                .discovered
                .iter()
                .any(|(_, groups)| groups.contains(&g.as_str()))
        }) {
            return Err(Failure(3,format!("java.lang.NullPointerException: Cannot invoke \"java.util.Map.{operation}()\" because the return value of \"java.util.Map.get(Object)\" is null")));
        }
        Ok(())
    }

    pub fn getAllowedValuesForDescriptorHelp(
        &self,
        name: &str,
    ) -> HtsResult<Option<BTreeSet<&'static str>>> {
        Ok(match name {
            "annotation" => Some(self.discovered.iter().map(|&(name, _)| name).collect()),
            "annotations-to-exclude" => {
                self.checkDefaultGroups("keySet")?;
                Some(
                    self.defaultGroupMembers()
                        .chain(self.getDefaultInstances())
                        .collect(),
                )
            }
            "annotation-group" => Some(
                self.discovered
                    .iter()
                    .flat_map(|(_, groups)| groups.iter().copied())
                    .collect(),
            ),
            _ => None,
        })
    }

    /// Return the fully qualified class name without loading GATK classes.
    pub fn getClassForPluginHelp(&self, name: &str) -> Option<String> {
        self.discovered
            .iter()
            .find(|(n, _)| *n == name)
            .map(|(_, groups)| format!("{}.{name}", packageFor(groups)))
    }

    pub(crate) fn dependentArguments(&self) -> impl Iterator<Item = Argument> + '_ {
        DEPENDENT
            .iter()
            .filter(|(_, owner)| self.discovered.iter().any(|(n, _)| n == owner))
            .map(|(field, _)| *field)
    }

    pub fn isDependentArgumentAllowed(
        &self,
        args: &impl GATKAnnotationArgumentCollection,
        predecessorName: &str,
    ) -> bool {
        args.getUserEnabledAnnotationNames()
            .iter()
            .any(|n| n == predecessorName)
            || self.discovered.iter().any(|&(name, groups)| {
                name == predecessorName
                    && args
                        .getUserEnabledAnnotationGroups()
                        .iter()
                        .chain(&self.toolDefaultGroups)
                        .any(|g| groups.contains(&g.as_str()))
            })
    }

    /// Validate the user selection before applying tool default groups. Only
    /// groups supplied by the tool are implicit in the GenotypeGVCFs path.
    pub fn validateAndResolvePlugins(
        env: &mut JNIEnv,
        args: &impl GATKAnnotationArgumentCollection,
        toolDefaultGroups: &[&str],
    ) -> HtsResult<Self> {
        let mut descriptor = Self::new(toolDefaultGroups);
        descriptor.resolve(env, args)?;
        Ok(descriptor)
    }

    pub(crate) fn resolve(
        &mut self,
        env: &mut JNIEnv,
        args: &impl GATKAnnotationArgumentCollection,
    ) -> HtsResult<()> {
        let enabled = args.getUserEnabledAnnotationNames();
        let disabled = args.getUserDisabledAnnotationNames();
        let groups = args.getUserEnabledAnnotationGroups();
        for (names, action) in [(enabled, "enabled"), (disabled, "disabled")] {
            if let Some(duplicates) = getDuplicatedItems(env, names)? {
                return Err(Failure(1,format!("Illegal argument value: The annotation(s) are {action} more than once: {duplicates}")));
            }
        }
        if let Some(both) = intersection(env, enabled, disabled)? {
            return Err(Failure(
                1,
                format!("The annotation(s): {both} are both enabled and disabled"),
            ));
        }
        let find = |name: &str| self.discovered.iter().find(|(s, _)| *s == name);
        for name in disabled {
            if find(name).is_none() {
                return Err(Failure(
                    1,
                    format!("Illegal argument value: Disabled annotation ({name}) does not exist"),
                ));
            }
            crate::logging_utils::log(
                env,
                OWNER,
                "warn",
                &format!("Disabled annotation ({name}) is not enabled by this tool"),
            )?;
        }
        for group in &self.toolDefaultGroups {
            if groups.iter().any(|g| g == group) {
                crate::logging_utils::log(env,OWNER,"warn",&format!("Redundant enabled annotation group ({group}) is enabled for this tool by default"))?;
            }
        }
        let selected =
            |memberships: &[&str]| groups.iter().any(|g| memberships.contains(&g.as_str()));
        let default = |memberships: &[&str]| {
            self.toolDefaultGroups
                .iter()
                .any(|g| memberships.contains(&g.as_str()))
        };
        // Barclay calls isDependentArgumentAllowed for the annotations that
        // declare @Argument members even when their options are not supplied.
        for name in disabled {
            if DEPENDENT.iter().any(|(_, owner)| name == owner)
                && self.isDependentArgumentAllowed(args, name)
            {
                return Err(Failure(
                    1,
                    format!("Values were supplied for ({name}) that is also disabled"),
                ));
            }
        }
        for name in enabled {
            if find(name).is_none() {
                return Err(Failure(1, format!("Unrecognized annotation name: {name}")));
            }
        }
        for group in groups {
            if !self
                .discovered
                .iter()
                .any(|(_, memberships)| memberships.contains(&group.as_str()))
            {
                return Err(Failure(
                    1,
                    format!("Unrecognized annotation group name: {group}"),
                ));
            }
        }
        let mut resolvedInstances = BTreeMap::new();
        self.checkDefaultGroups("values")?;
        for &(name, memberships) in &self.discovered {
            if (args.getEnableAllAnnotations()
                || selected(memberships)
                || (!args.getDisableToolDefaultAnnotations() && default(memberships))
                || enabled.iter().any(|s| s == name))
                && !disabled.iter().any(|s| s == name)
            {
                resolvedInstances.insert(name, name);
            }
        }
        self.toolDefaultAnnotations = self.defaultGroupMembers().collect();
        self.resolvedInstances = resolvedInstances;
        self.validateSharedArguments(env)
    }
    #[cfg(feature = "jdk-math")]
    pub(crate) fn resolvedInstancesMut(&mut self) -> &mut BTreeMap<&'static str, &'static str> {
        &mut self.resolvedInstances
    }

    pub fn getResolvedInstances(&self) -> impl Iterator<Item = &'static str> + '_ {
        self.resolvedInstances.values().copied()
    }
    pub fn getResolvedInstancesMap(&self) -> &BTreeMap<&'static str, &'static str> {
        &self.resolvedInstances
    }
}
