//! Release-default FeatureManager.getCodecForFile(Path), with the discovery set
//! fixed to GATK 4.7.0.0. All candidates are considered before one is selected.
#![allow(non_snake_case)]
use crate::reference_types::{text, Failure, HtsResult};
use crate::java_stack_trace::{Site, GATK_EXCEPTION};
use jni::{objects::JObject, JNIEnv};
const fn site(method: &'static str, line: i32) -> Site {
    Site::new("org.broadinstitute.hellbender.engine.FeatureManager", method, "FeatureManager.java", line)
}
const HTSJDK_CODECS: &[&str] = &[
    "htsjdk/variant/bcf2/BCF2Codec",
    "htsjdk/variant/vcf/VCF3Codec",
    "htsjdk/variant/vcf/VCFCodec",
    "htsjdk/tribble/IntervalList/IntervalListCodec",
    "htsjdk/tribble/bed/BEDCodec",
    "htsjdk/tribble/example/ExampleBinaryCodec",
    "htsjdk/tribble/gff/Gff3Codec",
];

pub(crate) enum GatkCodec {
    Gtf(bool),
    RefSeq,
    Bci(&'static str),
    Baf,
    ReadDepth,
    SiteDepth,
    SplitRead,
    PairedEnd,
    Pileup,
    Count,
    Table,
    Annotated(crate::xsv_codec::Config),
    Xsv(crate::xsv_codec::Config),
}
pub(crate) enum Codec<'j> {
    Hts(JObject<'j>),
    Gatk(GatkCodec),
}
fn getCandidateCodecsForFile<'j>(
    env: &mut JNIEnv<'j>,
    uri: &str,
) -> HtsResult<Vec<(&'static str, JObject<'j>)>> {
    let uri = env.new_string(uri)?;
    let mut candidates = Vec::new();
    for &name in HTSJDK_CODECS {
        let object = env.new_object(name, "()V", &[])?;
        if env
            .call_method(
                &object,
                "canDecode",
                "(Ljava/lang/String;)Z",
                &[(&uri).into()],
            )?
            .z()?
        {
            candidates.push((name, object))
        }
    }
    Ok(candidates)
}
fn gatkCandidate(
    env: &mut JNIEnv,
    path: &JObject,
    uri: &str,
) -> HtsResult<Option<(&'static str, GatkCodec)>> {
    // Discovery invokes the constructor before canDecode, even for VCF inputs.
    // The JDK resolves java.io.tmpdir when the first File temporary file is made.
    let config_file = match crate::annotated_codec::new(env) {
        Ok(file) => file,
        Err(error) => {
            if crate::reference_types::exception_if(env, "java/lang/Throwable")?.is_none() {
                return Err(error);
            }
            // FeatureManager catches InvocationTargetException and drops its cause.
            let codec = "org.broadinstitute.hellbender.utils.codecs.AnnotatedIntervalCodec";
            let message = format!("{GATK_EXCEPTION}: Unable to automatically instantiate codec {codec}");
            return Err(Failure(3, message).at_runtime(&[
                site("getCandidateCodecsForFile", 535),
                site("getCodecForFile", 482),
            ]));
        }
    };
    let lower = uri.to_ascii_lowercase();
    if lower.ends_with(".gtf") {
        if !crate::xsv_codec::validateInputFileCanBeRead(env, path)? {
            return Ok(None);
        }
        let is_gencode = crate::gtf_codec::canDecodeGencode(env, path)?;
        let name = if is_gencode {
            "gtf.GencodeGtfCodec"
        } else if crate::gtf_codec::ensembl::canDecode(env, path)? {
            "gtf.EnsemblGtfCodec"
        } else {
            return Ok(None);
        };
        return Ok(Some((name, GatkCodec::Gtf(is_gencode))));
    }
    if uri.ends_with(".refseq") {
        return Ok(Some(("refseq.RefSeqCodec", GatkCodec::RefSeq)));
    }
    let ext = env.new_string(&lower)?;
    let compressed = env
        .call_static_method(
            "htsjdk/samtools/util/IOUtil",
            "hasBlockCompressedExtension",
            "(Ljava/lang/String;)Z",
            &[(&ext).into()],
        )?
        .z()?;
    let stem = if compressed {
        lower.rsplit_once('.').map_or(lower.as_str(), |(v, _)| v)
    } else {
        &lower
    };
    for (suffix, name, codec) in [
        (".sr.txt", "SplitReadEvidenceCodec", GatkCodec::SplitRead),
        (".rd.txt", "DepthEvidenceCodec", GatkCodec::ReadDepth),
        (
            ".pe.txt",
            "DiscordantPairEvidenceCodec",
            GatkCodec::PairedEnd,
        ),
        (".sd.txt", "SiteDepthCodec", GatkCodec::SiteDepth),
        (".baf.txt", "BafEvidenceCodec", GatkCodec::Baf),
        (".pileup", "sampileup.SAMPileupCodec", GatkCodec::Pileup),
        (".mpileup", "sampileup.SAMPileupCodec", GatkCodec::Pileup),
    ] {
        if stem.ends_with(suffix) {
            return Ok(Some((name, codec)));
        }
    }
    for (suffix, name) in [
        (".sr.bci", "SplitReadEvidenceBCICodec"),
        (".rd.bci", "DepthEvidenceBCICodec"),
        (".pe.bci", "DiscordantPairEvidenceBCICodec"),
        (".sd.bci", "SiteDepthBCICodec"),
        (".baf.bci", "BafEvidenceBCICodec"),
    ] {
        if lower.ends_with(suffix) {
            return Ok(Some((name, GatkCodec::Bci(name.trim_end_matches("BCICodec")))));
        }
    }
    if lower.ends_with(".table") {
        return Ok(Some(("table.TableCodec", GatkCodec::Table)));
    }
    if uri.ends_with(".counts.tsv") || uri.ends_with(".counts.tsv.gz") {
        return Ok(Some(("copynumber.SimpleCountCodec", GatkCodec::Count)));
    }
    if let Some(config) = crate::annotated_codec::canDecode(env, &config_file, path, uri)? {
        return Ok(Some(("AnnotatedIntervalCodec", GatkCodec::Annotated(config))));
    }
    if uri.ends_with(".config") {
        if let Some(cfg) = crate::xsv_codec::canDecodeFileChecks(env, path, uri)? {
            return Ok(Some((
                "xsvLocatableTable.XsvLocatableTableCodec",
                GatkCodec::Xsv(cfg),
            )));
        }
    }
    Ok(None)
}
pub(crate) fn getCodecForFile<'j>(env: &mut JNIEnv<'j>, path: &JObject) -> HtsResult<Codec<'j>> {
    selectCodec(env, path, None).map_err(|error| error.at_runtime(&[site("getCodecForFile", 454)]))
}

// FeatureManager.getCodecForFile(Path, Class), selecting VariantContext data only.
pub(crate) fn getVariantCodec<'j>(env: &mut JNIEnv<'j>, path: &JObject) -> HtsResult<JObject<'j>> {
    match selectCodec(env, path, Some("htsjdk/variant/variantcontext/VariantContext"))? {
        Codec::Hts(codec) => Ok(codec),
        Codec::Gatk(_) => unreachable!("no GATK-owned release codec returns VariantContext"),
    }
}
pub(crate) fn getNamedFeatureCodec<'j>(env: &mut JNIEnv<'j>, path: &JObject) -> HtsResult<JObject<'j>> {
    match selectCodec(env, path, Some("htsjdk/tribble/NamedFeature"))? {
        Codec::Hts(codec) => Ok(codec),
        Codec::Gatk(_) => unreachable!("no GATK-owned release codec returns NamedFeature"),
    }
}
fn selectCodec<'j>(
    env: &mut JNIEnv<'j>,
    path: &JObject,
    target: Option<&str>,
) -> HtsResult<Codec<'j>> {
    let absolute = env
        .call_method(path, "toAbsolutePath", "()Ljava/nio/file/Path;", &[])?
        .l()?;
    let uri = env
        .call_method(&absolute, "toUri", "()Ljava/net/URI;", &[])?
        .l()?;
    let uri = text(env, &uri, "toString")?;
    let mut candidates = getCandidateCodecsForFile(env, &uri)?;
    let mut own = gatkCandidate(env, path, &uri)?;
    if let Some(class) = target.filter(|_| !candidates.is_empty() || own.is_some()) {
        let expected = env.find_class(class)?;
        let mut matching = Vec::new();
        let mut observed = Vec::new();
        for (name, codec) in candidates {
            let feature = env
                .call_method(&codec, "getFeatureType", "()Ljava/lang/Class;", &[])?
                .l()?;
            observed.push(text(env, &feature, "getSimpleName")?);
            if env
                .call_method(
                    &expected,
                    "isAssignableFrom",
                    "(Ljava/lang/Class;)Z",
                    &[(&feature).into()],
                )?
                .z()?
            {
                matching.push((name, codec));
            }
        }
        candidates = matching;
        if let Some((_, codec)) = own.take() {
            let feature = match codec {
                GatkCodec::Gtf(_) => "GencodeGtfFeature",
                GatkCodec::RefSeq => "RefSeqFeature",
                GatkCodec::Bci(class) => class,
                GatkCodec::Baf => "BafEvidence",
                GatkCodec::ReadDepth => "DepthEvidence",
                GatkCodec::SiteDepth => "SiteDepth",
                GatkCodec::SplitRead => "SplitReadEvidence",
                GatkCodec::PairedEnd => "DiscordantPairEvidence",
                GatkCodec::Pileup => "SAMPileupFeature",
                GatkCodec::Count => "SimpleCount",
                GatkCodec::Table => "TableFeature",
                GatkCodec::Annotated(_) => "AnnotatedInterval",
                GatkCodec::Xsv(_) => "XsvTableFeature",
            };
            observed.push(feature.into());
        }
        if candidates.is_empty() {
            let name = text(env, &expected, "getSimpleName")?;
            return Err(Failure(2,format!("File {uri} is of the wrong type. It should contain Features of type {name}, but instead contains Features of type(s): [{}]",observed.join(", "))));
        }
    }
    let selected = if candidates.is_empty() {
        let (name, _) = own.as_ref().ok_or_else(|| {
            Failure(
                2,
                format!("Cannot read {uri} because no suitable codecs found"),
            )
        })?;
        Some(name.rsplit('.').next().unwrap_or(name))
    } else if candidates.len() == 1 && own.is_none() {
        Some(
            candidates[0]
                .0
                .rsplit('/')
                .next()
                .unwrap_or(candidates[0].0),
        )
    } else {
        None
    };
    if let Some(name) = selected {
        crate::command_line_program::toolInfo(
            env,
            "org.broadinstitute.hellbender.engine.FeatureManager",
            &format!("Using codec {name} to read file {uri}"),
        )?;
        return Ok(match own {
            Some((_, codec)) => Codec::Gatk(codec),
            None => Codec::Hts(candidates.pop().unwrap().1),
        });
    }
    let mut names = candidates
        .iter()
        .map(|(c, _)| c.replace('/', "."))
        .collect::<Vec<_>>();
    if let Some((name, _)) = own {
        names.push(format!("org.broadinstitute.hellbender.utils.codecs.{name}"))
    }
    Err(Failure(3,format!("org.broadinstitute.hellbender.exceptions.GATKException: Multiple codecs found able to decode file {uri}. This indicates a misconfiguration on the part of the codec authors. Matching codecs are: {} ",names.join(" "))))
}

/// The caller resolves FeatureInput to its indexed source at traversal startup.
/// Keep the original cache order, including records spanning the query start.
pub(crate) fn getFeatures<'a>(
    env: &mut JNIEnv,
    source: &'a mut crate::feature_data_source::IndexedFeatureSource,
    interval: &crate::simple_interval::SimpleInterval,
) -> HtsResult<impl Iterator<Item = (i32, &'a jni::objects::GlobalRef)>> {
    source.queryAndPrefetch(env, interval)?;
    Ok(source.cache.getCachedFeaturesUpToStopPosition(interval.getEnd()))
}

/// Indexed variant inputs owned by a VariantWalker. Descriptors are the
/// raw path and Barclay tag supplied at registration, not the displayed
/// path or an absolute path reconstructed from the header.
pub struct FeatureManager {
    tool: String,
    featureSources: Vec<(
        String,
        Option<String>,
        crate::feature_data_source::IndexedFeatureSource,
    )>,
}
impl FeatureManager {
    pub(crate) fn getSequenceDictionaries(&self) -> impl Iterator<Item = &JObject<'static>> + '_ {
        self.featureSources
            .iter()
            .filter_map(|(_, _, src)| src.dict.as_ref().map(|d| d.as_obj()))
    }

    pub fn new(tool: &str) -> Self {
        Self {
            tool: tool.to_owned(),
            featureSources: Vec::new(),
        }
    }

    pub fn addToFeatureSources(
        &mut self,
        env: &mut JNIEnv,
        path: &str,
        tag: Option<&str>,
        options: crate::genomicsdb_options::GenomicsDBOptions,
    ) -> HtsResult<()> {
        self.addFrom(env, path, tag, options, crate::feature_data_source::ReaderOrigin::Secondary)
    }

    pub(crate) fn addFrom(
        &mut self,
        env: &mut JNIEnv,
        path: &str,
        tag: Option<&str>,
        options: crate::genomicsdb_options::GenomicsDBOptions,
        origin: crate::feature_data_source::ReaderOrigin,
    ) -> HtsResult<()> {
        let descriptor = crate::feature_input::FeatureInput::from_argument(path, tag);
        self.addInput(env, descriptor, tag, options, origin)
    }

    pub(crate) fn addInput(
        &mut self,
        env: &mut JNIEnv,
        descriptor: crate::feature_input::FeatureInput,
        tag: Option<&str>,
        options: crate::genomicsdb_options::GenomicsDBOptions,
        origin: crate::feature_data_source::ReaderOrigin,
    ) -> HtsResult<()> {
        let path = descriptor.getFeaturePath();
        let reader = env.with_local_frame(64, |env| {
            crate::feature_data_source::IndexedFeatureSource::openFrom(
                env, descriptor, options, origin,
            )
        })?;
        if let Some((_, _, stored)) = self
            .featureSources
            .iter_mut()
            .find(|(p, t, _)| p == path && t.as_deref() == tag)
        {
            let old = std::mem::replace(stored, reader);
            env.call_method(old.reader.as_obj(), "close", "()V", &[])?;
        } else {
            self.featureSources
                .push((path.to_owned(), tag.map(str::to_owned), reader));
        }
        Ok(())
    }

    pub(crate) fn lookupDataSource(
        &mut self,
        env: &mut JNIEnv,
        path: &str,
        tag: Option<&str>,
    ) -> HtsResult<&mut crate::feature_data_source::IndexedFeatureSource> {
        if let Some((_, _, s)) = self
            .featureSources
            .iter_mut()
            .find(|(p, t, _)| p == path && t.as_deref() == tag)
        {
            return Ok(s);
        }
        let input = crate::feature_input::FeatureInput::from_argument(path, tag);
        let name = input.getName(env)?;
        Err(Failure(3,format!("org.broadinstitute.hellbender.exceptions.GATKException: FeatureInput {name} not found in feature manager's database for tool {}. In order to be detected, FeatureInputs must be declared in the tool class itself, a superclass of the tool class, or an @ArgumentCollection declared in the tool class or a superclass. They must also be annotated as an @Argument.",self.tool)))
    }

    pub fn close(&mut self, env: &mut JNIEnv) -> HtsResult<()> {
        for (path, tag, source) in self.featureSources.drain(..) {
            let input = crate::feature_input::FeatureInput::from_argument(&path, tag.as_deref());
            crate::feature_data_source::logCacheOnClose(env, input, source.cache.statistics)?;
            if let Err(e) = env.call_method(source.reader.as_obj(), "close", "()V", &[]) {
                if env.exception_check()? {
                    let ex = env.exception_occurred()?;
                    env.exception_clear()?;
                    if env.is_instance_of(&ex, "java/io/IOException")? {
                        return Err(Failure(3,format!("org.broadinstitute.hellbender.exceptions.GATKException: Error closing Feature reader for input {}",input.toString(env)?)));
                    }
                    env.throw(ex)?;
                }
                return Err(e.into());
            }
        }
        Ok(())
    }
}
