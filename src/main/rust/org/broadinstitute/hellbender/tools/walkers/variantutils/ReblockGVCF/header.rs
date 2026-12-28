//! Input validation, annotation descriptions and output header.
use super::*;
use crate::java_stack_trace::Site;

fn startupFailure(mut failure: Failure, line: i32) -> Failure {
    let mut trace = Failure(2, failure.2.take().unwrap_or_else(|| failure.1.clone()));
    if line == 303 {
        trace = Site::new(OWNER, "createVcfWriter", "ReblockGVCF.java", 315).native(trace);
    }
    trace = Site::new(OWNER, "onTraversalStart", "ReblockGVCF.java", line).native(trace);
    for site in crate::gatk_tool::variantWalkerCallers(false) {
        trace = site.native(trace);
    }
    failure.2 = Some(trace.1);
    failure
}
fn malformedBands(msg: &str, err: &Failure) -> Failure {
    let mut failure = startupFailure(bad(format!("GQBands are malformed: {msg}")), 303);
    if let (Some(trace), Some(cause)) = (&mut failure.2, &err.2) {
        let mut cause = Failure(3, cause.clone());
        for site in [
            Site::new(
                "org.broadinstitute.hellbender.utils.variant.writers.GVCFBlockCombiner",
                "<init>",
                "GVCFBlockCombiner.java",
                46,
            ),
            Site::new(
                "org.broadinstitute.hellbender.utils.variant.writers.GVCFWriter",
                "<init>",
                "GVCFWriter.java",
                40,
            ),
            Site::new(
                "org.broadinstitute.hellbender.utils.variant.writers.ReblockingGVCFWriter",
                "<init>",
                "ReblockingGVCFWriter.java",
                16,
            ),
            Site::new(OWNER, "createVcfWriter", "ReblockGVCF.java", 313),
        ] {
            cause = site.native(cause);
        }
        let shared = 1 + crate::gatk_tool::variantWalkerCallers(false).len();
        trace.push_str(&format!("\nCaused by: {}\n\t... {shared} more", cause.1));
    }
    failure
}
fn info<'j>(e: &mut JNIEnv<'j>, header: &JObject, k: &str) -> HtsResult<JObject<'j>> {
    let k = e.new_string(k)?;
    Ok(invoke!(
        e,
        header,
        "getInfoHeaderLine",
        "(Ljava/lang/String;)Lhtsjdk/variant/vcf/VCFInfoHeaderLine;",
        &[(&k).into()]
    )?
    .l()?)
}
fn countType(e: &mut JNIEnv, line: &JObject) -> HtsResult<String> {
    let typ = invoke!(
        e,
        line,
        "getCountType",
        "()Lhtsjdk/variant/vcf/VCFHeaderLineCount;",
        &[]
    )?
    .l()?;
    text(e, &typ, "name")
}
fn merge(e: &mut JNIEnv, lines: &JObject, src: &JObject) -> HtsResult<()> {
    invoke!(
        e,
        lines,
        "addAll",
        "(Ljava/util/Collection;)Z",
        &[src.into()]
    )?;
    Ok(())
}

pub struct Inputs<'a> {
    pub inputHeader: &'a JObject<'a>,
    pub samples: &'a JObject<'a>,
    pub toolHeaderLines: &'a JObject<'a>,
    pub bands: &'a [i32],
    pub annotations: &'a Descriptor,
    pub dbsnp: bool,
}

impl<'r> ReblockGVCF<'r> {
    pub fn onTraversalStart<'j>(
        e: &mut JNIEnv<'j>,
        i: Inputs,
        options: Options,
        referenceReader: &'r mut Reference,
        create: impl FnOnce(&mut JNIEnv<'j>) -> HtsResult<JObject<'j>>,
    ) -> HtsResult<Self> {
        Self::onTraversalStartWithWriter(
            e,
            i,
            options,
            |_| Ok(referenceReader),
            |e| {
                let raw = create(e)?;
                crate::utils::nonNull(&raw)?;
                Ok(Box::new(e.new_global_ref(raw)?))
            },
        )
    }

    pub(crate) fn onTraversalStartWithWriter<'j>(
        e: &mut JNIEnv<'j>,
        i: Inputs,
        options: Options,
        openReference: impl FnOnce(&mut JNIEnv<'j>) -> HtsResult<&'r mut Reference>,
        create: impl FnOnce(
            &mut JNIEnv<'j>,
        )
            -> HtsResult<Box<dyn crate::sharding_vcf_writer::VariantContextWriter>>,
    ) -> HtsResult<Self> {
        let h = i.inputHeader;
        if size(e, i.samples)? != 1 {
            return Err(startupFailure(bad(format!("ReblockGVCF can take multiple input GVCFs, but they must be non-overlapping shards from the same sample.  Found samples {}",text(e,i.samples,"toString")?)),231));
        }
        if options.treeScoreThreshold > 0. && info(e, h, TREE_SCORE)?.is_null() {
            let s = e
                .call_static_method(
                    "java/lang/Double",
                    "valueOf",
                    "(D)Ljava/lang/Double;",
                    &[options.treeScoreThreshold.into()],
                )?
                .l()?;
            return Err(startupFailure(user(format!("-tree-score-threshold-to-no-call is set to value greater than 0: {}, but the {TREE_SCORE} annotation is not present in the input GVCF.",text(e,&s,"toString")?)),237));
        }
        let sorted = invoke!(e, h, "getMetaDataInSortedOrder", "()Ljava/util/Set;", &[])?.l()?;
        let lines = e.new_object(
            "java/util/HashSet",
            "(Ljava/util/Collection;)V",
            &[(&sorted).into()],
        )?;
        each(e, &sorted, |e, line| {
            let key = text(e, line, "getKey")?;
            if key.starts_with(crate::gvcf_writer::GVCF_BLOCK)
                || key == "INFO" && {
                    let id = text(e, line, "getID")?;
                    id == RAW_RMS_MAPPING_QUALITY_DEPRECATED || REMOVE.contains(&id.as_str())
                }
            {
                invoke!(e, &lines, "remove", "(Ljava/lang/Object;)Z", &[line.into()])?;
            }
            Ok(())
        })?;
        for a in &options.formatAnnotationsToRemove {
            let k = e.new_string(a)?;
            if invoke!(
                e,
                h,
                "getFormatHeaderLine",
                "(Ljava/lang/String;)Lhtsjdk/variant/vcf/VCFFormatHeaderLine;",
                &[(&k).into()]
            )?
            .l()?
            .is_null()
            {
                warn(e,&format!("FORMAT level annotation {a}, which was requested to be removed by --format-annotations-to-remove, not found in input GVCF header."))?;
            }
        }
        let formats = invoke!(
            e,
            h,
            "getFormatHeaderLines",
            "()Ljava/util/Collection;",
            &[]
        )?
        .l()?;
        if !options.formatAnnotationsToRemove.is_empty() {
            each(e, &formats, |e, line| {
                if options
                    .formatAnnotationsToRemove
                    .contains(&text(e, line, "getID")?)
                {
                    invoke!(e, &lines, "remove", "(Ljava/lang/Object;)Z", &[line.into()])?;
                }
                Ok(())
            })?;
        }
        merge(e, &lines, i.toolHeaderLines)?;
        let genotypingEngine = Self::createGenotypingEngine(e, &options)?;
        let mut annotationEngine = Self::createAnnotationEngine(i.annotations, i.dbsnp)?;
        let descriptions = annotationEngine.getVCFAnnotationDescriptions(e, false)?;
        merge(e, &lines, &descriptions)?;
        let dp = e.new_string("DP")?;
        let line = e
            .call_static_method(
                STANDARD,
                "getInfoLine",
                "(Ljava/lang/String;)Lhtsjdk/variant/vcf/VCFInfoHeaderLine;",
                &[(&dp).into()],
            )?
            .l()?;
        add(e, &lines, &line)?;
        let mut registry = GATKVCFHeaderLines::default();
        for k in [
            RAW_QUAL_APPROX_KEY,
            AS_RAW_QUAL_APPROX_KEY,
            VARIANT_DEPTH_KEY,
            AS_VARIANT_DEPTH_KEY,
            RAW_GENOTYPE_COUNT_KEY,
            RAW_MAPPING_QUALITY_WITH_DEPTH_KEY,
            MAPPING_QUALITY_DEPTH_DEPRECATED,
            RAW_RMS_MAPPING_QUALITY_DEPRECATED,
        ] {
            if k == RAW_RMS_MAPPING_QUALITY_DEPRECATED && info(e, h, k)?.is_null() {
                continue;
            }
            let line = registry.getInfoLine(e, k, false)?;
            add(e, &lines, &line)?;
        }
        for key in &options.annotationsToKeep {
            let line = info(e, h, key)?;
            if line.is_null() {
                return Err(startupFailure(user(format!("{key} is not in header of input GVCF but was requested to be kept by annotations-to-keep argument.")),280));
            }
            if countType(e, &line)? == "A" {
                return Err(startupFailure(user(format!("{key} is an allele specific annotation which is currently unsupported. Only fixed length annotations may be kept in reblocking.")),276));
            }
            add(e, &lines, &line)?;
        }
        if options.addFiltersToFormatField {
            let ft = e.new_string("FT")?;
            let line = e
                .call_static_method(
                    STANDARD,
                    "getFormatLine",
                    "(Ljava/lang/String;)Lhtsjdk/variant/vcf/VCFFormatHeaderLine;",
                    &[(&ft).into()],
                )?
                .l()?;
            add(e, &lines, &line)?;
        }
        let mut alleleBasedLengthAnnots = Vec::new();
        each(e, &formats, |e, line| {
            if matches!(countType(e, line)?.as_str(), "A" | "R" | "G") {
                alleleBasedLengthAnnots.push(text(e, line, "getID")?)
            }
            Ok(())
        })?;
        if i.dbsnp {
            let k = e.new_string("DB")?;
            let keys = e.new_object_array(1, "java/lang/String", &k)?;
            e.call_static_method(
                STANDARD,
                "addStandardInfoLines",
                "(Ljava/util/Set;Z[Ljava/lang/String;)Ljava/util/Set;",
                &[(&lines).into(), true.into(), (&keys).into()],
            )?;
        }
        let referenceReader = openReference(e)?;
        let writer = create(e)?;
        let vcfWriter = Self::createVcfWriterWithSink(
            e,
            writer,
            &lines,
            i.samples,
            i.bands,
            &options,
            referenceReader,
        )?;
        Ok(Self {
            vcfWriter,
            annotationEngine,
            genotypingEngine,
            options,
            alleleBasedLengthAnnots,
        })
    }
    fn createAnnotationEngine(plugin: &Descriptor, dbsnp: bool) -> HtsResult<Engine> {
        Engine::new(plugin, dbsnp, false, false, &Default::default())
    }
    pub fn createVcfWriter(
        e: &mut JNIEnv,
        writer: &JObject,
        lines: &JObject,
        samples: &JObject,
        bands: &[i32],
        opts: &Options,
        refReader: &'r mut Reference,
    ) -> HtsResult<Writer<'r>> {
        crate::utils::nonNull(writer)?;
        let writer = Box::new(e.new_global_ref(writer)?);
        Self::createVcfWriterWithSink(e, writer, lines, samples, bands, opts, refReader)
    }
    fn createVcfWriterWithSink(
        e: &mut JNIEnv,
        writer: Box<dyn crate::sharding_vcf_writer::VariantContextWriter>,
        lines: &JObject,
        samples: &JObject,
        bands: &[i32],
        opts: &Options,
        refReader: &'r mut Reference,
    ) -> HtsResult<Writer<'r>> {
        let list = array(e)?;
        for &n in bands {
            let a = boxed(e, n)?;
            add(e, &list, &a)?
        }
        let mut w = Writer::withWriter(
            e,
            writer,
            &list,
            opts.floorBlocks,
            refReader,
            ReblockingOptions::new(
                opts.dropLowQuals,
                opts.allowMissingHomRefData,
                opts.rgqThreshold,
            ),
        )
        .map_err(|err| {
            if let Some(msg) = err.1.strip_prefix("java.lang.IllegalArgumentException: ") {
                malformedBands(msg, &err)
            } else {
                err
            }
        })?;
        let h = e.new_object(
            "htsjdk/variant/vcf/VCFHeader",
            "(Ljava/util/Set;Ljava/util/Set;)V",
            &[lines.into(), samples.into()],
        )?;
        w.writeHeader(e, &h)?;
        Ok(w)
    }
}
pub fn defaultAnnotations(e: &mut JNIEnv) -> HtsResult<Descriptor> {
    Descriptor::validateAndResolvePlugins(
        e,
        &AnnotationArgs::<Vec<String>>::default(),
        getDefaultVariantAnnotationGroups(),
    )
}
