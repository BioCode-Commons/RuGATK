//! Input validation, annotation descriptions and output header.
use super::*;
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
        let h = i.inputHeader;
        if size(e, i.samples)? != 1 {
            return Err(bad(format!("ReblockGVCF can take multiple input GVCFs, but they must be non-overlapping shards from the same sample.  Found samples {}",text(e,i.samples,"toString")?)));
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
            return Err(user(format!("-tree-score-threshold-to-no-call is set to value greater than 0: {}, but the {TREE_SCORE} annotation is not present in the input GVCF.",text(e,&s,"toString")?)));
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
                return Err(user(format!("{key} is not in header of input GVCF but was requested to be kept by annotations-to-keep argument.")));
            }
            if countType(e, &line)? == "A" {
                return Err(user(format!("{key} is an allele specific annotation which is currently unsupported. Only fixed length annotations may be kept in reblocking.")));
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
        let writer = create(e)?;
        let vcfWriter = Self::createVcfWriter(
            e,
            &writer,
            &lines,
            i.samples,
            i.bands,
            &options,
            referenceReader,
        )?;
        Ok(Self {
            vcfWriter,
            annotationEngine,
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
        let list = array(e)?;
        for &n in bands {
            let a = boxed(e, n)?;
            add(e, &list, &a)?
        }
        let mut w = Writer::new(
            e,
            writer,
            &list,
            opts.floorBlocks,
            refReader,
            ReblockingOptions::new(false, opts.allowMissingHomRefData, opts.rgqThreshold),
        )
        .map_err(|err| {
            if let Some(msg) = err.1.strip_prefix("java.lang.IllegalArgumentException: ") {
                bad(format!("GQBands are malformed: {msg}"))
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
        &AnnotationArgs::default(),
        getDefaultVariantAnnotationGroups(),
    )
}
