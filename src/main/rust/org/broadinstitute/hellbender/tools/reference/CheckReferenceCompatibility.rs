//! Compare a BAM/CRAM or VCF dictionary against one or more reference FASTAs.

const TOOL: &str = "CheckReferenceCompatibility";
use crate::sequence_dictionary_validation_argument_collection::NoValidationCollection;

// This tool compares dictionaries which need not agree on startup.
fn getSequenceDictionaryValidationArgumentCollection() -> NoValidationCollection {
    NoValidationCollection
}

struct CompatibilityRecord {
    reference: String,
    compatibilityStatus: &'static str,
    summary: String,
}

impl CompatibilityRecord {
    fn new(reference: String, compatibilityStatus: &'static str, summary: String) -> Self {
        Self { reference, compatibilityStatus, summary }
    }

    fn getRefAsString(&self) -> &str {
        &self.reference
    }

    fn getCompatibilityStatus(&self) -> &'static str {
        self.compatibilityStatus
    }

    fn getSummary(&self) -> &str {
        &self.summary
    }
}

pub use native::run_os;

mod native {
    use super::CompatibilityRecord;
    use crate::{
        compare_references::{column, comparisonReferences, withReferenceStartup},
        failure::{Failure, HtsResult},
        gatk_annotation_plugin_native::warning,
        gatk_path::{inputPathFailure, GATKPath},
        gatk_tool_native::sequences,
        main_program::ToolUsage,
        optional_reference_input_argument_collection::OptionalReferenceInputArgumentCollection,
        queryname_sam::{exception, scalarGATKPath, withParsedArguments},
        read_input_argument_collection::{bindReadValidationStringency, BoundReadPaths},
        required_interval_argument_collection::ReadIntervalOptions,
        read_walker_native::{sam::ReadToolOptions, ReadsPathDataSource},
        reference_context_native::ReferenceContext,
        reference_input_argument_collection::ReferenceInputArgumentCollection,
        reference_pair::{ReferencePair, Status},
        reference_sequence_table::{
            Dictionaries, MD5CalculationMode, Reference, ReferenceSequenceTable,
        },
        sequence_dictionary_utils::{compareDictionaries, SequenceDictionaryCompatibility},
        variant_walker::native::{open, user},
    };
    use ruhtsjdk::htsjdk::{
        io::IOPath,
        samtools::SAMSequenceDictionary,
    };
    use rupicard_barclay::argparser::command_line_argument_parser::{
        ArgumentSpec as Spec, ParsedArguments,
    };
    use std::{
        collections::HashSet,
        ffi::OsStr,
        fs::File,
        io::{self, BufWriter, Write},
        path::{Path, PathBuf},
        process::ExitCode,
    };

    struct InputPaths<'a> {
        reads: BoundReadPaths<'a>,
        reference: OptionalReferenceInputArgumentCollection,
        comparisons: Vec<GATKPath<'a>>,
        variant: Option<GATKPath<'a>>,
        master: Option<GATKPath<'a>>,
        seconds: f64,
    }

    fn reference_path(path: PathBuf) -> HtsResult<Reference> {
        let name = path
            .file_name()
            .and_then(OsStr::to_str)
            .ok_or("Missing reference filename")?
            .to_owned();
        Ok(Reference { path, name })
    }

    struct CheckReferenceCompatibilityTableWriter<W: Write>(BufWriter<W>);

    impl CheckReferenceCompatibilityTableWriter<File> {
        fn new(path: &Path) -> io::Result<Self> {
            File::create(path).map(Self::fromWriter)
        }
    }

    impl<W: Write> CheckReferenceCompatibilityTableWriter<W> {
        fn fromWriter(writer: W) -> Self {
            Self(BufWriter::new(writer))
        }

        fn composeLine(&mut self, record: &CompatibilityRecord) -> io::Result<()> {
            column(&mut self.0, record.getRefAsString())?;
            write!(self.0, "\t{}\t", record.getCompatibilityStatus())?;
            column(&mut self.0, record.getSummary())?;
            writeln!(self.0)
        }

        fn write(mut self, name: &str, records: &[CompatibilityRecord]) -> io::Result<()> {
            writeln!(self.0, "#Current Reference: {name}")?;
            writeln!(self.0, "Reference\tCompatibility\tSummary")?;
            for record in records {
                self.composeLine(record)?;
            }
            self.0.flush()
        }
    }

    struct CheckReferenceCompatibility {
        dictionaries: Dictionaries,
        md5sPresent: bool,
    }
    impl CheckReferenceCompatibility {
        fn dictionaryHasMD5s(dict: &SAMSequenceDictionary) -> bool {
            dict.getSequences().iter().all(|s| s.getMd5().is_some())
        }
        fn onTraversalStart(
            args: &ParsedArguments<'_>, options: ReadIntervalOptions,
            paths: InputPaths<'_>,
        ) -> HtsResult<Self> {
            let super::NoValidationCollection = super::getSequenceDictionaryValidationArgumentCollection();
            let master = paths.master.as_ref()
                .map(crate::reference_utils_native::loadFastaDictionaryPath).transpose()?;
            let ref_path = paths.reference.getReferencePath()?;
            let supplied_reference = ref_path.map(ReferenceContext::new).transpose()?;
            // GATKTool.onStartup opens all readers and resolves intervals
            // before this tool checks the number of inputs. Only sequence
            // dictionary compatibility checks are disabled here.
            let reads = if paths.reads.sources.is_empty() {
                None
            } else {
                Some(ReadsPathDataSource::openBound(args, ref_path, false, paths.reads)?)
            };
            let validate_intervals = |reads: Option<&SAMSequenceDictionary>| -> HtsResult<()> {
                if args.values("intervals").is_empty()
                    && args.values("exclude-intervals").is_empty()
                {
                    return Ok(());
                }
                // GATKTool initializes intervals before this tool opens its independent
                // VCF and -refcomp dictionaries. They cannot supply traversal bounds.
                let dictionary = match (master.as_ref(), supplied_reference.as_ref()) {
                    (Some(dict), _) => dict,
                    (_, Some(ctx)) => ctx.getSequenceDictionary()?,
                    _ => reads.ok_or_else(||user("We require a sequence dictionary from a reference, a source of reads, or a source of variants to process intervals.  Since reference and reads files generally contain sequence dictionaries, this error most commonly occurs for VariantWalkers that do not require a reference or reads.  You can fix the problem by passing a reference file with a sequence dictionary via the -R argument or you can run the tool UpdateVCFSequenceDictionary on your vcf."))?,
                };
                options.resolve(args, dictionary).inspect_err(|err| {
                    ToolUsage::CheckReferenceCompatibility.print_read_interval_error_usage(args, err)
                })?;
                Ok(())
            };
            validate_intervals(reads.as_ref().map(|r| r.getHeader().getSequenceDictionary()))?;
            crate::progress_meter::ProgressMeter::validateSeconds(paths.seconds)?;
            Self::initializeSequenceDictionaryForInput(
                paths.variant.as_ref(), reads, supplied_reference, paths.comparisons,
            )
        }

        fn initializeSequenceDictionaryForInput(
            variant: Option<&GATKPath<'_>>,
            reads: Option<ReadsPathDataSource<'_>>,
            supplied_reference: Option<ReferenceContext>,
            references: Vec<GATKPath<'_>>,
        ) -> HtsResult<Self> {
            let has_input = reads.is_some() || variant.is_some();
            let mut dictionaries = Dictionaries::new();
            if let Some(mut reads) = reads {
                if variant.is_some() {
                    return Err(user(
                        "Bad input: Both BAM and VCF specified. Tool analyzes one input at a time.",
                    ));
                }
                let input = reads.singleSource().ok_or_else(||
                    user("Bad input: Tool analyzes one reads input at a time.")
                )?;
                let spec = reference_path(input.toPath().map_err(user)?.to_owned())?;
                let dict = reads.getHeader().getSequenceDictionary().clone();
                reads.close()?;
                dictionaries.push((spec, dict));
            } else if let Some(file) = variant {
                // The upstream String constructor receives vcfPath.toString(),
                // including its tag. The report still uses vcfPath.toPath().
                // Reuse the original provider for the ordinary untagged case.
                let tagged = file.getTag().map(|_| GATKPath::new(&file.toString())).transpose()?;
                let source = tagged.as_ref().unwrap_or(file);
                let path = source.asHtsPath().toPath().map_err(inputPathFailure)?;
                let mut reader = match open(path.to_str().ok_or("Invalid VCF path")?, false) {
                    Ok(reader) => reader,
                    Err(e) => {
                        // Preserve FeatureManager's codec-selection error on non-variant
                        // input, without another header read on the successful path.
                        if path.is_file() {
                            crate::feature_manager_native::getCodecForFile(source.getURIString())?;
                        }
                        return Err(e);
                    }
                };
                let dict = reader.getHeader().getSequenceDictionary().map_err(user)?;
                reader.close().map_err(user)?;
                let name_path = if tagged.is_some() { file.toPath()? } else { path };
                let spec = reference_path(name_path.to_owned())?;
                let dict=dict.ok_or_else(||exception("java.lang.NullPointerException","Cannot invoke \"htsjdk.samtools.SAMSequenceDictionary.getSequences()\" because \"dictionary\" is null"))?;
                dictionaries.push((spec, dict));
            }
            if let Some(ctx) = supplied_reference {
                ctx.close()?;
            }
            let md5sPresent = dictionaries
                .first()
                .is_some_and(|(_, q)| Self::dictionaryHasMD5s(q));
            let multiple = references.len() > 1;
            let first_reference = dictionaries.len();
            let mut keys = Vec::new();
            for key in references {
                let spec = reference_path(key.asHtsPath().toPath().map_err(inputPathFailure)?.to_owned())?;
                let ctx = ReferenceContext::new(&spec.path)?;
                let dict = ctx.getSequenceDictionary()?.clone();
                ctx.close()?;
                // LinkedHashMap replaces a repeated GATKPath in place. Distinct
                // tags of the same URI remain separate, in insertion order.
                if multiple {
                    if let Some(at) = keys.iter().position(|prior| prior == &key) {
                        dictionaries[first_reference + at].1 = dict;
                        continue;
                    }
                    keys.push(key);
                }
                dictionaries.push((spec, dict));
            }
            if !has_input {
                return Err(user("Bad input: No input provided."));
            }
            Ok(Self {
                dictionaries,
                md5sPresent,
            })
        }
        fn getMissingSequencesIfSubset(
            query: &SAMSequenceDictionary,
            dict: &SAMSequenceDictionary,
        ) -> String {
            // Compare actual names, not aliases recognized by getSequence().
            let present: HashSet<_> = query
                .getSequences()
                .iter()
                .filter_map(|s| s.getSequenceName())
                .collect();
            let missing: Vec<_> = dict
                .getSequences()
                .iter()
                .filter_map(|s| s.getSequenceName())
                .filter(|name| !present.contains(name))
                .collect();
            format!("[{}]", missing.join(", "))
        }
        fn evaluateCompatibilityWithMD5Table(
            pair: &ReferencePair,
            query: &SAMSequenceDictionary,
            dict: &SAMSequenceDictionary,
        ) -> HtsResult<CompatibilityRecord> {
            let status = pair.getAnalysis();
            let (label, summary) = if status.contains(&Status::EXACT_MATCH) {
                (
                    "COMPATIBLE",
                    "The sequence dictionaries exactly match".to_owned(),
                )
            } else if status.len() == 1 && status.contains(&Status::SUBSET) {
                let missing = Self::getMissingSequencesIfSubset(query, dict);
                ("COMPATIBLE_SUBSET",format!("The sequence dictionary in {} is a subset of the {} reference sequence dictionary. Missing sequence(s): {missing}",pair.getRef1AsString(),pair.getRef2AsString()))
            } else {
                let list = status
                    .iter()
                    .map(|s| format!("{s:?}"))
                    .collect::<Vec<_>>()
                    .join(", ");
                ("NOT_COMPATIBLE",format!("Status: [{list}]. Run CompareReferences tool for more information on reference differences."))
            };
            Ok(CompatibilityRecord::new(pair.getRef2AsString().to_owned(), label, summary))
        }
        fn evaluateCompatibilityWithoutMD5(
            query: &SAMSequenceDictionary,
            querySequences: &[(String, i32)],
            queryName: &str,
            reference: &Reference,
            dict: &SAMSequenceDictionary,
        ) -> HtsResult<CompatibilityRecord> {
            let status = compareDictionaries(&sequences(dict)?, querySequences, false);
            let (label,summary)=match status {
            SequenceDictionaryCompatibility::IDENTICAL=>("COMPATIBLE","All sequence names and lengths match in the sequence dictionaries. Since the MD5s are lacking, we can't confirm there aren't mismatching bases in the references.".into()),
            SequenceDictionaryCompatibility::SUPERSET=>("COMPATIBLE_SUBSET",format!("All sequence names and lengths present in the sequence dictionaries match, but {} is a subset of {}. Missing sequence(s): {}. Since the MD5s are lacking, we can't confirm there aren't mismatching bases in the references.",queryName, reference.name, Self::getMissingSequencesIfSubset(query,dict))),
            other=>("NOT_COMPATIBLE",format!("Status: {other:?}. Run CompareReferences tool for more information on reference differences.")),
        };
            Ok(CompatibilityRecord::new(reference.name.clone(), label, summary))
        }
        fn traverse(self, args: &ParsedArguments<'_>, output: Option<&GATKPath<'_>>) -> HtsResult<()> {
            let warn = args.get("verbosity") != Some("ERROR");
            let mut records = Vec::with_capacity(self.dictionaries.len() - 1);
            let name = self.dictionaries[0].0.name.clone();
            if self.md5sPresent {
                let mut table =
                    ReferenceSequenceTable::new(self.dictionaries, MD5CalculationMode::USE_DICT);
                table.build(warn)?;
                let dictionaries = table.referenceDictionaries();
                let (key, query) = &dictionaries[0];
                let pairs = table.compareAgainstKeyReference(key)?;
                for (pair, (_, reference)) in pairs.iter().zip(&dictionaries[1..]) {
                    records.push(Self::evaluateCompatibilityWithMD5Table(
                        pair, query, reference,
                    )?);
                }
            } else {
                if warn {
                    const RULE: &str = "************************************************************************************************************************";
                    warning(super::TOOL, format_args!("{RULE}"));
                    warning(super::TOOL, format_args!("* Comparison lacking MD5. All comparisons based on sequence name and length, which could hide mismatching references.  *"));
                    warning(super::TOOL, format_args!("{RULE}"));
                }
                let query = &self.dictionaries[0].1;
                let names = sequences(query)?;
                for (r, dict) in &self.dictionaries[1..] {
                    if !dict.equals(query) {
                        records.push(Self::evaluateCompatibilityWithoutMD5(
                            query, &names, &name, r, dict,
                        )?);
                    }
                }
            }
            Self::writeOutput(&records, &name, output)
        }
        fn writeOutput(
            records: &[CompatibilityRecord],
            name: &str,
            output: Option<&GATKPath<'_>>,
        ) -> HtsResult<()> {
            if let Some(file) = output {
                let target = file.toPath()?;
                CheckReferenceCompatibilityTableWriter::new(target)
                    .and_then(|w| w.write(name, records))
                    .map_err(|e| {
                        let raw = file.getRawInputString();
                        let detail = if e.kind() == io::ErrorKind::NotFound {
                            target.display().to_string()
                        } else {
                            format!("{}: {}", target.display(), e.to_string().split(" (os error ").next().unwrap_or(""))
                        };
                        user(format!("Couldn't write file {raw} because Failed to write output table. with exception {detail}"))
                    })
            } else {
                CheckReferenceCompatibilityTableWriter::fromWriter(io::stdout().lock())
                    .write(name, records).map_err(user)
            }
        }
    }
    pub fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
        let mut fields = vec![
            Spec::new("help", "h", true, true),
            Spec::new("references-to-compare", "refcomp", false, true).taggable(),
            Spec::new("variant", "V", false, false).taggable(),
            Spec::new("input", "I", false, true).taggable(),
            Spec::new("reference", "R", false, false).taggable(),
            Spec::new("read-index", "read-index", false, true).taggable(),
            Spec::new("read-validation-stringency", "VS", false, false),
            Spec::new("sequence-dictionary", "", false, false).taggable(),
            Spec::new("disable-bam-index-caching", "DBIC", true, false),
            Spec::new("intervals", "L", false, true).suppress_file_expansion(),
            Spec::new("exclude-intervals", "XL", false, true).suppress_file_expansion(),
            Spec::new("interval-padding", "ip", false, false),
            Spec::new("interval-exclusion-padding", "ixp", false, false),
            Spec::new("interval-set-rule", "isr", false, false),
            Spec::new("interval-merging-rule", "imr", false, false),
            Spec::new("output", "O", false, false).taggable(),
            Spec::new("tmp-dir", "", false, false).taggable(),
            Spec::new("QUIET", "", true, false),
            Spec::new("verbosity", "verbosity", false, false),
            Spec::new("add-output-sam-program-record", "add-output-sam-program-record", true, false),
            Spec::new("add-output-vcf-command-line", "add-output-vcf-command-line", true, false),
        ];
        // This command disables dictionary validation through NoValidationCollection.
        ReadToolOptions::extend_inherited(&mut fields);
        fields.extend_from_slice(ReadToolOptions::WRITER_ARGUMENTS);
        let usage = ToolUsage::CheckReferenceCompatibility;
        crate::variant_walker::native::report(withParsedArguments(args, &fields, Some(usage), |args| {
            // NamedArgumentDefinition warns before --verbosity or --QUIET
            // applies. Never resolve a cleared path or open its provider.
            for message in &args.warnings {
                warning("NamedArgumentDefinition", format_args!("{message}"));
            }
            let bind = || -> HtsResult<_> {
                let verbosity = crate::logging_utils::bindVerbosity(args.get("verbosity"))?;
                bindReadValidationStringency(args)?;
                ReadToolOptions::validate_shard_limit(args)?;
                let options = ReadIntervalOptions::bind_set(args)?;
                // Construct argument values without opening any providers. A
                // malformed argument precedes even an inaccessible input URI.
                let comparisons = comparisonReferences(args)?;
                let sources = BoundReadPaths::bindOptionalInputs(args)?;
                let seconds = ReadToolOptions::parse_seconds(args)?;
                let options = options.bind_merge(args)?;
                let reference = OptionalReferenceInputArgumentCollection::new(scalarGATKPath(args, "reference"))?;
                let retries = crate::read_walker_native::bindReadRetries(args)?;
                let variant = GATKPath::fromArguments(args, "variant")?;
                let master = GATKPath::fromArguments(args, "sequence-dictionary")?;
                let options = options.bind_exclusion(args)?.bind_padding(args)?;
                let output = GATKPath::fromArguments(args, "output")?;
                let tmp = GATKPath::fromArguments(args, "tmp-dir")?;
                let reads = BoundReadPaths::bindRemaining(args, sources)?;
                let paths = InputPaths { reads, reference, comparisons, variant, master, seconds };
                Ok((options, paths, output, tmp, verbosity, retries))
            };
            let (options, paths, output, tmp, verbosity, retries) = bind()
                .inspect_err(|_| usage.print_parse_error_usage())?;
            if paths.comparisons.is_empty() {
                let error = Failure(1, "Argument references-to-compare was missing: Argument 'references-to-compare' is required".into());
                usage.print_read_interval_error_usage(args, &error);
                return Err(error);
            }
            let temp = tmp.as_ref().map(GATKPath::asHtsPath);
            withReferenceStartup(args, super::TOOL, verbosity, temp, |_| {
                crate::command_line_program_native::validateGcsMaxRetries(retries)?;
                CheckReferenceCompatibility::onTraversalStart(args, options, paths)?.traverse(args, output.as_ref())
            })
        }))
    }
}
