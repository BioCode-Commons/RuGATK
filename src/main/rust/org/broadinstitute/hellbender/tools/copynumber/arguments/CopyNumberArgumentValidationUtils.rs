//! Dictionary, strict sort order and overlap checks for copy-number records.
#![allow(non_snake_case)]
#[cfg(feature = "htsjdk-jni")]
use crate::reference_types::{Failure, HtsResult};
#[cfg(feature = "jvm-free")]
use crate::failure::{Failure, HtsResult};
use crate::simple_interval::Locatable;
use std::collections::HashMap;

pub(crate) fn illegalArgument(message: impl std::fmt::Display) -> Failure {
    Failure(3, format!("java.lang.IllegalArgumentException: {message}"))
}

#[cfg(feature = "jvm-free")]
pub(crate) fn getValidatedMetadata<'a, M: PartialEq + 'a>(
    metadata: impl IntoIterator<Item = Option<&'a M>>,
) -> HtsResult<&'a M> {
    let mut supplied = metadata.into_iter().flatten();
    let first = supplied.next()
        .ok_or_else(|| illegalArgument("At least one collection must be non-null."))?;
    if supplied.any(|m| m != first) {
        return Err(illegalArgument("Metadata do not match."));
    }
    Ok(first)
}

#[cfg(feature = "jvm-free")]
pub(crate) fn validateInputs<'a>(inputs: impl IntoIterator<Item = &'a str>) -> HtsResult<()> {
    use crate::variant_walker::native::user;
    use ruhtsjdk::htsjdk::samtools::util::IOUtil;
    for input in inputs {
        if input.contains("://") {
            return Err(Failure(69, "Copy-number plots require local files in this build.".into()));
        }
        let path = std::path::Path::new(input);
        // The File overload defers missing inputs until the collection is read.
        let Ok(metadata) = path.metadata() else { continue; };
        if metadata.is_file() && IOUtil::assertFileIsReadable(path).is_err() {
            return Err(user(format!(
                "Couldn't read file {}. Error was: The input file cannot be read.  Check the permissions.",
                std::env::current_dir().map_err(user)?.join(path).display()
            )));
        }
        if metadata.is_dir() && IOUtil::assertDirectoryIsReadable(path).is_err() {
            return Err(user(std::env::current_dir().map_err(user)?.join(path).display()));
        }
    }
    Ok(())
}

#[cfg(feature = "jvm-free")]
pub(crate) fn validateAndPrepareOutputDirectories(dirs: &[&std::path::Path]) -> HtsResult<()> {
    use crate::variant_walker::native::user;
    use ruhtsjdk::htsjdk::samtools::util::IOUtil;
    for dir in dirs {
        let output = std::env::current_dir().map_err(user)?.join(dir);
        if !output.exists() {
            // IOUtils.createDirectory uses Files.createDirectory and requires
            // the immediate parent to exist.
            std::fs::create_dir(&output).map_err(|_| user(format!(
                "Couldn't write file {} because : The output directory does not exist and could not be created.",
                output.display()
            )))?;
            continue;
        }
        let writable = if output.is_dir() {
            IOUtil::assertDirectoryIsWritable(&output)
        } else {
            IOUtil::assertFileIsWritable(&output)
        };
        if writable.is_err() {
            return Err(user(format!(
                "Couldn't write file {} because : The output directory is not writeable.",
                output.display()
            )));
        }
    }
    Ok(())
}

#[cfg(feature = "jvm-free")]
pub(crate) fn getCanonicalPath(file: &std::path::Path) -> HtsResult<String> {
    use crate::variant_walker::native::user;
    use std::path::Component;
    // Java's canonical path can end with components that have not been created yet.
    let mut absolute = std::env::current_dir().map_err(user)?.join(file);
    let mut tail = Vec::new();
    while !absolute.exists() {
        match absolute.components().next_back() {
            Some(Component::Normal(name)) => tail.push(Some(name.to_owned())),
            Some(Component::ParentDir) => tail.push(None),
            _ => break,
        }
        if !absolute.pop() { break; }
    }
    let mut result = absolute.canonicalize().map_err(user)?;
    for component in tail.into_iter().rev() {
        if let Some(name) = component { result.push(name); }
        else { result.pop(); }
    }
    result.into_os_string().into_string().map_err(|_| user("Invalid UTF-8 path"))
}

/// GATK appends the prefix as text after the output directory's separator.
/// Joining it as a path would discard the directory for a leading slash.
#[cfg(feature = "jvm-free")]
pub(crate) fn getCanonicalOutputPath(
    directory: &std::path::Path,
    prefix: &str,
    suffix: &str,
) -> HtsResult<String> {
    let mut path = directory.as_os_str().to_os_string();
    if path.is_empty() {
        path.push(".");
    }
    path.push(std::path::MAIN_SEPARATOR_STR);
    path.push(prefix);
    path.push(suffix);
    getCanonicalPath(std::path::Path::new(&path))
}

#[cfg(feature = "jvm-free")]
pub(crate) fn integer(
    args: &rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments,
    name: &str, default: i32,
) -> HtsResult<i32> {
    use rupicard_jdk::java::lang::{integer::parseInt, j_str::JStr};
    let Some(raw) = args.get(name) else { return Ok(default); };
    parseInt(&JStr::from(raw)).map_err(|_| Failure(1, format!(
        "Argument {name} has a bad value: {raw}. Failure constructing 'Integer' from the string '{raw}'."
    )))
}

#[cfg(feature = "jvm-free")]
pub(crate) fn validateIntervalArgumentCollection(
    set: &str, exclusion_padding: i32, padding: i32, merging: &str,
) -> HtsResult<()> {
    if set != "UNION" {
        return Err(illegalArgument("Interval set rule must be set to UNION."));
    }
    if exclusion_padding != 0 {
        return Err(illegalArgument("Interval exclusion padding must be set to 0."));
    }
    if padding != 0 {
        return Err(illegalArgument("Interval padding must be set to 0."));
    }
    if merging != "OVERLAPPING_ONLY" {
        return Err(illegalArgument("Interval merging rule must be set to OVERLAPPING_ONLY."));
    }
    Ok(())
}

#[cfg(feature = "jvm-free")]
pub(crate) fn validateOutputFiles(files: &[&std::path::Path]) -> HtsResult<()> {
    use ruhtsjdk::htsjdk::samtools::util::IOUtil;

    for path in files {
        let absolute = if path.is_absolute() {
            path.to_path_buf()
        } else {
            std::env::current_dir().map_err(crate::variant_walker::native::user)?.join(path)
        };
        let target = if absolute.exists() { Some(absolute.as_path()) } else { absolute.parent() };
        // Java File.canWrite checks the selected target itself, including when
        // it is a directory. No higher ancestor can stand in for a missing parent.
        let writable = target.is_some_and(|path| match path.metadata() {
            Ok(meta) if meta.is_dir() => IOUtil::assertDirectoryIsWritable(path).is_ok(),
            Ok(_) => IOUtil::assertFileIsWritable(path).is_ok(),
            Err(_) => false,
        });
        if !writable {
            return Err(Failure(2, format!(
                "Couldn't write file {} because : The output file is not writeable.", absolute.display()
            )));
        }
    }
    Ok(())
}

pub(crate) fn validateIntervals<T: Locatable>(
    intervals: &[T],
    contigs: &HashMap<String, (i32, i32)>,
    trace: bool,
) -> HtsResult<()> {
    #[cfg(feature = "jvm-free")]
    let failure = |message: &str, _line| {
        let _ = trace;
        illegalArgument(message)
    };
    #[cfg(feature = "htsjdk-jni")]
    let failure = |message: &str, line| {
        let e = illegalArgument(message);
        if trace {
            crate::java_stack_trace::Site::new("org.broadinstitute.hellbender.tools.copynumber.arguments.CopyNumberArgumentValidationUtils","validateIntervals","CopyNumberArgumentValidationUtils.java",line).native(e)
        } else {
            e
        }
    };
    if intervals.iter().any(|i| {
        let Some(&(index, length)) = i.getContig().and_then(|name| contigs.get(name)) else { return true };
        index == -1 || i.getEnd() > length
    }) {
        return Err(failure("Records contained at least one interval that did not validate against the sequence dictionary.",71));
    }
    let key = |x: &T| (contigs[x.getContig().unwrap()].0, x.getStart(), x.getEnd());
    if intervals
        .windows(2)
        .any(|pair| key(&pair[0]) >= key(&pair[1]))
    {
        return Err(failure(
            "Records were not strictly sorted in dictionary order.",
            74,
        ));
    }
    for pair in intervals.windows(2) {
        let (a, b) = (&pair[0], &pair[1]);
        if a.getContig() == b.getContig() && a.getEnd() >= b.getStart() {
            return Err(failure(
                &format!("Records contain at least two overlapping intervals: {a} and {b}"),
                81,
            ));
        }
    }
    Ok(())
}

#[cfg(feature="jvm-free")]
pub(crate) fn resolveIntervals(
    path:&std::path::Path,
    args:Option<&rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments>,
    intervals:Option<Vec<crate::simple_interval::SimpleInterval>>,
)->HtsResult<(crate::simple_count_collection::SimpleCountCollection,Vec<crate::simple_interval::SimpleInterval>)>{
    use crate::{locatable_metadata::LocatableMetadata,simple_count_collection::SimpleCountCollection};
    let request=args.filter(|a|a.has("intervals")||a.has("exclude-intervals"));
    if let Some(a)=request {
        validateIntervalArgumentCollection(a.get("interval-set-rule").unwrap_or("UNION"),
            integer(a,"interval-exclusion-padding",0)?,integer(a,"interval-padding",0)?,
            a.get("interval-merging-rule").unwrap_or("ALL"))?;
    }
    let first=SimpleCountCollection::read(path)?;
    let selected=if let Some(a)=request {
        let specs:Vec<_>=a.values("intervals").iter().map(String::as_str).collect();
        crate::required_interval_argument_collection::resolveIntervals(&specs,a,first.getMetadata().getSequenceDictionary())?
    } else {
        intervals.unwrap_or_else(||first.getIntervals().cloned().collect())
    };
    Ok((first,selected))
}

#[cfg(feature="jvm-free")]
pub(crate) fn withGermlineScript(
    tmp:Option<&str>,
    name:&str,
    source:&[u8],
    run:impl FnOnce(&std::path::Path)->HtsResult<()>
)->HtsResult<()> {
    use crate::{train_variant_annotations_model::TemporaryFiles,variant_walker::native::user};
    use ruhtsjdk::htsjdk::io::{HtsPath, IOPath};
    use std::fs;
    // CommandLineProgram checks the GATKPath before startup. Resolve the
    // same local path for both filesystem names and file: URIs.
    let spec = tmp.map(HtsPath::new).transpose().map_err(user)?;
    let root = spec.as_ref().map(|p| p.toPath()).transpose().map_err(user)?;
    let scratch = TemporaryFiles::createTempDirectory(root, |id| {
        format!("gatk-cnv-{}-{id}", std::process::id())
    })?;
    let directory=scratch.directory();
    let file=directory.join(name);
    let result=fs::write(&file,source).map_err(user).and_then(|()|run(directory));
    // All transient inputs and the selected Python resource live under this
    // private directory. Results are written directly to the requested output.
    if let Ok(items)=fs::read_dir(directory){
        for item in items.flatten(){let _=fs::remove_file(item.path());}
    }
    result
}
