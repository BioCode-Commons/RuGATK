//! Post-traversal read report with a Python copy step.
use super::{
    ExampleReadWalkerWithReference, GATKPath, HtsResult, ParsedArguments, ReadTraversal,
    ReferenceContext,
};
use crate::{python_script_executor::PythonScriptExecutor, user_exception::UserException};
use std::{fs::File, io::BufWriter};

pub(super) fn run(
    a: &ParsedArguments<'_>,
    reads: ReadTraversal<'_>,
    mut python: PythonScriptExecutor,
) -> HtsResult<()> {
    super::check_python_environment()?;
    let output = super::example_file(a, "output")?;
    let copy = super::example_file(a, "pythonOutputFile")?;
    reads.traverse_partial(
        a,
        |_| {
            let reference = GATKPath::fromArguments(a, "reference")?
                .map(|p| ReferenceContext::new(p.toPath()?))
                .transpose()?;
            let stream = File::create(&output).map_err(|error| {
                UserException::with_cause(
                    output.clone(),
                    &format!(
                        "java.io.FileNotFoundException: {} ({})",
                        output,
                        crate::process_controller_base::ioReason(&error)
                    ),
                )
            })?;
            Ok(ExampleReadWalkerWithReference {
                output: BufWriter::new(Box::new(stream)),
                reference,
            })
        },
        |_| Ok(()),
        ExampleReadWalkerWithReference::apply,
        ExampleReadWalkerWithReference::close,
        |_, _| false,
    )?;
    // Use separate arguments for filenames so Python never evaluates the paths.
    let copied=python.executeCommand("import sys\nwith open(sys.argv[1]) as src:\n    lines = src.readlines()\nwith open(sys.argv[2], 'w') as dest:\n    dest.writelines(lines)\n",&[],&[output,copy])?;
    println!("Tool returned:\n{copied}");
    Ok(())
}
