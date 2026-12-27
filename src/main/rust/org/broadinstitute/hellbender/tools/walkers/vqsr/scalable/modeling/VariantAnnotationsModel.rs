#![allow(non_snake_case)]
use crate::failure::{Failure, HtsResult};
use std::path::{Path, PathBuf};
pub trait VariantAnnotationsModel {
    fn trainAndSerialize(
        &self,
        trainingAnnotationsFile: &Path,
        unlabeledAnnotationsFile: Option<&Path>,
        outputPrefix: &str,
    ) -> HtsResult<()>;
}
fn path_failure(e: std::io::Error) -> Failure {
    Failure(2,format!("org.broadinstitute.hellbender.exceptions.UserException$BadInput: Encountered exception resolving canonical file paths: java.io.IOException: {e}"))
}
pub(crate) fn absolute(path: &Path) -> HtsResult<PathBuf> {
    std::path::absolute(path).map_err(path_failure)
}
/// File.getCanonicalPath also succeeds for an output that does not yet
/// exist. Resolve links in the prefix and collapse missing suffix components.
pub(crate) fn canonical(path: &Path) -> HtsResult<String> {
    use std::path::Component;
    let path = absolute(path)?;
    let mut result = PathBuf::new();
    let mut missing = Vec::new();
    for prefix in path.ancestors() {
        match prefix.canonicalize() {
            Ok(p) => {
                result = p;
                break;
            }
            Err(e)
                if matches!(
                    e.kind(),
                    std::io::ErrorKind::NotFound | std::io::ErrorKind::NotADirectory
                ) =>
            {
                if let Some(c) = prefix.components().next_back() {
                    missing.push(c);
                }
            }
            Err(e) => return Err(path_failure(e)),
        }
    }
    for c in missing.into_iter().rev() {
        match c {
            Component::ParentDir => {
                result.pop();
            }
            Component::Normal(n) => result.push(n),
            _ => {}
        }
    }
    Ok(result.to_string_lossy().into_owned())
}
