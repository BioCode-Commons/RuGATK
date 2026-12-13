//! Write complete local output artifacts before replacing any destination.
use std::{
    fs::{self, File},
    io::{BufWriter, ErrorKind, Write},
    path::{Path, PathBuf},
    sync::atomic::{AtomicU64, Ordering},
};

struct Pending {
    target: PathBuf,
    temp: PathBuf,
    replaced: bool,
    backed_up: bool,
}

impl Drop for Pending {
    fn drop(&mut self) {
        // Preserve the backup if restoring an old file failed.
        if !self.backed_up {
            let _ = fs::remove_dir_all(&self.temp);
        }
    }
}

fn target_path(path: &Path) -> Result<PathBuf, String> {
    match fs::symlink_metadata(path) {
        Ok(_) => {
            let target = fs::canonicalize(path).map_err(|e| format!("{}: {e}", path.display()))?;
            if !target.is_file() {
                return Err(format!(
                    "expected a regular output file: {}",
                    path.display()
                ));
            }
            Ok(target)
        }
        Err(e) if e.kind() == ErrorKind::NotFound => {
            let name = path.file_name().ok_or("missing output file name")?;
            let parent = path
                .parent()
                .filter(|p| !p.as_os_str().is_empty())
                .unwrap_or(Path::new("."));
            Ok(fs::canonicalize(parent)
                .map_err(|e| format!("{}: {e}", parent.display()))?
                .join(name))
        }
        Err(e) => Err(format!("{}: {e}", path.display())),
    }
}

fn same_file(left: &Path, right: &Path) -> bool {
    if left == right {
        return true;
    }
    #[cfg(unix)]
    {
        use std::os::unix::fs::MetadataExt;
        if let (Ok(a), Ok(b)) = (fs::metadata(left), fs::metadata(right)) {
            return a.dev() == b.dev() && a.ino() == b.ino();
        }
    }
    false
}

pub(crate) fn write_outputs<F>(paths: &[&Path], inputs: &[PathBuf], write: F) -> Result<(), String>
where
    F: FnOnce(&mut [BufWriter<File>]) -> Result<(), String>,
{
    write_output_paths(paths, inputs, |staged| {
        let mut streams = staged
            .iter()
            .map(|path| File::options().write(true).open(path).map(BufWriter::new))
            .collect::<Result<Vec<_>, _>>()
            .map_err(|e| e.to_string())?;
        write(&mut streams)?;
        for stream in &mut streams {
            stream.flush().map_err(|e| e.to_string())?;
        }
        Ok(())
    })
}

pub(crate) fn write_output_paths<F>(
    paths: &[&Path],
    inputs: &[PathBuf],
    write: F,
) -> Result<(), String>
where
    F: FnOnce(&[PathBuf]) -> Result<(), String>,
{
    static NEXT: AtomicU64 = AtomicU64::new(0);
    let mut stages: Vec<Pending> = Vec::new();
    let mut staged_paths = Vec::new();
    for &path in paths {
        let target = target_path(path)?;
        if inputs.iter().any(|p| same_file(&target, p))
            || stages.iter().any(|s| same_file(&target, &s.target))
        {
            return Err(format!(
                "input or output paths overlap at {}",
                path.display()
            ));
        }
        let temp = loop {
            let id = NEXT.fetch_add(1, Ordering::Relaxed);
            let candidate = target.with_file_name(format!(".rugatk-{}-{id}", std::process::id()));
            match fs::create_dir(&candidate) {
                Ok(()) => break candidate,
                Err(e) if e.kind() == ErrorKind::AlreadyExists => continue,
                Err(e) => return Err(format!("{}: {e}", candidate.display())),
            }
        };
        let stage = Pending {
            target,
            temp,
            replaced: false,
            backed_up: false,
        };
        let new_path = stage.temp.join("new");
        File::create(&new_path).map_err(|e| e.to_string())?;
        if stage.target.exists() {
            File::options()
                .write(true)
                .open(&stage.target)
                .map_err(|e| e.to_string())?;
            let permissions = fs::metadata(&stage.target)
                .map_err(|e| e.to_string())?
                .permissions();
            fs::set_permissions(&new_path, permissions).map_err(|e| e.to_string())?;
        }
        staged_paths.push(new_path);
        stages.push(stage);
    }
    write(&staged_paths)?;
    let install = (|| -> std::io::Result<()> {
        for stage in &mut stages {
            if stage.target.exists() {
                fs::rename(&stage.target, stage.temp.join("old"))?;
                stage.backed_up = true;
            }
            fs::rename(stage.temp.join("new"), &stage.target)?;
            stage.replaced = true;
        }
        Ok(())
    })();
    if let Err(error) = install {
        for stage in stages.iter_mut().rev() {
            if stage.backed_up {
                if fs::rename(stage.temp.join("old"), &stage.target).is_ok() {
                    stage.backed_up = false;
                }
            } else if stage.replaced {
                let _ = fs::remove_file(&stage.target);
            }
        }
        return Err(format!("could not publish output: {error}"));
    }
    for stage in &mut stages {
        stage.backed_up = false;
    }
    Ok(())
}
