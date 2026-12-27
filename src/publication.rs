//! Prepare companion outputs before publishing the main result.
use super::*;
pub(super) fn output(
    path: &Path,
    write_data: impl FnOnce(&mut dyn Write) -> Result<()>,
) -> Result<()> {
    if path == Path::new("-") {
        let mut writer = BufWriter::new(io::stdout().lock());
        write_data(&mut writer)?;
        writer.flush()?;
        return Ok(());
    }

    let parent = path
        .parent()
        .filter(|parent| !parent.as_os_str().is_empty())
        .unwrap_or(Path::new("."));
    let mut temporary = tempfile::NamedTempFile::new_in(parent)?;
    {
        let mut writer = BufWriter::new(temporary.as_file_mut());
        if path.extension().is_some_and(|extension| extension == "gz") {
            let mut gzip = GzEncoder::new(writer, Compression::default());
            write_data(&mut gzip)?;
            writer = gzip.finish()?;
        } else {
            write_data(&mut writer)?;
        }
        writer.flush()?;
    }
    kira_atac::resources::check_rss()?;
    temporary.as_file().sync_all()?;
    temporary
        .persist_noclobber(path)
        .map_err(|error| error.error)?;
    Ok(())
}

pub(super) fn write_directory(
    path: &Path,
    populate: impl FnOnce(&Path) -> Result<()>,
) -> Result<()> {
    if path.symlink_metadata().is_ok() {
        return Err(invalid(format!(
            "output directory already exists: {}",
            path.display()
        )));
    }
    let parent = path
        .parent()
        .filter(|parent| !parent.as_os_str().is_empty())
        .unwrap_or(Path::new("."));
    let stage = tempfile::tempdir_in(parent)?;
    populate(stage.path())?;
    kira_atac::resources::check_rss()?;
    fs::rename(stage.path(), path)?;
    Ok(())
}

#[derive(Default)]
pub(super) struct Batch {
    completion: Option<PathBuf>,
    stdout: Option<tempfile::TempDir>,
    pending: Vec<(tempfile::TempDir, PathBuf, PathBuf)>,
}
impl Batch {
    pub(super) fn new(completion: Option<PathBuf>) -> Self {
        Self {
            completion,
            ..Default::default()
        }
    }

    pub(super) fn stage(&mut self, dest: &Path) -> Result<PathBuf> {
        if dest == Path::new("-") {
            return Err(invalid("companion outputs require named files"));
        }
        let parent = dest
            .parent()
            .filter(|p| !p.as_os_str().is_empty())
            .unwrap_or(Path::new("."))
            .canonicalize()?;
        let name = dest
            .file_name()
            .ok_or_else(|| invalid("invalid destination"))?;
        let target = parent.join(name);
        if target.symlink_metadata().is_ok() || self.pending.iter().any(|(_, _, p)| p == &target) {
            return Err(invalid(format!(
                "output already exists or occurs twice: {}",
                dest.display()
            )));
        }
        let tmp = tempfile::tempdir_in(&parent)?;
        let path = tmp.path().join(name);
        self.pending.push((tmp, path.clone(), target));
        Ok(path)
    }
    pub(super) fn primary(&mut self, dest: &Path) -> Result<PathBuf> {
        if self.completion.is_some() && dest == Path::new("-") {
            return Err(invalid(
                "a completion manifest requires a named primary result",
            ));
        }
        if self.pending.is_empty() && self.completion.is_none() {
            return Ok(dest.to_owned());
        }
        if dest == Path::new("-") {
            let dir = tempfile::tempdir()?;
            let primary = dir.path().join("stdout");
            self.stdout = Some(dir);
            return Ok(primary);
        }
        self.stage(dest)
    }
    pub(super) fn publish(mut self) -> Result<()> {
        if let Some(dest) = self.completion.take() {
            let mut outputs = Vec::new();
            for (_, src, target) in &self.pending {
                let metadata = fs::metadata(src)?;
                let kind = if metadata.is_dir() {
                    "directory"
                } else {
                    "file"
                };
                outputs.push(serde_json::json!({"path":target.to_str().ok_or_else(||invalid("manifest paths must be UTF-8"))?,"kind":kind}));
            }
            let marker = self.stage(&dest)?;
            output(&marker, |w| {
                writeln!(
                    w,
                    "{}",
                    serde_json::json!({"schema_version":1,"status":"complete","outputs":outputs})
                )?;
                Ok(())
            })?;
        }
        kira_atac::resources::check_rss()?;
        let mut links = Vec::new();
        let mut dirs = Vec::new();
        let result = (|| -> Result<()> {
            for (_, src, dst) in &self.pending {
                if src.is_dir() {
                    fs::create_dir(dst)?;
                    dirs.push(dst);
                    for entry in fs::read_dir(src)? {
                        let entry = entry?;
                        let target = dst.join(entry.file_name());
                        fs::hard_link(entry.path(), &target)?;
                        links.push(target);
                    }
                } else {
                    fs::hard_link(src, dst)?;
                    links.push(dst.clone());
                }
            }
            if let Some(tmp) = &self.stdout {
                let mut stdout = io::stdout().lock();
                io::copy(&mut File::open(tmp.path().join("stdout"))?, &mut stdout)?;
                stdout.flush()?;
            }
            Ok(())
        })();
        if result.is_err() {
            for path in links.iter().rev() {
                fs::remove_file(path)?;
            }
            for dir in dirs.iter().rev() {
                fs::remove_dir(dir)?;
            }
        }
        result
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn stdout_is_staged_until_companion_files_are_ready() -> Result<()> {
        let tmp = tempfile::tempdir()?;
        let mut batch = Batch::default();
        batch.stage(&tmp.path().join("unwritten"))?;
        let path = batch.primary(Path::new("-"))?;
        assert_ne!(path, Path::new("-"));
        fs::write(&path, "result")?;
        assert!(batch.publish().is_err());
        assert!(!path.exists());
        Ok(())
    }
    #[test]
    fn late_conflict_rolls_back_new_outputs_only() -> Result<()> {
        let tmp = tempfile::tempdir()?;
        let mut batch = Batch::default();
        let counts = tmp.path().join("counts");
        let target = tmp.path().join("result");
        let staged = batch.stage(&counts)?;
        fs::create_dir(&staged)?;
        fs::write(staged.join("data"), "counts")?;
        fs::write(batch.primary(&target)?, "ours")?;
        fs::write(&target, "other")?;
        assert!(batch.publish().is_err());
        assert_eq!(fs::read(&target)?, b"other");
        assert!(!counts.exists());
        Ok(())
    }
}
