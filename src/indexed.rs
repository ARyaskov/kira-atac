//! BGZF and BED-index publication through HTSlib executables.
use crate::{Error, Result, cache::Cache, fragment::FragmentReader};
use std::{
    fs::{self, File},
    io::{BufRead, BufWriter, Write},
    path::{Path, PathBuf},
    process::{Command, Stdio},
};

#[derive(Clone, Copy, clap::ValueEnum)]
pub enum Index {
    Tbi,
    Csi,
}

fn sidecar(path: &Path, index: Index) -> PathBuf {
    let mut s = path.as_os_str().to_owned();
    s.push(match index {
        Index::Tbi => ".tbi",
        Index::Csi => ".csi",
    });
    s.into()
}

fn publish(
    out: &Path,
    index: Index,
    write: impl FnOnce(&mut dyn Write) -> Result<()>,
) -> Result<()> {
    let parent = out
        .parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or(Path::new("."));
    if out == Path::new("-")
        || [out, &sidecar(out, Index::Tbi), &sidecar(out, Index::Csi)]
            .iter()
            .any(|p| p.symlink_metadata().is_ok())
    {
        return Err(Error::Invalid(
            "BGZF output and both index paths must be new files".into(),
        ));
    }
    let tmp = tempfile::tempdir_in(parent)?;
    let data = tmp.path().join("fragments.tsv.gz");
    let mut child = Command::new("bgzip")
        .arg("-c")
        .stdout(File::create(&data)?)
        .stdin(Stdio::piped())
        .spawn()
        .map_err(|e| Error::Invalid(format!("cannot start bgzip: {e}")))?;
    let result = {
        let mut input = BufWriter::new(child.stdin.take().unwrap());
        write(&mut input).and_then(|()| Ok(input.flush()?))
    };
    let status = child.wait()?;
    result?;
    if !status.success() {
        return Err(Error::Invalid("bgzip compression failed".into()));
    }
    let mut command = Command::new("tabix");
    command.args(["-p", "bed"]);
    if matches!(index, Index::Csi) {
        command.arg("-C");
    }
    let result = command
        .current_dir(tmp.path())
        .arg("fragments.tsv.gz")
        .output()
        .map_err(|e| Error::Invalid(format!("cannot start tabix: {e}")))?;
    if !result.status.success() {
        return Err(Error::Invalid(format!(
            "tabix failed: {}",
            String::from_utf8_lossy(&result.stderr)
        )));
    }
    let target = sidecar(out, index);
    crate::resources::check_rss()?;
    fs::hard_link(sidecar(&data, index), &target)?;
    if let Err(error) = fs::hard_link(&data, out) {
        fs::remove_file(target)?;
        return Err(error.into());
    }
    Ok(())
}

pub fn from_cache(cache: &Cache, out: &Path, index: Index) -> Result<()> {
    publish(out, index, |w| {
        let meta = cache.metadata();
        writeln!(
            w,
            "#reference={}\n#sample={}\n#library={}\n#coordinates={}",
            meta.reference, meta.sample, meta.library, meta.coordinate_state
        )?;
        if let Some(id) = cache.identity() {
            writeln!(w, "#sizes_sha256={}", id.sizes())?;
            if let Some(bases) = id.sequence() {
                writeln!(w, "#sequence_sha256={bases}")?;
            }
        }
        for f in cache.fragments() {
            f.to_owned().write_tsv(&mut *w)?;
        }
        Ok(())
    })
}

pub fn from_tsv(input: impl BufRead, out: &Path, index: Index) -> Result<()> {
    publish(out, index, |w| {
        let mut seen = std::collections::HashSet::new();
        let mut last = None;
        for line in input.lines() {
            let line = line?;
            if line.starts_with('#') && last.is_none() {
                writeln!(w, "{line}")?;
                continue;
            }
            if line.is_empty() {
                continue;
            }
            let f = FragmentReader::new(line.as_bytes())?
                .next()
                .transpose()?
                .ok_or_else(|| Error::Invalid("expected a fragment after the header".into()))?;
            if let Some((name, start)) = &last
                && name == &f.contig
            {
                if *start > f.start {
                    return Err(Error::Invalid("fragment starts are not sorted".into()));
                }
            } else if !seen.insert(f.contig.clone()) {
                return Err(Error::Invalid("non-contiguous chromosome block".into()));
            }
            last = Some((f.contig, f.start));
            writeln!(w, "{line}")?;
        }
        Ok(())
    })
}
