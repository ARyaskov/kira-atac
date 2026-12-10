//! Streaming fragment text I/O and checked record transformations.

use crate::{Error, Hardware, Result};
use flate2::bufread::MultiGzDecoder;
use std::{
    cmp::Ordering,
    fmt,
    io::{BufRead, BufReader, Read, Write},
    str::FromStr,
};

const MAX_LINE_BYTES: usize = 1024 * 1024;

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum CoordinateState {
    Unknown,
    RawAlignment,
    Tn5Adjusted,
}

impl fmt::Display for CoordinateState {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter.write_str(match self {
            Self::Unknown => "unknown",
            Self::RawAlignment => "raw-alignment",
            Self::Tn5Adjusted => "tn5-adjusted",
        })
    }
}

impl FromStr for CoordinateState {
    type Err = Error;

    fn from_str(input: &str) -> Result<Self> {
        match input {
            "unknown" => Ok(Self::Unknown),
            "raw-alignment" => Ok(Self::RawAlignment),
            "tn5-adjusted" => Ok(Self::Tn5Adjusted),
            _ => Err(Error::Invalid(format!("invalid coordinate state: {input}"))),
        }
    }
}

#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
pub enum Strand {
    Forward,
    Reverse,
}

/// One zero-based, half-open fragment row. Support counts contributing read pairs.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct Fragment {
    pub contig: String,
    pub start: u64,
    pub end: u64,
    pub barcode: String,
    pub support: u64,
    pub strand: Option<Strand>,
}

pub(crate) fn valid_identifier(value: &str) -> bool {
    !value.is_empty()
        && !value.chars().any(char::is_whitespace)
        && !value.chars().any(char::is_control)
}

impl Fragment {
    pub fn validate(&self) -> Result<()> {
        if !valid_identifier(&self.contig) || self.contig.starts_with('#') {
            return Err(Error::Invalid("invalid contig identifier".into()));
        }
        if !valid_identifier(&self.barcode) {
            return Err(Error::Invalid("invalid barcode identifier".into()));
        }
        if self.start >= self.end {
            return Err(Error::Invalid("fragment start must precede end".into()));
        }
        if self.support == 0 {
            return Err(Error::Invalid("read support must be positive".into()));
        }
        Ok(())
    }

    pub fn write_tsv(&self, mut writer: impl Write) -> Result<()> {
        self.validate()?;
        write!(
            writer,
            "{}\t{}\t{}\t{}\t{}",
            self.contig, self.start, self.end, self.barcode, self.support
        )?;
        match self.strand {
            Some(Strand::Forward) => writeln!(writer, "\t+")?,
            Some(Strand::Reverse) => writeln!(writer, "\t-")?,
            None => writeln!(writer)?,
        }
        Ok(())
    }

    pub(crate) fn cmp_key(&self, other: &Self) -> Ordering {
        (
            &self.contig,
            self.start,
            self.end,
            &self.barcode,
            self.strand,
        )
            .cmp(&(
                &other.contig,
                other.start,
                other.end,
                &other.barcode,
                other.strand,
            ))
    }
}

/// Detect gzip, including BGZF and concatenated members, by its leading bytes.
pub fn buffered_input(input: impl Read + 'static) -> Result<Box<dyn BufRead>> {
    let mut source = BufReader::new(input);
    let mut prefix = [0; 2];
    let mut amount = 0;
    while amount < prefix.len() {
        match source.read(&mut prefix[amount..]) {
            Ok(0) => break,
            Ok(count) => amount += count,
            Err(error) if error.kind() == std::io::ErrorKind::Interrupted => continue,
            Err(error) => return Err(error.into()),
        }
    }
    let replay = std::io::Cursor::new(prefix)
        .take(amount as u64)
        .chain(source);
    let raw = BufReader::new(replay);
    if amount == 2 && prefix == [0x1f, 0x8b] {
        Ok(Box::new(BufReader::new(MultiGzDecoder::new(raw))))
    } else {
        Ok(Box::new(raw))
    }
}

/// Streaming reader for five- or six-column fragments. The first error ends iteration.
pub struct FragmentReader<R> {
    input: R,
    hardware: Hardware,
    buffer: Vec<u8>,
    line: u64,
    finished: bool,
}

impl<R: BufRead> FragmentReader<R> {
    pub fn new(input: R) -> Result<Self> {
        Ok(Self {
            input,
            hardware: Hardware::detect()?,
            buffer: Vec::new(),
            line: 0,
            finished: false,
        })
    }

    pub const fn line_number(&self) -> u64 {
        self.line
    }

    fn read_line(&mut self) -> Result<bool> {
        self.buffer.clear();
        loop {
            let chunk = self.input.fill_buf()?;
            if chunk.is_empty() {
                return Ok(!self.buffer.is_empty());
            }
            let newline = self.hardware.find_byte(chunk, b'\n');
            let take = newline.map_or(chunk.len(), |index| index + 1);
            if take > MAX_LINE_BYTES - self.buffer.len() {
                return Err(Error::Invalid(format!(
                    "fragment line exceeds {MAX_LINE_BYTES} bytes"
                )));
            }
            self.buffer.extend_from_slice(&chunk[..take]);
            self.input.consume(take);
            if newline.is_some() {
                return Ok(true);
            }
        }
    }

    fn next_record(&mut self) -> Result<Option<Fragment>> {
        while self.read_line()? {
            let line = self.buffer.strip_suffix(b"\n").unwrap_or(&self.buffer);
            let line = line.strip_suffix(b"\r").unwrap_or(line);
            if line.is_empty() || line.starts_with(b"#") {
                self.line += 1;
                continue;
            }
            let record = std::str::from_utf8(line)
                .map_err(|_| Error::Invalid("expected UTF-8 fragment row".into()))
                .and_then(parse_row)?;
            self.line += 1;
            return Ok(Some(record));
        }
        Ok(None)
    }
}

impl<R: BufRead> Iterator for FragmentReader<R> {
    type Item = Result<Fragment>;

    fn next(&mut self) -> Option<Self::Item> {
        if self.finished {
            return None;
        }
        match self.next_record() {
            Ok(Some(record)) => Some(Ok(record)),
            Ok(None) => {
                self.finished = true;
                None
            }
            Err(error) => {
                self.finished = true;
                Some(Err(Error::Invalid(format!(
                    "fragment line {}: {error}",
                    self.line + 1
                ))))
            }
        }
    }
}

fn parse_row(line: &str) -> Result<Fragment> {
    fn next<'a>(columns: &mut impl Iterator<Item = &'a str>, name: &str) -> Result<&'a str> {
        columns
            .next()
            .ok_or_else(|| Error::Invalid(format!("missing {name}")))
    }

    fn number(value: &str, name: &str) -> Result<u64> {
        if !value.is_empty()
            && value.bytes().all(|byte| byte.is_ascii_digit())
            && let Ok(number) = value.parse()
        {
            return Ok(number);
        }
        Err(Error::Invalid(format!("invalid {name}: {value:?}")))
    }

    let mut columns = line.split('\t');
    let contig = next(&mut columns, "contig")?.to_owned();
    let start = number(next(&mut columns, "start")?, "start")?;
    let end = number(next(&mut columns, "end")?, "end")?;
    let barcode = next(&mut columns, "barcode")?.to_owned();
    let support = number(next(&mut columns, "read support")?, "read support")?;
    let strand = match columns.next() {
        None | Some(".") => None,
        Some("+") => Some(Strand::Forward),
        Some("-") => Some(Strand::Reverse),
        Some(other) => {
            return Err(Error::Invalid(format!(
                "invalid fragment strand: {other:?}"
            )));
        }
    };
    if columns.next().is_some() {
        return Err(Error::Invalid("expected five or six columns".into()));
    }
    let fragment = Fragment {
        contig,
        start,
        end,
        barcode,
        support,
        strand,
    };
    fragment.validate()?;
    Ok(fragment)
}

/// Coordinate sort within lexically ordered contigs, with deterministic tie-breaking.
pub fn sort(fragments: &mut [Fragment]) {
    fragments
        .sort_unstable_by(|left, right| left.cmp_key(right).then(left.support.cmp(&right.support)));
}

/// Collapse rows with identical contig, span, barcode and strand. Preserve total support.
pub fn deduplicate(mut fragments: Vec<Fragment>) -> Result<Vec<Fragment>> {
    for fragment in &fragments {
        fragment.validate()?;
    }
    sort(&mut fragments);
    let mut unique: Vec<Fragment> = Vec::new();
    for fragment in fragments {
        if let Some(previous) = unique.last_mut()
            && previous.cmp_key(&fragment).is_eq()
        {
            previous.support = previous
                .support
                .checked_add(fragment.support)
                .ok_or_else(|| Error::Invalid("fragment read support overflow".into()))?;
        } else {
            unique.push(fragment);
        }
    }
    Ok(unique)
}

#[cfg(test)]
mod tests {
    use super::*;
    use flate2::{Compression, write::GzEncoder};

    #[test]
    fn streams_concatenated_gzip_under_short_reads() {
        struct SingleByte(std::io::Cursor<Vec<u8>>);
        impl Read for SingleByte {
            fn read(&mut self, out: &mut [u8]) -> std::io::Result<usize> {
                let cap = out.len().min(1);
                self.0.read(&mut out[..cap])
            }
        }
        let mut bytes = Vec::new();
        for part in [
            b"# header\r\nchr1\t0\t2\tAA\t3\r\n".as_slice(),
            b"chr1\t3\t5\tAA\t2\t-",
        ] {
            let mut gzip = GzEncoder::new(bytes, Compression::fast());
            gzip.write_all(part).unwrap();
            bytes = gzip.finish().unwrap();
        }
        let rows =
            FragmentReader::new(buffered_input(SingleByte(std::io::Cursor::new(bytes))).unwrap())
                .unwrap()
                .collect::<Result<Vec<_>>>()
                .unwrap();
        assert_eq!(rows.len(), 2);
        assert_eq!((rows[0].start, rows[0].end, rows[0].support), (0, 2, 3));
        assert_eq!(rows[1].strand, Some(Strand::Reverse));
    }

    #[test]
    fn rejects_invalid_records_with_line_context() {
        for line in [
            "chr1\t1\t1\tAA\t1",
            "chr1\t0\t2\tAA\t0",
            "chr1\t0\t2\tAA\t1\t+\t.",
        ] {
            let data = format!("# header\n{line}\n");
            let mut rows = FragmentReader::new(data.as_bytes()).unwrap();
            assert!(
                rows.next()
                    .unwrap()
                    .unwrap_err()
                    .to_string()
                    .contains("line 2")
            );
            assert!(rows.next().is_none());
        }
    }
}
