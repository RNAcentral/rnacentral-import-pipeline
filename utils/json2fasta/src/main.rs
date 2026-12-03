use std::{
    error::Error,
    fs::File,
    io::{
        self,
        BufRead,
        BufReader,
        Read,
        Write,
    },
    path::{
        Path,
        PathBuf,
    },
};

extern crate log;

use structopt::StructOpt;

use rnc_core::{
    json_sequence::Sequence,
    nhmmer::valid_sequence,
};

#[derive(Debug, StructOpt)]
#[structopt(rename_all = "kebab-case")]
struct Opt {
    /// This will select only sequence which have known easel/infernal characters. This
    /// limits things to matching ACGUN.
    #[structopt(short, long)]
    only_valid_easel: bool,

    /// The name of the file to read from, using '-' means stdin.
    #[structopt(parse(from_os_str))]
    raw: PathBuf,

    /// The name of the file to write to, using - means stdout.
    #[structopt(parse(from_os_str))]
    output: PathBuf,
}

const OUT_CAPACITY: usize = 1 << 20;
/// Input buffer size; lines are parsed in place in it. A sweep of 8 KiB,
/// 64 KiB and 1 MiB chunks tied on the benchmark; 1 MiB holds most lines whole.
const IN_CAPACITY: usize = 1 << 20;

/// Index of the first byte that is '"', '\\' or below 0x20, eight bytes at a
/// time (b.len() when there is none), and whether any byte scanned had its
/// high bit set: false means b[..index] is ASCII, so valid UTF-8. The flag
/// may also count bytes just past the stop (harmless: it only asks for a
/// from_utf8 check). Every word scanned is also stored into `out` at the same
/// offset, so out[..index] ends up holding b[..index]; bytes of `out` past the
/// index are scratch. `out` must be at least as long as `b`.
fn find_stop(b: &[u8], out: &mut [u8]) -> (usize, bool) {
    const LO: u64 = 0x0101_0101_0101_0101;
    const HI: u64 = 0x8080_8080_8080_8080;
    let out = &mut out[..b.len()];
    let mut acc = 0u64;
    let mut i = 0;
    while i + 8 <= b.len() {
        let w = u64::from_le_bytes([
            b[i],
            b[i + 1],
            b[i + 2],
            b[i + 3],
            b[i + 4],
            b[i + 5],
            b[i + 6],
            b[i + 7],
        ]);
        out[i..i + 8].copy_from_slice(&w.to_le_bytes());
        acc |= w;
        let q = w ^ (b'"' as u64 * LO);
        let s = w ^ (b'\\' as u64 * LO);
        // Zero-byte trick for '"' and '\\', borrow test for < 0x20. Each term
        // can only misfire above a true hit (borrow propagation), so the
        // lowest set bit marks the first stop byte exactly.
        let m =
            (q.wrapping_sub(LO) & !q | s.wrapping_sub(LO) & !s | w.wrapping_sub(0x20 * LO) & !w)
                & HI;
        if m != 0 {
            return (i + (m.trailing_zeros() / 8) as usize, acc & HI != 0);
        }
        i += 8;
    }
    while i < b.len() && !matches!(b[i], b'"' | b'\\' | 0..=0x1f) {
        acc |= b[i] as u64;
        out[i] = b[i];
        i += 1;
    }
    (i, acc & HI != 0)
}

/// Copy the JSON string body starting at `s` up to its closing quote into
/// `out` at `at`; gives the rest after that quote, the body's length and
/// whether the body may hold a non-ASCII byte; None when the body holds a
/// backslash (escape) or a control character, which serde_json rejects (the
/// caller then falls back to serde for the value or its error).
fn json_str<'a>(s: &'a [u8], out: &mut [u8], at: usize) -> Option<(&'a [u8], usize, bool)> {
    let (end, high) = find_stop(s, &mut out[at..]);
    if s.get(end) != Some(&b'"') {
        return None;
    }
    Some((&s[end + 1..], end, high))
}

/// Parse a line laid out exactly as Postgres writes it:
/// `{"id" : "..", "description" : ".."|null, "sequence" : ".."}` with the
/// description optional, then only JSON whitespace, and write its FASTA
/// record (`>id[ description]\nsequence\n`) into `out` from `at`. Any other
/// line gives None and goes to serde_json, so the result never differs from
/// serde's; what it wrote into `out` is then scratch.
/// A line it accepts holds no backslash: outside the strings only fixed
/// literals and whitespace pass, and json_str stops at one. Outside the
/// strings every byte is ASCII, so the line is valid UTF-8 exactly when the
/// three fields are, and the record is valid UTF-8 exactly when the line is.
///
/// Gives the record's end in `out`, where its sequence starts, whether some
/// field may not be ASCII, and the line's length, up to and including its
/// '\n'. `buf` may run past the line. The scans stop at any control byte, so
/// nothing is read past the first '\n'. When `whole`, `buf` is one complete
/// line and may end without a '\n' (the input's last line); otherwise a line
/// that runs to the end of `buf` gives None.
///
/// `out` must hold `at + buf.len()` bytes: the record is shorter than its
/// line, and each byte of it lands at or before its line offset plus `at`.
fn fast_parse(
    buf: &[u8],
    whole: bool,
    out: &mut [u8],
    at: usize,
) -> Option<(usize, usize, bool, usize)> {
    let line = buf;
    let rest = line.strip_prefix(b"{\"id\" : \"")?;
    out[at] = b'>';
    let mut o = at + 1;
    let (rest, n, id_high) = json_str(rest, out, o)?;
    o += n;
    let rest = rest.strip_prefix(b", ")?;
    let (rest, desc_high) = match rest.strip_prefix(b"\"description\" : ") {
        Some(r) => {
            let (r, h) = if let Some(r) = r.strip_prefix(b"null") {
                (r, false)
            } else {
                out[o] = b' ';
                let (r, n, h) = json_str(r.strip_prefix(b"\"")?, out, o + 1)?;
                o += 1 + n;
                (r, h)
            };
            (r.strip_prefix(b", ")?, h)
        },
        None => (rest, false),
    };
    let rest = rest.strip_prefix(b"\"sequence\" : \"")?;
    out[o] = b'\n';
    let seq_start = o + 1;
    let (rest, n, seq_high) = json_str(rest, out, seq_start)?;
    o = seq_start + n;
    out[o] = b'\n';
    o += 1;
    let high = id_high | desc_high | seq_high;
    let rest = rest.strip_prefix(b"}")?;
    let ws = rest.iter().position(|b| !matches!(b, b' ' | b'\t' | b'\r')).unwrap_or(rest.len());
    let end = line.len() - rest.len() + ws;
    match line.get(end) {
        Some(b'\n') => Some((o, seq_start, high, end + 1)),
        None if whole => Some((o, seq_start, high, end)),
        _ => None,
    }
}

/// The error BufRead::read_line gives on a line that is not UTF-8, made by
/// read_line itself so its kind and message stay std's.
fn utf8_error(line: &[u8]) -> io::Error {
    io::BufRead::read_line(&mut &line[..], &mut String::new()).expect_err("line is not valid UTF-8")
}

/// The output buffer: records are written into `buf[..len]`, and leave in
/// one write_all once `len` reaches OUT_CAPACITY. Like BufWriter, what is
/// buffered is written (errors ignored) when it is dropped, so a run that
/// stops on an error still writes the records before it.
struct Out<W: Write> {
    buf: Vec<u8>,
    len: usize,
    w: W,
}

impl<W: Write> Out<W> {
    fn new(w: W) -> Self {
        Out {
            buf: vec![0; 2 * OUT_CAPACITY + 16],
            len: 0,
            w,
        }
    }

    /// Flush once OUT_CAPACITY is reached, then make `buf` hold at least
    /// `n` bytes past `len`.
    fn room(&mut self, n: usize) -> io::Result<()> {
        if self.len >= OUT_CAPACITY {
            self.w.write_all(&self.buf[..self.len])?;
            self.len = 0;
        }
        if self.buf.len() < self.len + n {
            self.buf.resize(self.len + n, 0);
        }
        Ok(())
    }

    fn push(&mut self, b: &[u8]) {
        if self.buf.len() < self.len + b.len() {
            self.buf.resize(self.len + b.len(), 0);
        }
        self.buf[self.len..self.len + b.len()].copy_from_slice(b);
        self.len += b.len();
    }

    fn finish(mut self) -> io::Result<()> {
        let len = std::mem::replace(&mut self.len, 0);
        self.w.write_all(&self.buf[..len])?;
        self.w.flush()
    }
}

impl<W: Write> Drop for Out<W> {
    fn drop(&mut self) {
        let _ = self.w.write_all(&self.buf[..self.len]);
    }
}

/// Write one complete `line`'s record. `line` comes first through
/// fast_parse, which writes the record into `out` past its end; it is kept
/// only if the line is valid UTF-8 and passes the easel check. A line
/// fast_parse rejects goes through serde_json. `out` must have room for
/// `line.len()` bytes past its end (Out::room).
fn emit<W: Write>(
    out: &mut Out<W>,
    cleaned: &mut String,
    only_valid_easel: bool,
    line: &[u8],
    whole: bool,
) -> Result<Option<usize>, Box<dyn Error>> {
    if let Some((end, seq_start, high, n)) = fast_parse(line, whole, &mut out.buf, out.len) {
        let record = &out.buf[out.len..end];
        // Validate as read_line would, only when a scan saw a high byte: an
        // all-ASCII line is valid UTF-8, and the record is valid exactly
        // when the line is.
        if high && std::str::from_utf8(record).is_err() {
            return Err(utf8_error(&line[..n]).into());
        }
        if !only_valid_easel
            || std::str::from_utf8(&out.buf[seq_start..end - 1]).map_or(false, valid_sequence)
        {
            out.len = end;
        }
        return Ok(Some(n));
    }
    if !whole {
        // fast_parse never reads past the first '\n', so it rejects the whole
        // line too: straight to serde.
        let nl = match line.iter().position(|&b| b == b'\n') {
            Some(nl) => nl,
            None => return Ok(None),
        };
        slow(out, cleaned, only_valid_easel, &line[..=nl])?;
        return Ok(Some(nl + 1));
    }
    slow(out, cleaned, only_valid_easel, line)?;
    Ok(Some(line.len()))
}

/// Write one complete `line`'s record through serde_json.
fn slow<W: Write>(
    out: &mut Out<W>,
    cleaned: &mut String,
    only_valid_easel: bool,
    line: &[u8],
) -> Result<(), Box<dyn Error>> {
    let buf = std::str::from_utf8(line).map_err(|_| utf8_error(line))?;
    // Undo Postgres' doubled backslashes, as buf.replace("\\\\", "\\") would,
    // into a reused String.
    let line: &str = if buf.contains('\\') {
        cleaned.clear();
        let mut last = 0;
        for (start, _) in buf.match_indices("\\\\") {
            cleaned.push_str(&buf[last..start]);
            cleaned.push('\\');
            last = start + 2;
        }
        cleaned.push_str(&buf[last..]);
        cleaned
    } else {
        buf
    };
    let seq: Sequence = serde_json::from_str(line)?;
    if !only_valid_easel || valid_sequence(seq.sequence) {
        // The bytes bio's fasta::Writer::write gives with no linewrap.
        out.push(b">");
        out.push(seq.id.as_bytes());
        if let Some(d) = seq.description.as_deref() {
            out.push(b" ");
            out.push(d.as_bytes());
        }
        out.push(b"\n");
        out.push(seq.sequence.as_bytes());
        out.push(b"\n");
    }
    Ok(())
}

fn main() -> Result<(), Box<dyn Error>> {
    let opt = Opt::from_args();
    let input: Box<dyn Read> = if opt.raw == Path::new("-") {
        Box::new(io::stdin().lock())
    } else {
        Box::new(File::open(&opt.raw)?)
    };
    let reader = BufReader::with_capacity(IN_CAPACITY, input);
    // Records are written straight into one owned buffer over the file or
    // stdout, which leaves in OUT_CAPACITY-sized writes.
    if opt.output == Path::new("-") {
        convert(reader, Out::new(io::stdout().lock()), opt.only_valid_easel)
    } else {
        let file = File::create(&opt.output)?;
        convert(reader, Out::new(file), opt.only_valid_easel)
    }
}

fn convert<R: Read, W: Write>(
    mut reader: BufReader<R>,
    mut out: Out<W>,
    easel: bool,
) -> Result<(), Box<dyn Error>> {
    let mut cleaned = String::new();
    // A line that straddles the end of the reader's buffer, completed with
    // read_until; every other line is parsed in place in the buffer.
    let mut carry: Vec<u8> = Vec::new();

    loop {
        let data = reader.fill_buf()?;
        if data.is_empty() {
            break;
        }
        // Each record is no longer than its line, so one check covers the
        // whole chunk.
        out.room(data.len() + 16)?;
        let mut pos = 0;
        while pos < data.len() {
            match emit(&mut out, &mut cleaned, easel, &data[pos..], false)? {
                Some(n) => pos += n,
                None => break,
            }
        }
        carry.extend_from_slice(&data[pos..]);
        let n = data.len();
        reader.consume(n);
        if !carry.is_empty() {
            reader.read_until(b'\n', &mut carry)?;
            out.room(carry.len() + 16)?;
            emit(&mut out, &mut cleaned, easel, &carry, true)?;
            carry.clear();
        }
    }

    out.finish()?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Join JSON lines and double the backslashes, as Postgres `COPY ... TO STDOUT` does.
    fn copy(lines: &[&str]) -> Vec<u8> {
        let mut text = lines.join("\n").replace('\\', "\\\\");
        if !lines.is_empty() {
            text.push('\n');
        }
        text.into_bytes()
    }

    fn run_with(input: &[u8], easel: bool, capacity: usize) -> Result<Vec<u8>, Box<dyn Error>> {
        let mut got = Vec::new();
        convert(BufReader::with_capacity(capacity, input), Out::new(&mut got), easel)?;
        Ok(got)
    }

    /// Checks both modes, and also with a tiny read buffer so lines straddle
    /// buffer boundaries and go through the carry path.
    fn check(input: &[u8], plain: &[u8], easel: &[u8]) {
        for capacity in [IN_CAPACITY, 7] {
            assert_eq!(
                run_with(input, false, capacity).unwrap(),
                plain,
                "plain, capacity {capacity}"
            );
            assert_eq!(
                run_with(input, true, capacity).unwrap(),
                easel,
                "easel, capacity {capacity}"
            );
        }
    }

    fn same(input: &[u8], want: &[u8]) {
        check(input, want, want)
    }

    #[test]
    fn no_description_key() {
        same(
            &copy(&[r#"{"id" : "URS0000000001_9606", "sequence" : "ACGT"}"#]),
            b">URS0000000001_9606\nACGT\n",
        );
    }

    #[test]
    fn description() {
        same(
            &copy(&[
                r#"{"id" : "URS0000000002", "description" : "Homo sapiens hsa-mir-21", "sequence" : "ACGTN"}"#,
            ]),
            b">URS0000000002 Homo sapiens hsa-mir-21\nACGTN\n",
        );
    }

    #[test]
    fn null_and_empty_description() {
        same(&copy(&[r#"{"id" : "A", "description" : null, "sequence" : "ACGT"}"#]), b">A\nACGT\n");
        same(&copy(&[r#"{"id" : "A", "description" : "", "sequence" : "ACGT"}"#]), b">A \nACGT\n");
    }

    #[test]
    fn escapes() {
        same(
            &copy(&[
                r#"{"id" : "A", "description" : "say \"hi\" c:\\dir caf\u00e9 \u0001 a\tb", "sequence" : "AC"}"#,
            ]),
            ">A say \"hi\" c:\\dir caf\u{e9} \u{1} a\tb\nAC\n".as_bytes(),
        );
        same(
            &copy(&[r#"{"id" : "A", "description" : "x\ny \/ z\\\\w", "sequence" : "AC"}"#]),
            b">A x\ny / z\\\\w\nAC\n",
        );
    }

    #[test]
    fn unicode() {
        same(
            &copy(&[r#"{"id" : "A", "description" : "\ud83e\uddec dna", "sequence" : "AC"}"#]),
            ">A \u{1F9EC} dna\nAC\n".as_bytes(),
        );
        same(
            &copy(&["{\"id\" : \"A\", \"description\" : \"\u{3b1}-globin en\u{2013}dash\", \"sequence\" : \"AC\"}"]),
            ">A \u{3b1}-globin en\u{2013}dash\nAC\n".as_bytes(),
        );
    }

    #[test]
    fn compact_and_reordered_keys() {
        same(&copy(&[r#"{"sequence":"GGCC","description":"d","id":"B"}"#]), b">B d\nGGCC\n");
    }

    #[test]
    fn easel_filter() {
        check(
            &copy(&[
                r#"{"id" : "ok", "sequence" : "ACGTN"}"#,
                r#"{"id" : "u", "sequence" : "ACGU"}"#,
                r#"{"id" : "lower", "sequence" : "acgt"}"#,
                r#"{"id" : "iupac", "sequence" : "ACGR"}"#,
                r#"{"id" : "empty", "sequence" : ""}"#,
                r#"{"id" : "ok2", "description" : "kept", "sequence" : "NNNN"}"#,
            ]),
            b">ok\nACGTN\n>u\nACGU\n>lower\nacgt\n>iupac\nACGR\n>empty\n\n>ok2 kept\nNNNN\n",
            b">ok\nACGTN\n>ok2 kept\nNNNN\n",
        );
    }

    #[test]
    fn no_trailing_newline_and_empty_input() {
        same(
            br#"{"id" : "A", "sequence" : "AC"}
{"id" : "B", "sequence" : "GT"}"#,
            b">A\nAC\n>B\nGT\n",
        );
        same(b"", b"");
    }

    #[test]
    fn long_sequence() {
        let seq = "ACGT".repeat(50_000);
        let want = format!(">L\n{seq}\n");
        same(&copy(&[&format!(r#"{{"id" : "L", "sequence" : "{seq}"}}"#)]), want.as_bytes());
    }

    #[test]
    fn bad_input_is_an_error() {
        for input in [
            copy(&[r#"{"id" : "A", "sequence" : "AC""#]),
            copy(&[r#"{"sequence" : "AC"}"#]),
            copy(&[r#"{"id" : "A"}"#]),
            copy(&[r#"{"id" : "A", "sequence" : "AC"}"#, ""]),
        ] {
            for easel in [false, true] {
                assert!(
                    run_with(&input, easel, IN_CAPACITY).is_err(),
                    "{:?}",
                    String::from_utf8_lossy(&input)
                );
            }
        }
    }
}
