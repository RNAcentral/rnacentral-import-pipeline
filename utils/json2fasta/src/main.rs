use std::{
    convert::TryInto,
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

    /// Write records exactly as Biopython's SeqIO "fasta" writer does (the
    /// format of the FTP FASTA files): sequence lines wrapped at this width,
    /// "\n"/"\r" in titles turned into spaces, no trailing space for an empty
    /// description, and the description alone as the title when its first
    /// word is the id. Without it a record is `>id[ description]\nsequence\n`.
    #[structopt(long)]
    wrap: Option<usize>,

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
/// Gives the record's end in `out`, where its id ends, where its sequence
/// starts, whether some field may not be ASCII, and the line's length, up to
/// and including its '\n'. `buf` may run past the line. The scans stop at any control
/// byte, so nothing is read past the first '\n'. When `whole`, `buf` is one complete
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
) -> Option<(usize, usize, usize, bool, usize)> {
    let line = buf;
    let rest = line.strip_prefix(b"{\"id\" : \"")?;
    out[at] = b'>';
    let mut o = at + 1;
    let (rest, n, id_high) = json_str(rest, out, o)?;
    o += n;
    let id_end = o;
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
        Some(b'\n') => Some((o, id_end, seq_start, high, end + 1)),
        None if whole => Some((o, id_end, seq_start, high, end)),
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
/// `opts.room_for(line.len())` bytes past its end (Out::room).
fn emit<W: Write>(
    out: &mut Out<W>,
    cleaned: &mut String,
    opts: Opts,
    line: &[u8],
    whole: bool,
) -> Result<Option<usize>, Box<dyn Error>> {
    if let Some((end, id_end, seq_start, high, n)) = fast_parse(line, whole, &mut out.buf, out.len)
    {
        let record = &out.buf[out.len..end];
        // Validate as read_line would, only when a scan saw a high byte: an
        // all-ASCII line is valid UTF-8, and the record is valid exactly
        // when the line is.
        if high && std::str::from_utf8(record).is_err() {
            return Err(utf8_error(&line[..n]).into());
        }
        if !opts.only_valid_easel
            || std::str::from_utf8(&out.buf[seq_start..end - 1]).map_or(false, valid_sequence)
        {
            out.len = match opts.wrap {
                None => end,
                Some(width) => {
                    if high && !out.buf[seq_start..end - 1].is_ascii() {
                        return Err(non_ascii(&out.buf[out.len + 1..id_end]));
                    }
                    wrap_record(&mut out.buf, out.len, id_end, seq_start, end - 1, width)
                },
            };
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
        slow(out, cleaned, opts, &line[..=nl])?;
        return Ok(Some(nl + 1));
    }
    slow(out, cleaned, opts, line)?;
    Ok(Some(line.len()))
}

/// --wrap counts bytes, so it refuses a sequence it could split mid-character.
fn non_ascii(id: &[u8]) -> Box<dyn Error> {
    format!("non-ASCII sequence for {}, cannot wrap it", String::from_utf8_lossy(id)).into()
}

/// The title Biopython's FASTA writer gives, as a range of the record's
/// header `>id[ desc]`: the description alone when its first word is the id,
/// the id alone when the description is absent or empty, else `id desc`.
/// Unlike Biopython, words split on ASCII whitespace only, and a description
/// that is only whitespace is kept rather than raising IndexError.
fn title(header: &[u8], id_end: usize) -> std::ops::Range<usize> {
    let id = &header[1..id_end];
    if id_end + 1 >= header.len() {
        return 1..id_end;
    }
    let desc = &header[id_end + 1..];
    if desc.split(u8::is_ascii_whitespace).find(|w| !w.is_empty()) == Some(id) {
        id_end + 1..header.len()
    } else {
        1..header.len()
    }
}

/// Rewrite the record `buf[at..seq_end + 1]` (`>id[ desc]\nseq\n`, the id
/// ending at `id_end`, the sequence at `seq_start..seq_end`) in place into
/// `>title\n` plus the sequence in `width`-byte lines, as Biopython writes
/// FASTA. Gives the record's new end; `buf` must have room for one extra byte
/// per line.
fn wrap_record(
    buf: &mut [u8],
    at: usize,
    id_end: usize,
    seq_start: usize,
    seq_end: usize,
    width: usize,
) -> usize {
    let t = title(&buf[at..seq_start - 1], id_end - at);
    let (t_start, t_end) = (at + t.start, at + t.end);
    // The title only ever shrinks the header; usually it is unchanged.
    buf.copy_within(t_start..t_end, at + 1);
    let dst = at + 1 + (t_end - t_start);
    buf[dst] = b'\n';
    let len = seq_end - seq_start;
    if dst + 1 < seq_start {
        buf.copy_within(seq_start..seq_end, dst + 1);
    }
    wrap_in_place(buf, dst + 1, len, width)
}

/// Break `buf[start..start + len]` into `width`-byte lines, each ending in
/// '\n', in place. Lines move right, so they are placed last first: each
/// lands at or past where it was read, beyond every line still to be read.
/// Gives the end of the last line; an empty sequence gives no line at all.
fn wrap_in_place(buf: &mut [u8], start: usize, len: usize, width: usize) -> usize {
    let lines = len.div_ceil(width);
    if width == 60 {
        // The FTP width: full lines move as one fixed-size value, which
        // compiles to vector loads and stores rather than a memmove call.
        let full = len / 60;
        if full < lines {
            let (s, d) = (start + full * 60, start + full * 61);
            buf.copy_within(s..start + len, d);
            buf[d + len - full * 60] = b'\n';
        }
        for k in (0..full).rev() {
            let (s, d) = (start + k * 60, start + k * 61);
            let line: [u8; 60] = buf[s..s + 60].try_into().unwrap();
            buf[d..d + 60].copy_from_slice(&line);
            buf[d + 60] = b'\n';
        }
        return start + len + lines;
    }
    for k in (0..lines).rev() {
        let s = start + k * width;
        let e = (s + width).min(start + len);
        let d = start + k * (width + 1);
        buf.copy_within(s..e, d);
        buf[d + (e - s)] = b'\n';
    }
    start + len + lines
}

/// Write one complete `line`'s record through serde_json.
fn slow<W: Write>(
    out: &mut Out<W>,
    cleaned: &mut String,
    opts: Opts,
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
    if opts.only_valid_easel && !valid_sequence(seq.sequence) {
        return Ok(());
    }
    // The bytes bio's fasta::Writer::write gives with no linewrap, which
    // --wrap then rewrites in place.
    let at = out.len;
    out.push(b">");
    out.push(seq.id.as_bytes());
    let id_end = out.len;
    if let Some(d) = seq.description.as_deref() {
        out.push(b" ");
        out.push(d.as_bytes());
    }
    out.push(b"\n");
    let seq_start = out.len;
    out.push(seq.sequence.as_bytes());
    out.push(b"\n");
    if let Some(width) = opts.wrap {
        if !seq.sequence.is_ascii() {
            return Err(non_ascii(seq.id.as_bytes()));
        }
        let need = at + opts.room_for(out.len - at);
        if out.buf.len() < need {
            out.buf.resize(need, 0);
        }
        out.len = wrap_record(&mut out.buf, at, id_end, seq_start, out.len - 1, width);
    }
    Ok(())
}

#[derive(Clone, Copy, Default)]
struct Opts {
    only_valid_easel: bool,
    wrap: Option<usize>,
}

impl Opts {
    /// Room `out` needs for the records of `n` bytes of input. A record is no
    /// longer than its line, except that wrapping adds a newline per `width`
    /// characters of sequence.
    fn room_for(self, n: usize) -> usize {
        n + self.wrap.map_or(0, |width| n / width) + 16
    }
}

fn main() -> Result<(), Box<dyn Error>> {
    let opt = Opt::from_args();
    if opt.wrap == Some(0) {
        return Err("--wrap must be at least 1".into());
    }
    let opts = Opts {
        only_valid_easel: opt.only_valid_easel,
        wrap: opt.wrap,
    };
    let input: Box<dyn Read> = if opt.raw == Path::new("-") {
        Box::new(io::stdin().lock())
    } else {
        Box::new(File::open(&opt.raw)?)
    };
    let reader = BufReader::with_capacity(IN_CAPACITY, input);
    // Records are written straight into one owned buffer over the file or
    // stdout, which leaves in OUT_CAPACITY-sized writes. The file is created
    // up front, so an empty input still gives an (empty) output file.
    if opt.output == Path::new("-") {
        convert(reader, Out::new(io::stdout().lock()), opts)
    } else {
        let file = File::create(&opt.output)?;
        convert(reader, Out::new(file), opts)
    }
}

fn convert<R: Read, W: Write>(
    mut reader: BufReader<R>,
    mut out: Out<W>,
    opts: Opts,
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
        // One check covers the whole chunk (see Opts::room_for).
        out.room(opts.room_for(data.len()))?;
        let mut pos = 0;
        while pos < data.len() {
            match emit(&mut out, &mut cleaned, opts, &data[pos..], false)? {
                Some(n) => pos += n,
                None => break,
            }
        }
        carry.extend_from_slice(&data[pos..]);
        let n = data.len();
        reader.consume(n);
        if !carry.is_empty() {
            reader.read_until(b'\n', &mut carry)?;
            out.room(opts.room_for(carry.len()))?;
            emit(&mut out, &mut cleaned, opts, &carry, true)?;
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

    fn run_opts(input: &[u8], opts: Opts, capacity: usize) -> Result<Vec<u8>, Box<dyn Error>> {
        let mut got = Vec::new();
        convert(BufReader::with_capacity(capacity, input), Out::new(&mut got), opts)?;
        Ok(got)
    }

    fn run_with(input: &[u8], easel: bool, capacity: usize) -> Result<Vec<u8>, Box<dyn Error>> {
        let opts = Opts {
            only_valid_easel: easel,
            wrap: None,
        };
        run_opts(input, opts, capacity)
    }

    /// --wrap 60 output, at full and tiny read buffers.
    fn wrapped(input: &[u8], easel: bool) -> String {
        let opts = Opts {
            only_valid_easel: easel,
            wrap: Some(60),
        };
        let big = run_opts(input, opts, IN_CAPACITY).unwrap();
        assert_eq!(run_opts(input, opts, 7).unwrap(), big);
        String::from_utf8(big).unwrap()
    }

    /// Each case's input line (no description key when None) and the bytes
    /// Biopython 1.85's SeqIO.write(..., "fasta") gives for that record. The
    /// line goes through both the fast path and, with the keys reordered,
    /// the serde path.
    #[test]
    fn wrap_matches_biopython() {
        let a160 = "ACGU".repeat(40);
        let cases: Vec<(&str, Option<&str>, String, String)> = vec![
            (
                "URS1",
                Some("plain"),
                a160.clone(),
                format!(">URS1 plain\n{}\n{}\n{}\n", &a160[..60], &a160[60..120], &a160[120..]),
            ),
            ("URS2", None, "A".repeat(60), format!(">URS2\n{}\n", "A".repeat(60))),
            ("URS3", Some(""), "A".repeat(61), format!(">URS3\n{}\nA\n", "A".repeat(60))),
            (
                "URS4",
                Some("URS4 already prefixed"),
                "ACGU".into(),
                ">URS4 already prefixed\nACGU\n".into(),
            ),
            ("URS6", None, "".into(), ">URS6\n".into()),
            ("URS7", Some("  URS7 leading ws"), "AC".into(), ">  URS7 leading ws\nAC\n".into()),
            (
                "URS8",
                Some("URS8x not a prefix"),
                "AC".into(),
                ">URS8 URS8x not a prefix\nAC\n".into(),
            ),
            ("URS9", Some("URS9"), "A".into(), ">URS9\nA\n".into()),
            // Not Biopython (it raises IndexError): kept as a description.
            ("W", Some("   "), "AC".into(), ">W    \nAC\n".into()),
        ];
        for (id, desc, seq, want) in cases {
            let d = desc.map_or(String::new(), |d| format!(r#""description" : "{d}", "#));
            let fast = format!(r#"{{"id" : "{id}", {d}"sequence" : "{seq}"}}"#);
            let d = desc.map_or(String::new(), |d| format!(r#","description":"{d}""#));
            let serde = format!(r#"{{"sequence":"{seq}"{d},"id":"{id}"}}"#);
            for line in [fast, serde] {
                assert_eq!(wrapped(&copy(&[&line]), false), want, "{line}");
            }
        }
    }

    #[test]
    fn wrap_other_widths() {
        let input = copy(&[
            r#"{"id" : "A", "sequence" : "ACGUACGUAC"}"#,
            r#"{"id" : "B", "description" : "", "sequence" : "ACG"}"#,
        ]);
        for (width, want) in [
            (1, ">A\nA\nC\nG\nU\nA\nC\nG\nU\nA\nC\n>B\nA\nC\nG\n"),
            (4, ">A\nACGU\nACGU\nAC\n>B\nACG\n"),
            (10, ">A\nACGUACGUAC\n>B\nACG\n"),
            (100, ">A\nACGUACGUAC\n>B\nACG\n"),
        ] {
            let opts = Opts {
                only_valid_easel: false,
                wrap: Some(width),
            };
            for capacity in [IN_CAPACITY, 7] {
                let got = run_opts(&input, opts, capacity).unwrap();
                assert_eq!(String::from_utf8(got).unwrap(), want, "width {}", width);
            }
        }
    }

    #[test]
    fn wrap_refuses_non_ascii_sequence() {
        let opts = Opts {
            only_valid_easel: false,
            wrap: Some(60),
        };
        for line in [
            r#"{"id" : "U", "sequence" : "ACé"}"#.to_string(),
            "{\"id\" : \"U\", \"sequence\" : \"AC\u{e9}\"}".to_string(),
        ] {
            assert!(run_opts(&copy(&[&line]), opts, IN_CAPACITY).is_err(), "{}", line);
        }
    }

    #[test]
    fn wrap_title_rules_on_both_paths() {
        // Escapes force the serde path; the title rules must match the fast path.
        assert_eq!(
            wrapped(
                &copy(&[r#"{"id" : "A", "description" : "A \"q\"", "sequence" : "AC"}"#]),
                false
            ),
            ">A \"q\"\nAC\n"
        );
        assert_eq!(
            wrapped(
                &copy(&[r#"{"id" : "A", "description" : "B \"q\"", "sequence" : "AC"}"#]),
                false
            ),
            ">A B \"q\"\nAC\n"
        );
    }

    #[test]
    fn wrap_with_easel_filter_and_many_records() {
        // Enough long records that wrapping outgrows the input inside one
        // read buffer, which Opts::room_for must cover.
        let long = "ACGT".repeat(5_000);
        let mut lines = Vec::new();
        let mut want = String::new();
        for i in 0..200 {
            lines.push(format!(r#"{{"id" : "L{i}", "description" : "d", "sequence" : "{long}"}}"#));
            lines.push(format!(r#"{{"id" : "R{i}", "sequence" : "ACGR"}}"#));
            want.push_str(&format!(">L{i} d\n"));
            for chunk in long.as_bytes().chunks(60) {
                want.push_str(std::str::from_utf8(chunk).unwrap());
                want.push('\n');
            }
        }
        let lines: Vec<&str> = lines.iter().map(String::as_str).collect();
        assert_eq!(wrapped(&copy(&lines), true), want);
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
