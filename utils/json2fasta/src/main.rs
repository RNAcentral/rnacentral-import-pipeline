use std::{
    error::Error,
    path::PathBuf,
};

extern crate log;

use bio::io::fasta;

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

fn main() -> Result<(), Box<dyn Error>> {
    let opt = Opt::from_args();
    let mut reader = rnc_utils::buf_reader(&opt.raw)?;
    let output = rnc_utils::buf_writer(&opt.output)?;
    let mut writer = fasta::Writer::new(output);
    let mut buf = String::new();

    loop {
        match reader.read_line(&mut buf)? {
            0 => break,
            _ => {
                let cleaned = buf.replace("\\\\", "\\");
                let data: Sequence = serde_json::from_str(&cleaned)?;
                if !opt.only_valid_easel || valid_sequence(&data.sequence) {
                    writer.write_record(&data.into())?;
                }
                buf.clear();
            },
        }
    }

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
