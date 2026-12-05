//! `samtools stats` option parsing: GNU `getopt_long` with argument permutation (the permuted
//! argv is what samtools prints as "The command line was").

/// Long-only option codes.
pub const GC_DEPTH: u32 = 1;
pub const REF_STATS: u32 = 2;
pub const REF_STATS_CHUNK: u32 = 3;
pub const INPUT_FMT_OPTION: u32 = 129;
pub const REFERENCE: u32 = 132;
pub const WRITE_INDEX: u32 = 134;
pub const VERBOSITY: u32 = 135;
/// getopt's `?`.
pub const BAD: u32 = '?' as u32;

/// `loptions` in samtools' order: name, takes an argument, code.
const LONG: &[(&str, bool, u32)] = &[
    ("input-fmt", true, BAD),
    ("input-fmt-option", true, INPUT_FMT_OPTION),
    ("output-fmt", true, BAD),
    ("output-fmt-option", true, BAD),
    ("reference", true, REFERENCE),
    ("threads", true, '@' as u32),
    ("write-index", false, WRITE_INDEX),
    ("verbosity", true, VERBOSITY),
    ("help", false, 'h' as u32),
    ("remove-dups", false, 'd' as u32),
    ("sam", false, 's' as u32),
    ("customized-index", false, 'X' as u32),
    ("ref-seq", true, 'r' as u32),
    ("coverage", true, 'c' as u32),
    ("read-length", true, 'l' as u32),
    ("insert-size", true, 'i' as u32),
    ("most-inserts", true, 'm' as u32),
    ("trim-quality", true, 'q' as u32),
    ("target-regions", true, 't' as u32),
    ("required-flag", true, 'f' as u32),
    ("filtering-flag", true, 'F' as u32),
    ("id", true, 'I' as u32),
    ("GC-depth", true, GC_DEPTH),
    ("sparse", false, 'x' as u32),
    ("split", true, 'S' as u32),
    ("split-prefix", true, 'P' as u32),
    ("remove-overlaps", false, 'p' as u32),
    ("cov-threshold", true, 'g' as u32),
    ("ref-stats", false, REF_STATS),
    ("ref-stats-chunk", true, REF_STATS_CHUNK),
];

const SHORT_ARG: &str = "rcltimqfFgISP@";
const SHORT_FLAG: &str = "?hdsXxp";

pub struct Parsed {
    /// Options in order; parsing stops at the first error (`BAD`).
    pub opts: Vec<(u32, Option<String>)>,
    /// argv after getopt's permutation, from `argv[0]` ("stats").
    pub argv: Vec<String>,
    /// Index into `argv` of the first non-option (`optind`).
    pub optind: usize,
}

enum Long {
    Found(bool, u32),
    Ambiguous,
    Unknown,
}

fn find_long(name: &str) -> Long {
    if let Some(&(_, a, c)) = LONG.iter().find(|(n, _, _)| *n == name) {
        return Long::Found(a, c);
    }
    let mut found: Option<(bool, u32)> = None;
    for &(n, a, c) in LONG {
        if n.starts_with(name) {
            match found {
                None => found = Some((a, c)),
                Some(f) if f == (a, c) => {}
                Some(_) => return Long::Ambiguous,
            }
        }
    }
    match found {
        Some((a, c)) => Long::Found(a, c),
        None => Long::Unknown,
    }
}

/// Parse `args` (after the subcommand name).
pub fn parse(args: &[String]) -> Parsed {
    let mut opts = Vec::new();
    let mut tokens: Vec<String> = Vec::new();
    let mut nonopts: Vec<String> = Vec::new();
    let mut tail: Option<Vec<String>> = None;
    let mut i = 0;
    let bad = |opts: &mut Vec<(u32, Option<String>)>, msg: String| {
        eprintln!("stats: {msg}");
        opts.push((BAD, None));
    };
    'outer: while i < args.len() {
        let a = &args[i];
        i += 1;
        if a == "--" {
            tail = Some(args[i..].to_vec());
            break;
        }
        if let Some(body) = a.strip_prefix("--") {
            tokens.push(a.clone());
            let (name, value) = match body.split_once('=') {
                Some((n, v)) => (n, Some(v.to_string())),
                None => (body, None),
            };
            match find_long(name) {
                Long::Found(true, c) => {
                    let v = match value {
                        Some(v) => v,
                        None if i < args.len() => {
                            tokens.push(args[i].clone());
                            i += 1;
                            args[i - 1].clone()
                        }
                        None => {
                            bad(&mut opts, format!("option '--{name}' requires an argument"));
                            break;
                        }
                    };
                    opts.push((c, Some(v)));
                }
                Long::Found(false, c) => {
                    if value.is_some() {
                        bad(
                            &mut opts,
                            format!("option '--{name}' doesn't allow an argument"),
                        );
                        break;
                    }
                    opts.push((c, None));
                }
                Long::Ambiguous => {
                    bad(&mut opts, format!("option '{a}' is ambiguous"));
                    break;
                }
                Long::Unknown => {
                    bad(&mut opts, format!("unrecognized option '{a}'"));
                    break;
                }
            }
        } else if a.len() > 1 && a.starts_with('-') {
            tokens.push(a.clone());
            let chars: Vec<char> = a[1..].chars().collect();
            let mut k = 0;
            while k < chars.len() {
                let ch = chars[k];
                k += 1;
                if SHORT_ARG.contains(ch) {
                    let v = if k < chars.len() {
                        chars[k..].iter().collect()
                    } else if i < args.len() {
                        tokens.push(args[i].clone());
                        i += 1;
                        args[i - 1].clone()
                    } else {
                        bad(&mut opts, format!("option requires an argument -- '{ch}'"));
                        break 'outer;
                    };
                    opts.push((ch as u32, Some(v)));
                    break;
                } else if SHORT_FLAG.contains(ch) {
                    opts.push((ch as u32, None));
                } else {
                    bad(&mut opts, format!("invalid option -- '{ch}'"));
                    break 'outer;
                }
            }
        } else {
            nonopts.push(a.clone());
        }
    }
    let mut argv = vec!["stats".to_string()];
    argv.extend(tokens);
    if let Some(t) = &tail {
        argv.push("--".to_string());
        let optind = argv.len();
        argv.extend(nonopts);
        argv.extend(t.iter().cloned());
        return Parsed { opts, argv, optind };
    }
    let optind = argv.len();
    argv.extend(nonopts);
    // Arguments after an error are left where they were (they are never printed).
    argv.extend(args[i.min(args.len())..].iter().cloned());
    Parsed { opts, argv, optind }
}

pub const USAGE: &str = "\
About: The program collects statistics from BAM files. The output can be visualized using plot-bamstats.
Usage: samtools stats [OPTIONS] file.bam
       samtools stats [OPTIONS] file.bam chr:from-to
Options:
    -c, --coverage <int>,<int>,<int>    Coverage distribution min,max,step [1,1000,1]
    -d, --remove-dups                   Exclude from statistics reads marked as duplicates
    -X, --customized-index              Use a customized index file
    -f, --required-flag  <str|int>      Required flag, 0 for unset. See also `samtools flags` [0]
    -F, --filtering-flag <str|int>      Filtering flag, 0 for unset. See also `samtools flags` [0]
        --GC-depth <float>              the size of GC-depth bins (decreasing bin size increases memory requirement) [2e4]
    -h, --help                          This help message
    -i, --insert-size <int>             Maximum insert size [8000]
    -I, --id <string>                   Include only listed read group or sample name
    -l, --read-length <int>             Include in the statistics only reads with the given read length [-1]
    -m, --most-inserts <float>          Report only the main part of inserts [0.99]
    -P, --split-prefix <str>            Path or string prefix for filepaths output by -S (default is input filename)
    -q, --trim-quality <int>            The BWA trimming parameter [0]
    -r, --ref-seq <file>                Reference sequence (required for GC-depth and mismatches-per-cycle calculation).
    -s, --sam                           Ignored (input format is auto-detected).
    -S, --split <tag>                   Also write statistics to separate files split by tagged field.
    -t, --target-regions <file>         Do stats in these regions only. Tab-delimited file chr,from,to, 1-based, inclusive.
    -x, --sparse                        Suppress outputting IS rows where there are no insertions.
    -p, --remove-overlaps               Remove overlaps of paired-end reads from coverage and base count computations.
    -g, --cov-threshold <int>           Only bases with coverage above this value will be included in the target percentage computation [0]
        --ref-stats                     Create statistics on reference data.
        --ref-stats-chunk <int>         Reference retrieval chunk size, in Mbs, for reference statistics [1].
      --input-fmt-option OPT[=VAL]
               Specify a single input file format option in the form
               of OPTION or OPTION=VALUE
      --reference FILE
               Reference sequence FASTA FILE [null]
  -@, --threads INT
               Number of additional threads to use [0]
      --verbosity INT
               Set level of verbosity

See https://www.htslib.org/doc/samtools.html#GLOBAL_COMMAND_OPTIONS
for more details.

";

#[cfg(test)]
mod tests {
    use super::*;

    fn p(a: &[&str]) -> Parsed {
        parse(&a.iter().map(|s| s.to_string()).collect::<Vec<_>>())
    }

    #[test]
    fn permutation() {
        let r = p(&["in.bam", "-c", "1,10,1", "chr1", "-dx"]);
        assert_eq!(r.argv, ["stats", "-c", "1,10,1", "-dx", "in.bam", "chr1"]);
        assert_eq!(r.optind, 4);
        let r = p(&["a", "-d", "--", "-x", "b"]);
        assert_eq!(r.argv, ["stats", "-d", "--", "a", "-x", "b"]);
        assert_eq!(r.optind, 3);
        assert_eq!(r.opts.len(), 1);
        let r = p(&["--ref-stats", "--GC=5", "--remove-o"]);
        assert_eq!(
            r.opts,
            [
                (REF_STATS, None),
                (GC_DEPTH, Some("5".into())),
                ('p' as u32, None)
            ]
        );
        assert_eq!(p(&["--ref", "x"]).opts, [(BAD, None)]);
    }
}
