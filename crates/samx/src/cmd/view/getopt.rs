//! A small GNU `getopt_long` work-alike (argument permutation, option clusters, attached values,
//! unique-prefix long options) producing the same option sequence samtools' `getopt_long`
//! call in `main_samview` sees.

/// Option codes. Short options use their character; long-only options use values above 255.
pub mod code {
    pub const ADD_FLAGS: u32 = 1000;
    pub const REMOVE_FLAGS: u32 = 1001;
    pub const RF: u32 = 1002;
    pub const KEEP_TAG: u32 = 1003;
    pub const NO_HEADER: u32 = 1004;
    pub const NO_PG: u32 = 1005;
    pub const REGION_FILE: u32 = 1006;
    pub const SUBSAMPLE: u32 = 1007;
    pub const SUBSAMPLE_SEED: u32 = 1008;
    pub const SAVE_COUNTS: u32 = 1009;
    pub const HELP: u32 = 1010;
    pub const REMOVE_UR: u32 = 1011;
    pub const INPUT_FMT_OPTION: u32 = 1012;
    pub const OUTPUT_FMT_OPTION: u32 = 1013;
    pub const WRITE_INDEX: u32 = 1014;
    pub const VERBOSITY: u32 = 1015;
    /// `--input-fmt` is disabled for view: getopt returns `?` without `optopt`.
    pub const DISABLED: u32 = '?' as u32;
}

use code::*;

/// `(name, takes_argument, code)`, in samtools' table order.
const LONG: &[(&str, bool, u32)] = &[
    ("input-fmt", true, DISABLED),
    ("input-fmt-option", true, INPUT_FMT_OPTION),
    ("output-fmt", true, 'O' as u32),
    ("output-fmt-option", true, OUTPUT_FMT_OPTION),
    ("reference", true, 'T' as u32),
    ("threads", true, '@' as u32),
    ("write-index", false, WRITE_INDEX),
    ("verbosity", true, VERBOSITY),
    ("add-flags", true, ADD_FLAGS),
    ("bam", false, 'b' as u32),
    ("count", false, 'c' as u32),
    ("cram", false, 'C' as u32),
    ("customised-index", false, 'X' as u32),
    ("customized-index", false, 'X' as u32),
    ("excl-flags", true, 'F' as u32),
    ("exclude-flags", true, 'F' as u32),
    ("excl-no-read-group", false, 'n' as u32),
    ("excl-no-readgroup", false, 'n' as u32),
    ("exclude-no-read-group", false, 'n' as u32),
    ("exclude-no-readgroup", false, 'n' as u32),
    ("expr", true, 'e' as u32),
    ("expression", true, 'e' as u32),
    ("fai-reference", true, 't' as u32),
    ("fast", false, '1' as u32),
    ("fetch-pairs", false, 'P' as u32),
    ("header-only", false, 'H' as u32),
    ("help", false, HELP),
    ("incl-flags", true, RF),
    ("include-flags", true, RF),
    ("rf", true, RF),
    ("keep-tag", true, KEEP_TAG),
    ("library", true, 'l' as u32),
    ("min-mapq", true, 'q' as u32),
    ("min-MQ", true, 'q' as u32),
    ("min-mq", true, 'q' as u32),
    ("min-qlen", true, 'm' as u32),
    ("no-header", false, NO_HEADER),
    ("no-PG", false, NO_PG),
    ("output", true, 'o' as u32),
    ("output-unselected", true, 'U' as u32),
    ("QNAME-file", true, 'N' as u32),
    ("qname-file", true, 'N' as u32),
    ("read-group", true, 'r' as u32),
    ("read-group-file", true, 'R' as u32),
    ("readgroup", true, 'r' as u32),
    ("readgroup-file", true, 'R' as u32),
    ("region-file", true, REGION_FILE),
    ("regions-file", true, REGION_FILE),
    ("remove-B", false, 'B' as u32),
    ("remove-flags", true, REMOVE_FLAGS),
    ("remove-tag", true, 'x' as u32),
    ("require-flags", true, 'f' as u32),
    ("save-counts", true, SAVE_COUNTS),
    ("subsample", true, SUBSAMPLE),
    ("subsample-seed", true, SUBSAMPLE_SEED),
    ("tag", true, 'd' as u32),
    ("tag-file", true, 'D' as u32),
    ("target-file", true, 'L' as u32),
    ("targets-file", true, 'L' as u32),
    ("uncompressed", false, 'u' as u32),
    ("unmap", false, 'p' as u32),
    ("unoutput", true, 'U' as u32),
    ("use-index", false, 'M' as u32),
    ("with-header", false, 'h' as u32),
    ("sanitize", true, 'z' as u32),
    ("remove-ur", false, REMOVE_UR),
];

/// Short options taking an argument (`"SbBcCt:h1Ho:O:q:f:F:G:ul:r:T:R:N:d:D:L:s:@:m:x:U:MXe:pPz:n"`).
const SHORT_WITH_ARG: &str = "tOoqfFGlrTRNdDLs@mxUez";
const SHORT_NO_ARG: &str = "SbBcCh1HuMXpPn";

/// One getopt result.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Ev {
    Opt(u32, Option<String>),
    /// getopt returned `?` for an unknown/ill-formed option. `optopt` is the short character
    /// when that was the problem (`'?'` means the user typed `-?`).
    Bad {
        optopt: Option<char>,
        /// The offending `--long` word (`argv[optind - 1]`) when no short option is to blame.
        word: Option<String>,
    },
}

pub struct Parsed {
    pub events: Vec<Ev>,
    pub positional: Vec<String>,
}

fn find_long(name: &str) -> Result<(&'static str, bool, u32), ()> {
    if let Some(&(n, a, c)) = LONG.iter().find(|(n, _, _)| *n == name) {
        return Ok((n, a, c));
    }
    let mut found: Option<(&'static str, bool, u32)> = None;
    for &(n, a, c) in LONG {
        if n.starts_with(name) {
            match found {
                None => found = Some((n, a, c)),
                Some((_, fa, fc)) if fa == a && fc == c => {}
                Some(_) => return Err(()), // ambiguous
            }
        }
    }
    found.ok_or(())
}

/// Parse `args` (without the program and subcommand names).
pub fn parse(args: &[String]) -> Parsed {
    let mut events = Vec::new();
    let mut positional = Vec::new();
    let mut i = 0;
    while i < args.len() {
        let a = &args[i];
        i += 1;
        if a == "--" {
            positional.extend(args[i..].iter().cloned());
            break;
        }
        if let Some(body) = a.strip_prefix("--") {
            let (name, value) = match body.split_once('=') {
                Some((n, v)) => (n, Some(v.to_string())),
                None => (body, None),
            };
            match find_long(name) {
                Err(()) => {
                    events.push(Ev::Bad {
                        optopt: None,
                        word: Some(a.clone()),
                    });
                    break;
                }
                Ok((_, takes_arg, c)) => {
                    if c == DISABLED {
                        events.push(Ev::Bad {
                            optopt: None,
                            word: Some(a.clone()),
                        });
                        break;
                    }
                    if takes_arg {
                        let v = match value {
                            Some(v) => Some(v),
                            None if i < args.len() => {
                                i += 1;
                                Some(args[i - 1].clone())
                            }
                            None => {
                                // Missing argument: getopt reports optopt = the option's value.
                                let ch = char::from_u32(c).filter(|ch| *ch as u32 <= 255);
                                events.push(Ev::Bad {
                                    optopt: ch,
                                    word: None,
                                });
                                break;
                            }
                        };
                        events.push(Ev::Opt(c, v));
                    } else if value.is_some() {
                        let ch = char::from_u32(c).filter(|ch| *ch as u32 <= 255);
                        events.push(Ev::Bad {
                            optopt: ch,
                            word: None,
                        });
                        break;
                    } else {
                        events.push(Ev::Opt(c, None));
                    }
                }
            }
        } else if a.len() > 1 && a.starts_with('-') {
            let chars: Vec<char> = a[1..].chars().collect();
            let mut k = 0;
            let mut stop = false;
            while k < chars.len() {
                let ch = chars[k];
                k += 1;
                if SHORT_WITH_ARG.contains(ch) {
                    let value: String = if k < chars.len() {
                        let v: String = chars[k..].iter().collect();
                        k = chars.len();
                        v
                    } else if i < args.len() {
                        i += 1;
                        args[i - 1].clone()
                    } else {
                        events.push(Ev::Bad {
                            optopt: Some(ch),
                            word: None,
                        });
                        stop = true;
                        break;
                    };
                    events.push(Ev::Opt(ch as u32, Some(value)));
                } else if SHORT_NO_ARG.contains(ch) {
                    events.push(Ev::Opt(ch as u32, None));
                } else {
                    events.push(Ev::Bad {
                        optopt: Some(ch),
                        word: None,
                    });
                    stop = true;
                    break;
                }
            }
            if stop {
                break;
            }
        } else {
            positional.push(a.clone());
        }
    }
    Parsed { events, positional }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn p(a: &[&str]) -> Parsed {
        parse(&a.iter().map(|s| s.to_string()).collect::<Vec<_>>())
    }

    #[test]
    fn clusters_and_values() {
        let r = p(&["-bh", "-q30", "in.bam", "-o", "x", "--min-mapq=5", "reg"]);
        assert_eq!(r.positional, vec!["in.bam", "reg"]);
        assert_eq!(
            r.events,
            vec![
                Ev::Opt('b' as u32, None),
                Ev::Opt('h' as u32, None),
                Ev::Opt('q' as u32, Some("30".into())),
                Ev::Opt('o' as u32, Some("x".into())),
                Ev::Opt('q' as u32, Some("5".into())),
            ]
        );
    }

    #[test]
    fn prefixes() {
        let r = p(&["--thr", "2", "--rf", "4", "--min-", "x"]);
        assert_eq!(r.events[0], Ev::Opt('@' as u32, Some("2".into())));
        assert_eq!(r.events[1], Ev::Opt(RF, Some("4".into())));
        assert!(matches!(r.events[2], Ev::Bad { optopt: None, .. }));
    }
}
