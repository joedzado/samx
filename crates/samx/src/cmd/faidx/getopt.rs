//! `getopt_long` work-alike for `samtools faidx` (`"ho:n:cr:fi@:"` plus the long table of
//! `faidx_core`): argument permutation, clusters, attached values, unique-prefix long options.

/// Option codes. Short options use their character; long-only options use values above 255.
pub mod code {
    pub const MARK_STRAND: u32 = 1000;
    pub const FAI_IDX: u32 = 1001;
    pub const GZI_IDX: u32 = 1002;
    pub const OUTPUT_FMT_OPTION: u32 = 1003;
    pub const WRITE_INDEX: u32 = 1004;
    pub const VERBOSITY: u32 = 1005;
    /// Disabled global options (`--input-fmt`, `--reference`, ...) return `?`.
    pub const DISABLED: u32 = '?' as u32;
}

use code::*;

/// `(name, takes_argument, code)`, in samtools' table order.
const LONG: &[(&str, bool, u32)] = &[
    ("input-fmt", true, DISABLED),
    ("input-fmt-option", true, DISABLED),
    ("output-fmt", true, DISABLED),
    ("output-fmt-option", true, OUTPUT_FMT_OPTION),
    ("reference", true, DISABLED),
    ("threads", true, '@' as u32),
    ("write-index", false, WRITE_INDEX),
    ("verbosity", true, VERBOSITY),
    ("output", true, 'o' as u32),
    ("help", false, 'h' as u32),
    ("length", true, 'n' as u32),
    ("continue", false, 'c' as u32),
    ("region-file", true, 'r' as u32),
    ("fastq", false, 'f' as u32),
    ("reverse-complement", false, 'i' as u32),
    ("mark-strand", true, MARK_STRAND),
    ("fai-idx", true, FAI_IDX),
    ("gzi-idx", true, GZI_IDX),
];

const SHORT_WITH_ARG: &str = "on@r";
const SHORT_NO_ARG: &str = "hcfi";

/// One getopt result.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Ev {
    Opt(u32, Option<String>),
    /// getopt returned `?` (unknown option, missing argument, ambiguity or a disabled option),
    /// with glibc's diagnostic if it prints one.
    Bad(Option<String>),
}

pub struct Parsed {
    pub events: Vec<Ev>,
    pub positional: Vec<String>,
}

enum Found {
    One(&'static str, bool, u32),
    Ambiguous(Vec<&'static str>),
    None,
}

fn find_long(name: &str) -> Found {
    if let Some(&(n, a, c)) = LONG.iter().find(|(n, _, _)| *n == name) {
        return Found::One(n, a, c);
    }
    let mut found: Option<(&'static str, bool, u32)> = None;
    let mut ambiguous = false;
    let mut all = Vec::new();
    for &(n, a, c) in LONG {
        if n.starts_with(name) {
            all.push(n);
            match found {
                None => found = Some((n, a, c)),
                Some((_, fa, fc)) if fa == a && fc == c => {}
                Some(_) => ambiguous = true,
            }
        }
    }
    match (found, ambiguous) {
        (_, true) => Found::Ambiguous(all),
        (Some((n, a, c)), false) => Found::One(n, a, c),
        (None, _) => Found::None,
    }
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
                Found::None => {
                    events.push(Ev::Bad(Some(format!("faidx: unrecognized option '{a}'"))));
                    break;
                }
                Found::Ambiguous(all) => {
                    let list: Vec<String> = all.iter().map(|n| format!("'--{n}'")).collect();
                    events.push(Ev::Bad(Some(format!(
                        "faidx: option '--{name}' is ambiguous; possibilities: {}",
                        list.join(" ")
                    ))));
                    break;
                }
                Found::One(full, takes_arg, c) => {
                    if c == DISABLED {
                        events.push(Ev::Bad(None));
                        break;
                    }
                    if takes_arg {
                        let v = match value {
                            Some(v) => v,
                            None if i < args.len() => {
                                i += 1;
                                args[i - 1].clone()
                            }
                            None => {
                                events.push(Ev::Bad(Some(format!(
                                    "faidx: option '--{full}' requires an argument"
                                ))));
                                break;
                            }
                        };
                        events.push(Ev::Opt(c, Some(v)));
                    } else if value.is_some() {
                        events.push(Ev::Bad(Some(format!(
                            "faidx: option '--{full}' doesn't allow an argument"
                        ))));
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
                        events.push(Ev::Bad(Some(format!(
                            "faidx: option requires an argument -- '{ch}'"
                        ))));
                        stop = true;
                        break;
                    };
                    events.push(Ev::Opt(ch as u32, Some(value)));
                } else if SHORT_NO_ARG.contains(ch) {
                    events.push(Ev::Opt(ch as u32, None));
                } else {
                    events.push(Ev::Bad(Some(format!("faidx: invalid option -- '{ch}'"))));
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

    fn is_bad(e: &Ev) -> bool {
        matches!(e, Ev::Bad(_))
    }

    #[test]
    fn clusters_and_values() {
        let r = p(&["-ci", "in.fa", "-n10", "-o", "x", "--length=5", "chr1"]);
        assert_eq!(r.positional, vec!["in.fa", "chr1"]);
        assert_eq!(
            r.events,
            vec![
                Ev::Opt('c' as u32, None),
                Ev::Opt('i' as u32, None),
                Ev::Opt('n' as u32, Some("10".into())),
                Ev::Opt('o' as u32, Some("x".into())),
                Ev::Opt('n' as u32, Some("5".into())),
            ]
        );
    }

    #[test]
    fn prefixes_and_errors() {
        let r = p(&["--thr", "2", "--mark", "no", "--re", "x"]);
        assert_eq!(r.events[0], Ev::Opt('@' as u32, Some("2".into())));
        assert_eq!(r.events[1], Ev::Opt(MARK_STRAND, Some("no".into())));
        assert!(is_bad(&r.events[2]));
        assert!(matches!(&p(&["--reference", "x"]).events[0], Ev::Bad(None)));
        assert!(is_bad(&p(&["-o"]).events[0]));
        assert!(is_bad(&p(&["--continue=1"]).events[0]));
        assert_eq!(p(&["-", "--", "-c"]).positional, vec!["-", "-c"]);
    }
}
