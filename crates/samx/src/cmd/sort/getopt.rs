//! GNU `getopt_long` for `samtools sort`'s option string `"l:m:nNo:O:T:@:t:MI:K:uRw:H"` and long
//! options (argument permutation, clusters, attached values, unique-prefix long options).

/// Long-only option codes (`no-PG` and `template-coordinate` use 1 and 2 as in samtools; the
/// global options use `SAM_OPT_*`).
pub mod code {
    pub const NO_PG: u32 = 1;
    pub const TEMPLATE_COORDINATE: u32 = 2;
    pub const INPUT_FMT_OPTION: u32 = 129;
    pub const OUTPUT_FMT_OPTION: u32 = 131;
    pub const REFERENCE: u32 = 132;
    pub const WRITE_INDEX: u32 = 134;
    pub const VERBOSITY: u32 = 135;
}

/// One getopt result: an option with its value, or an error (getopt's `?`) with the message
/// GNU getopt prints.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Ev {
    Opt(u32, Option<String>),
    Bad(String),
}

pub struct Parsed {
    pub events: Vec<Ev>,
    pub positional: Vec<String>,
}

/// `(name, takes_argument, code)` in samtools' table order; `?` (63) is the disabled
/// `--input-fmt`.
const LONG: &[(&str, bool, u32)] = &[
    ("input-fmt", true, '?' as u32),
    ("input-fmt-option", true, code::INPUT_FMT_OPTION),
    ("output-fmt", true, 'O' as u32),
    ("output-fmt-option", true, code::OUTPUT_FMT_OPTION),
    ("reference", true, code::REFERENCE),
    ("threads", true, '@' as u32),
    ("write-index", false, code::WRITE_INDEX),
    ("verbosity", true, code::VERBOSITY),
    ("threads", true, '@' as u32),
    ("no-PG", false, code::NO_PG),
    ("template-coordinate", false, code::TEMPLATE_COORDINATE),
];

const SHORT_WITH_ARG: &str = "lmoOT@tIKw";
const SHORT_NO_ARG: &str = "nNMuRH";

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

/// Parse `args` (without the program and subcommand names). Stops at the first error.
pub fn parse(args: &[String]) -> Parsed {
    parse_with(args, SHORT_WITH_ARG, SHORT_NO_ARG)
}

/// [`parse`] with another command's short options (`with_arg`: those taking an argument;
/// `no_arg`: the flags). The long options are the same for `sort` and `merge`.
pub fn parse_with(args: &[String], with_arg: &str, no_arg: &str) -> Parsed {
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
            let (takes_arg, c) = match find_long(name) {
                Long::Found(t, c) => (t, c),
                Long::Ambiguous => {
                    events.push(Ev::Bad(format!("option '{a}' is ambiguous")));
                    break;
                }
                Long::Unknown => {
                    events.push(Ev::Bad(format!("unrecognized option '{a}'")));
                    break;
                }
            };
            if takes_arg {
                let v = match value {
                    Some(v) => v,
                    None if i < args.len() => {
                        i += 1;
                        args[i - 1].clone()
                    }
                    None => {
                        events.push(Ev::Bad(format!("option '--{name}' requires an argument")));
                        break;
                    }
                };
                events.push(Ev::Opt(c, Some(v)));
            } else if value.is_some() {
                events.push(Ev::Bad(format!(
                    "option '--{name}' doesn't allow an argument"
                )));
                break;
            } else {
                events.push(Ev::Opt(c, None));
            }
        } else if a.len() > 1 && a.starts_with('-') {
            let chars: Vec<char> = a[1..].chars().collect();
            let mut k = 0;
            let mut bad = None;
            while k < chars.len() {
                let ch = chars[k];
                k += 1;
                if with_arg.contains(ch) {
                    let value = if k < chars.len() {
                        let v: String = chars[k..].iter().collect();
                        k = chars.len();
                        v
                    } else if i < args.len() {
                        i += 1;
                        args[i - 1].clone()
                    } else {
                        bad = Some(format!("option requires an argument -- '{ch}'"));
                        break;
                    };
                    events.push(Ev::Opt(ch as u32, Some(value)));
                } else if no_arg.contains(ch) {
                    events.push(Ev::Opt(ch as u32, None));
                } else {
                    bad = Some(format!("invalid option -- '{ch}'"));
                    break;
                }
            }
            if let Some(m) = bad {
                events.push(Ev::Bad(m));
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
    fn options() {
        let r = p(&[
            "in.bam", "-nm1M", "-@", "4", "--thr=2", "--no-PG", "--templ", "x",
        ]);
        assert_eq!(r.positional, vec!["in.bam", "x"]);
        assert_eq!(
            r.events,
            vec![
                Ev::Opt('n' as u32, None),
                Ev::Opt('m' as u32, Some("1M".into())),
                Ev::Opt('@' as u32, Some("4".into())),
                Ev::Opt('@' as u32, Some("2".into())),
                Ev::Opt(code::NO_PG, None),
                Ev::Opt(code::TEMPLATE_COORDINATE, None),
            ]
        );
        assert!(matches!(p(&["-m"]).events[..], [Ev::Bad(_)]));
        assert!(matches!(p(&["-x"]).events[..], [Ev::Bad(_)]));
        assert!(matches!(p(&["--input-fmt-o"]).events[..], [Ev::Bad(_)]));
        assert!(matches!(p(&["--in", "x"]).events[..], [Ev::Bad(_)]));
        assert_eq!(
            p(&["--input-fmt", "sam"]).events,
            vec![Ev::Opt('?' as u32, Some("sam".into()))]
        );
    }
}
