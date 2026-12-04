//! GNU `getopt_long` for the statistics commands (`flagstat`: `"@:O:"`, `idxstats`: `"@:X"`) with
//! samtools' global long options (argument permutation, clusters, attached values,
//! unique-prefix long options).

/// Long-only option codes (`SAM_OPT_*`).
pub mod code {
    pub const INPUT_FMT_OPTION: u32 = 129;
    pub const WRITE_INDEX: u32 = 134;
    pub const VERBOSITY: u32 = 135;
}

/// One command's option table.
pub struct Spec {
    /// `(name, takes_argument, code)` in samtools' table order.
    pub long: &'static [(&'static str, bool, u32)],
    pub short_with_arg: &'static str,
    pub short_no_arg: &'static str,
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

enum Long {
    Found(bool, u32),
    Ambiguous,
    Unknown,
}

fn find_long(spec: &Spec, name: &str) -> Long {
    if let Some(&(_, a, c)) = spec.long.iter().find(|(n, _, _)| *n == name) {
        return Long::Found(a, c);
    }
    let mut found: Option<(bool, u32)> = None;
    for &(n, a, c) in spec.long {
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
pub fn parse(args: &[String], spec: &Spec) -> Parsed {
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
            let (takes_arg, c) = match find_long(spec, name) {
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
                if spec.short_with_arg.contains(ch) {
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
                } else if spec.short_no_arg.contains(ch) {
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

/// `samtools flagstat`: `SAM_OPT_GLOBAL_OPTIONS('-', 0, 'O', '-', '-', '@')`; `?` marks the
/// disabled global options (they end in the usage error).
pub const FLAGSTAT: Spec = Spec {
    long: &[
        ("input-fmt", true, '?' as u32),
        ("input-fmt-option", true, code::INPUT_FMT_OPTION),
        ("output-fmt", true, 'O' as u32),
        ("output-fmt-option", true, '?' as u32),
        ("reference", true, '?' as u32),
        ("threads", true, '@' as u32),
        ("write-index", false, code::WRITE_INDEX),
        ("verbosity", true, code::VERBOSITY),
    ],
    short_with_arg: "@O",
    short_no_arg: "",
};

/// `samtools idxstats`: `SAM_OPT_GLOBAL_OPTIONS('-', 0, '-', '-', '-', '@')` and `-X`.
pub const IDXSTATS: Spec = Spec {
    long: &[
        ("input-fmt", true, '?' as u32),
        ("input-fmt-option", true, code::INPUT_FMT_OPTION),
        ("output-fmt", true, '?' as u32),
        ("output-fmt-option", true, '?' as u32),
        ("reference", true, '?' as u32),
        ("threads", true, '@' as u32),
        ("write-index", false, code::WRITE_INDEX),
        ("verbosity", true, code::VERBOSITY),
    ],
    short_with_arg: "@",
    short_no_arg: "X",
};

#[cfg(test)]
mod tests {
    use super::*;

    fn p(spec: &Spec, a: &[&str]) -> Parsed {
        parse(&a.iter().map(|s| s.to_string()).collect::<Vec<_>>(), spec)
    }

    #[test]
    fn options() {
        let r = p(
            &FLAGSTAT,
            &["in.bam", "-Ojson", "-@", "4", "--thr=2", "--out", "x"],
        );
        assert_eq!(r.positional, vec!["in.bam"]);
        assert_eq!(
            r.events,
            vec![
                Ev::Opt('O' as u32, Some("json".into())),
                Ev::Opt('@' as u32, Some("4".into())),
                Ev::Opt('@' as u32, Some("2".into())),
                Ev::Bad("option '--out' is ambiguous".into()),
            ]
        );
        assert!(matches!(p(&FLAGSTAT, &["-x"]).events[..], [Ev::Bad(_)]));
        assert!(matches!(p(&FLAGSTAT, &["-X"]).events[..], [Ev::Bad(_)]));
        assert_eq!(
            p(&IDXSTATS, &["-X", "a", "b"]).events,
            vec![Ev::Opt('X' as u32, None)]
        );
        assert_eq!(
            p(&IDXSTATS, &["--output-fmt", "sam"]).events,
            vec![Ev::Opt('?' as u32, Some("sam".into()))]
        );
    }
}
