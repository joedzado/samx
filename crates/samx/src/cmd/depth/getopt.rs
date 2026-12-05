//! Table-driven GNU `getopt_long` (argument permutation, short-option clusters, attached values,
//! unique-prefix long options) for `depth` and `coverage`.

/// Option codes for long-only options, as samtools numbers them (`SAM_OPT_*` for the globals).
pub mod code {
    pub const INPUT_FMT_OPTION: i32 = 129;
    pub const REFERENCE: i32 = 132;
    pub const WRITE_INDEX: i32 = 134;
    pub const VERBOSITY: i32 = 135;
    /// `SAM_OPT_VAL('-', …)`: an option the subcommand disables.
    pub const DISABLED: i32 = '?' as i32;
}

/// `(name, takes_argument, code)`.
pub type LongOpt = (&'static str, bool, i32);

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Ev {
    Opt(i32, Option<String>),
    /// getopt returned `?` (unknown option, missing argument, ambiguity).
    Bad(String),
}

pub struct Parsed {
    pub events: Vec<Ev>,
    pub positional: Vec<String>,
}

enum Long {
    Found(bool, i32),
    Ambiguous,
    Unknown,
}

fn find_long(table: &[LongOpt], name: &str) -> Long {
    if let Some(&(_, a, c)) = table.iter().find(|(n, _, _)| *n == name) {
        return Long::Found(a, c);
    }
    let mut found: Option<(bool, i32)> = None;
    for &(n, a, c) in table {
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

/// Does short option `ch` exist in `short` (getopt syntax), and does it take an argument?
fn find_short(short: &str, ch: char) -> Option<bool> {
    if ch == ':' {
        return None;
    }
    let b = short.as_bytes();
    let i = short.find(ch)?;
    Some(b.get(i + ch.len_utf8()) == Some(&b':'))
}

/// Parse `args` (without program and subcommand). Stops at the first error, which is the last
/// event.
pub fn parse(args: &[String], short: &str, long: &[LongOpt]) -> Parsed {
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
            let (takes_arg, c) = match find_long(long, name) {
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
                match find_short(short, ch) {
                    Some(true) => {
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
                        events.push(Ev::Opt(ch as i32, Some(value)));
                    }
                    Some(false) => events.push(Ev::Opt(ch as i32, None)),
                    None => {
                        bad = Some(format!("invalid option -- '{ch}'"));
                        break;
                    }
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

    const LONG: &[LongOpt] = &[
        ("min-MQ", true, 'Q' as i32),
        ("min-mq", true, 'Q' as i32),
        ("min-BQ", true, 'q' as i32),
        ("threads", true, '@' as i32),
    ];

    fn p(a: &[&str]) -> Parsed {
        parse(
            &a.iter().map(|s| s.to_string()).collect::<Vec<_>>(),
            "@:q:Q:aJ",
            LONG,
        )
    }

    #[test]
    fn options() {
        let r = p(&["x.bam", "-aaJq5", "--min-M", "3", "--thr=2", "y"]);
        assert_eq!(r.positional, vec!["x.bam", "y"]);
        assert_eq!(
            r.events,
            vec![
                Ev::Opt('a' as i32, None),
                Ev::Opt('a' as i32, None),
                Ev::Opt('J' as i32, None),
                Ev::Opt('q' as i32, Some("5".into())),
                Ev::Opt('Q' as i32, Some("3".into())),
                Ev::Opt('@' as i32, Some("2".into())),
            ]
        );
        assert!(matches!(p(&["--min"]).events[..], [Ev::Bad(_)]));
        assert!(matches!(p(&["-q"]).events[..], [Ev::Bad(_)]));
        assert!(matches!(p(&["-:"]).events[..], [Ev::Bad(_)]));
        assert_eq!(p(&["-", "--", "-a"]).positional, vec!["-", "-a"]);
    }
}
