//! GNU `getopt_long` for `samtools index`'s option string `"bcm:Mo:@:"` and long options
//! (argument permutation, clusters, attached values, unique-prefix long options).

/// One getopt result: an option character with its value, or `?` (any error).
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Ev {
    Opt(char, Option<String>),
    Bad,
}

pub struct Parsed {
    pub events: Vec<Ev>,
    pub positional: Vec<String>,
}

/// `(name, takes_argument, value)` in samtools' table order. `?` marks the global options
/// `samtools index` disables and those it doesn't handle (both end in the usage error).
const LONG: &[(&str, bool, char)] = &[
    ("input-fmt", true, '?'),
    ("input-fmt-option", true, '?'),
    ("output-fmt", true, '?'),
    ("output-fmt-option", true, '?'),
    ("reference", true, '?'),
    ("threads", true, '@'),
    ("write-index", false, 'W'),
    ("verbosity", true, 'V'),
    ("output", true, 'o'),
    ("bai", false, 'b'),
    ("csi", false, 'c'),
    ("min-shift", true, 'm'),
];

const SHORT_WITH_ARG: &str = "mo@";
const SHORT_NO_ARG: &str = "bcM";

fn find_long(name: &str) -> Option<(bool, char)> {
    if let Some(&(_, a, c)) = LONG.iter().find(|(n, _, _)| *n == name) {
        return Some((a, c));
    }
    let mut found: Option<(bool, char)> = None;
    for &(n, a, c) in LONG {
        if n.starts_with(name) {
            match found {
                None => found = Some((a, c)),
                Some(f) if f == (a, c) => {}
                Some(_) => return None, // ambiguous
            }
        }
    }
    found
}

/// Parse `args` (without the program and subcommand names). Stops at the first error.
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
            let Some((takes_arg, c)) = find_long(name) else {
                events.push(Ev::Bad);
                break;
            };
            if takes_arg {
                let v = match value {
                    Some(v) => v,
                    None if i < args.len() => {
                        i += 1;
                        args[i - 1].clone()
                    }
                    None => {
                        events.push(Ev::Bad);
                        break;
                    }
                };
                events.push(Ev::Opt(c, Some(v)));
            } else if value.is_some() {
                events.push(Ev::Bad);
                break;
            } else {
                events.push(Ev::Opt(c, None));
            }
        } else if a.len() > 1 && a.starts_with('-') {
            let chars: Vec<char> = a[1..].chars().collect();
            let mut k = 0;
            let mut stop = false;
            while k < chars.len() {
                let ch = chars[k];
                k += 1;
                if SHORT_WITH_ARG.contains(ch) {
                    let value = if k < chars.len() {
                        let v: String = chars[k..].iter().collect();
                        k = chars.len();
                        v
                    } else if i < args.len() {
                        i += 1;
                        args[i - 1].clone()
                    } else {
                        stop = true;
                        break;
                    };
                    events.push(Ev::Opt(ch, Some(value)));
                } else if SHORT_NO_ARG.contains(ch) {
                    events.push(Ev::Opt(ch, None));
                } else {
                    stop = true;
                    break;
                }
            }
            if stop {
                events.push(Ev::Bad);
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
        let r = p(&["in.bam", "-cm20", "-@", "4", "--out=x", "--min", "5", "y"]);
        // Parsing stops at the first error (samtools prints the usage and exits).
        assert_eq!(r.positional, vec!["in.bam"]);
        assert_eq!(
            r.events,
            vec![
                Ev::Opt('c', None),
                Ev::Opt('m', Some("20".into())),
                Ev::Opt('@', Some("4".into())),
                Ev::Bad,
            ]
        );
        let r = p(&["--output", "x", "--b", "--thr=2", "-M", "a"]);
        assert_eq!(
            r.events,
            vec![
                Ev::Opt('o', Some("x".into())),
                Ev::Opt('b', None),
                Ev::Opt('@', Some("2".into())),
                Ev::Opt('M', None),
            ]
        );
        assert_eq!(p(&["-m"]).events, vec![Ev::Bad]);
        assert_eq!(p(&["-x"]).events, vec![Ev::Bad]);
        assert_eq!(p(&["--input"]).events, vec![Ev::Bad]);
    }
}
