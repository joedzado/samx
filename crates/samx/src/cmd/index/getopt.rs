//! GNU `getopt_long` for `samtools index`'s option string `"bcm:Mo:@:"` and long options
//! (argument permutation, clusters, attached values, unique-prefix long options).

/// One getopt result: an option character with its value, or `?` (any error).
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Ev {
    Opt(char, Option<String>),
    Bad(String),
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

/// Parse `args` (without the program and subcommand names), `getopt_long` with `"bcm:Mo:@:"`.
/// Stops at the first error (glibc's message is printed by the caller as `index: <message>`).
pub fn parse(args: &[String]) -> Parsed {
    let table: Vec<(&str, bool, u32)> = LONG.iter().map(|&(n, a, c)| (n, a, c as u32)).collect();
    let p = crate::cmd::htsopts::getopt(args, "bcm:Mo:@:", &table);
    let events = p
        .events
        .into_iter()
        .map(|e| match e {
            crate::cmd::htsopts::Ev::Opt(c, v) => Ev::Opt(char::from_u32(c).unwrap_or('?'), v),
            crate::cmd::htsopts::Ev::Bad(m) => Ev::Bad(m),
        })
        .collect();
    Parsed {
        events,
        positional: p.positional,
    }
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
            r.events[..3],
            [
                Ev::Opt('c', None),
                Ev::Opt('m', Some("20".into())),
                Ev::Opt('@', Some("4".into())),
            ]
        );
        assert_eq!(
            r.events[3],
            Ev::Bad(
                "option '--out=x' is ambiguous; possibilities: '--output-fmt' '--output'".into()
            )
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
        assert!(matches!(p(&["-m"]).events[..], [Ev::Bad(_)]));
        assert!(matches!(p(&["-x"]).events[..], [Ev::Bad(_)]));
        assert!(matches!(p(&["--input"]).events[..], [Ev::Bad(_)]));
    }
}
