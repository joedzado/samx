//! `set_sort_order` in `bam_sort.c`: update (or add) the `@HD` line's `SO`/`GO`/`SS` tags.
//!
//! htslib keeps the first `@HD` line at the top of the header whenever it parses one, updates
//! tags in place (`sam_hrecs_vupdate`: matched on their first two characters, new ones
//! appended) and adds `@HD\tVN:1.6` plus the tags when there is no `@HD` line.

use std::io;

use crate::header::Header;

/// `SAM_FORMAT_VERSION`
const SAM_FORMAT_VERSION: &[u8] = b"1.6";

fn is_hd(line: &[u8]) -> bool {
    line.starts_with(b"@HD") && (line.len() == 3 || line[3] == b'\t')
}

/// Set `tags` (in order) on the first `@HD` line, then remove the first `remove` tags. The
/// first `@HD` line moves to the top.
pub fn update_hd(
    header: &mut Header,
    tags: &[([u8; 2], Vec<u8>)],
    remove: &[[u8; 2]],
) -> io::Result<()> {
    let text = header.text();
    let mut lines: Vec<&[u8]> = text
        .split_inclusive(|&b| b == b'\n')
        .map(|l| l.strip_suffix(b"\n").unwrap_or(l))
        .collect();
    let hd_at = lines.iter().position(|l| is_hd(l));
    let mut fields: Vec<Vec<u8>> = match hd_at {
        Some(i) => lines
            .remove(i)
            .split(|&b| b == b'\t')
            .skip(1)
            .map(<[u8]>::to_vec)
            .collect(),
        None => {
            let mut v = b"VN:".to_vec();
            v.extend_from_slice(SAM_FORMAT_VERSION);
            vec![v]
        }
    };
    let matches = |f: &[u8], k: &[u8; 2]| f.len() >= 2 && f[0] == k[0] && f[1] == k[1];
    for (k, v) in tags {
        let mut new = k.to_vec();
        new.push(b':');
        new.extend_from_slice(v);
        match fields.iter_mut().find(|f| matches(f, k)) {
            Some(f) => *f = new,
            None => fields.push(new),
        }
    }
    for k in remove {
        if let Some(i) = fields.iter().position(|f| matches(f, k)) {
            fields.remove(i);
        }
    }
    let mut out = b"@HD".to_vec();
    for f in &fields {
        out.push(b'\t');
        out.extend_from_slice(f);
    }
    out.push(b'\n');
    for l in lines {
        out.extend_from_slice(l);
        out.push(b'\n');
    }
    header.set_text(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn run(text: &str, tags: &[(&str, &str)], remove: &[&str]) -> String {
        let mut h = Header::from_text(text.as_bytes().to_vec()).unwrap();
        let tags: Vec<([u8; 2], Vec<u8>)> = tags
            .iter()
            .map(|(k, v)| ([k.as_bytes()[0], k.as_bytes()[1]], v.as_bytes().to_vec()))
            .collect();
        let remove: Vec<[u8; 2]> = remove
            .iter()
            .map(|k| [k.as_bytes()[0], k.as_bytes()[1]])
            .collect();
        update_hd(&mut h, &tags, &remove).unwrap();
        String::from_utf8(h.text().to_vec()).unwrap()
    }

    #[test]
    fn hd_updates() {
        assert_eq!(
            run("@SQ\tSN:a\tLN:5\n", &[("SO", "coordinate")], &["GO", "SS"]),
            "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:a\tLN:5\n"
        );
        assert_eq!(
            run(
                "@CO\tx\n@HD\tSS:q\tVN:1.4\tSO:queryname\tGO:query\n",
                &[("SO", "coordinate")],
                &["GO", "SS"]
            ),
            "@HD\tVN:1.4\tSO:coordinate\n@CO\tx\n"
        );
        assert_eq!(
            run("", &[("SO", "unsorted"), ("GO", "query")], &[]),
            "@HD\tVN:1.6\tSO:unsorted\tGO:query\n"
        );
    }
}
