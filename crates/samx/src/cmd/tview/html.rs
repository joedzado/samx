//! The `-d H` and `-d T` back ends: samtools 1.25 `bam_tview_html.c`. The view is drawn into a
//! grid of characters with attribute bits, then printed as HTML spans or as plain text (with ANSI
//! colours when standard output is a terminal).

use std::io::{self, Write};

use super::draw::Screen;

const UNDERLINE_FLAG: u32 = 10;

#[derive(Clone, Copy)]
struct Tixel {
    ch: u8,
    attributes: u32,
}

/// `html_tview_t`'s screen.
pub struct Grid {
    pub mcol: i32,
    rows: Vec<Vec<Tixel>>,
    attributes: u32,
}

impl Grid {
    pub fn new(mcol: i32) -> Grid {
        Grid {
            mcol,
            rows: Vec::new(),
            attributes: 0,
        }
    }
}

impl Screen for Grid {
    fn mvaddch(&mut self, y: i32, x: i32, ch: u8) {
        if x >= self.mcol {
            return;
        }
        let w = self.mcol.max(0) as usize;
        while self.rows.len() as i64 <= i64::from(y) {
            self.rows.push(vec![
                Tixel {
                    ch: b' ',
                    attributes: 0
                };
                w
            ]);
        }
        let (Ok(y), Ok(x)) = (usize::try_from(y), usize::try_from(x)) else {
            return;
        };
        if let Some(t) = self.rows[y].get_mut(x) {
            t.ch = ch;
            t.attributes = self.attributes;
        }
    }

    fn mvprintw(&mut self, mcol: i32, y: i32, x: i32, s: &[u8]) {
        // vsnprintf into mcol + 2 bytes: at most mcol + 1 characters are real; the rest of the
        // loop up to the full length writes past the screen (ignored) or reads the buffer's
        // tail, which also lands past the screen.
        let n = s.len().min((mcol as i64 + 1).max(0) as usize);
        for (i, &c) in s[..n].iter().enumerate() {
            self.mvaddch(y, x + i as i32, c);
        }
    }

    fn attron(&mut self, a: u32) {
        self.attributes |= a;
    }

    fn attroff(&mut self, a: u32) {
        self.attributes &= !a;
    }

    fn clear(&mut self) {
        self.rows.clear();
        self.attributes = 0;
    }

    fn colorpair(&self, n: i32) -> u32 {
        1u32.wrapping_shl(n as u32)
    }

    fn underline(&self) -> u32 {
        1 << UNDERLINE_FLAG
    }
}

fn lowest_bit(a: u32) -> u32 {
    if a == 0 { 32 } else { a.trailing_zeros() }
}

/// `html_drawaln`'s output after `base_draw_aln`.
pub fn write_html(g: &Grid, title: &[u8], pos1: i64, out: &mut Vec<u8>) {
    let mcol = g.mcol.max(0) as usize;
    out.extend_from_slice(b"<html><head><title>");
    out.extend_from_slice(title);
    let _ = write!(out, ":{pos1}</title>");
    out.extend_from_slice(b"<style type='text/css'>\n");
    out.extend_from_slice(
        b".tviewbody { margin:5px; background-color:white;text-align:center;}\n",
    );
    out.extend_from_slice(b".tviewtitle {text-align:center;}\n");
    out.extend_from_slice(b".tviewpre { margin:5px; background-color:white;}\n");
    for (id, col) in [
        "black", "blue", "green", "yellow", "black", "green", "cyan", "yellow", "red", "blue",
    ]
    .iter()
    .enumerate()
    {
        let _ = write!(
            out,
            ".tviewc{id} {{color:{col};}}\n.tviewcu{id} {{color:{col};text-decoration:underline;}}\n"
        );
    }
    out.extend_from_slice(b"</style>");
    out.extend_from_slice(b"</head><body>");
    out.extend_from_slice(b"<div class='tviewbody'><div class='tviewtitle'>");
    out.extend_from_slice(title);
    let _ = write!(out, ":{pos1}</div>");
    out.extend_from_slice(b"<pre class='tviewpre'>");
    for (y, row) in g.rows.iter().enumerate() {
        for x in 0..mcol {
            let a = row[x].attributes;
            if x == 0 || a != row[x - 1].attributes {
                out.extend_from_slice(b"<span");
                let css = lowest_bit(a);
                if css < 32 {
                    let u = if a & (1 << UNDERLINE_FLAG) != 0 {
                        "u"
                    } else {
                        ""
                    };
                    let _ = write!(out, " class='tviewc{u}{css}'");
                }
                out.push(b'>');
            }
            match row[x].ch {
                b'<' => out.extend_from_slice(b"&lt;"),
                b'>' => out.extend_from_slice(b"&gt;"),
                b'&' => out.extend_from_slice(b"&amp;"),
                c => out.push(c),
            }
            if x + 1 == mcol || a != row[x + 1].attributes {
                out.extend_from_slice(b"</span>");
            }
        }
        if y + 1 < g.rows.len() {
            out.extend_from_slice(b"<br/>");
        }
    }
    out.extend_from_slice(b"</pre></div></body></html>");
}

/// `text_drawaln`'s output after `base_draw_aln`.
pub fn write_text(g: &Grid, is_term: bool, out: &mut Vec<u8>) {
    let mcol = g.mcol.max(0) as usize;
    for row in &g.rows {
        for t in &row[..mcol] {
            let under = t.attributes & (1 << UNDERLINE_FLAG) != 0;
            if is_term {
                let code: &[u8] = match lowest_bit(t.attributes) {
                    1 | 9 => b"\x1b[34m",
                    2 | 5 => b"\x1b[32m",
                    3 | 7 => b"\x1b[33m",
                    6 => b"\x1b[36m",
                    8 => b"\x1b[31m",
                    _ => b"",
                };
                out.extend_from_slice(code);
                if under {
                    out.extend_from_slice(b"\x1b[4m");
                }
            }
            out.push(t.ch);
            if is_term {
                out.extend_from_slice(b"\x1b[0m");
                if under {
                    out.extend_from_slice(b"\x1b[0m");
                }
            }
        }
        out.push(b'\n');
    }
}

pub fn flush(out: &[u8]) {
    let mut so = io::stdout().lock();
    let _ = so.write_all(out);
    let _ = so.flush();
}
