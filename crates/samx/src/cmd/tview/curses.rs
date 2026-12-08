//! The interactive viewer: samtools 1.25 `bam_tview_curses.c` on crossterm (which also drives
//! the Windows console).
//!
//! curses is modelled closely enough that the screen matches samtools' at every step: `stdscr`
//! and the three windows (goto, reference list, help) are character grids with per-line "touched"
//! marks; `getch`/`wgetch`/`wrefresh` copy touched lines to the virtual screen, which is then
//! sent to the terminal. Writes outside a window fail as in curses (`mvaddch` off the screen is
//! ignored, `printw` wraps), and a window that does not fit the terminal is never created, so
//! (as in samtools on a 24-line terminal) `?` shows no help there.
//!
//! Differences, all where samtools cannot be matched:
//! - `g` with a terminal too small for the goto window (13 lines, 63 columns): samtools loops
//!   forever on the missing window; samx ends with an error (KNOWN_DIFFERENCES #2).
//! - The terminal is in raw mode (crossterm has no cbreak), so ctrl-C arrives as a key: it ends
//!   the viewer, exit status 130, as curses' SIGINT handler would. Ctrl-Z does nothing.

use std::io::{self, Write};

use crossterm::event::{self, Event, KeyCode, KeyEvent, KeyEventKind, KeyModifiers};
use crossterm::style::{
    Attribute, Color, Print, SetAttribute, SetBackgroundColor, SetForegroundColor,
};
use crossterm::{QueueableCommand, cursor, terminal};

use super::draw::{
    DrawError, Screen, TV_BASE_COLOR_SPACE, TV_BASE_NUCL, TV_COLOR_BASEQ, TV_COLOR_COL,
    TV_COLOR_COLQ, TV_COLOR_MAPQ, TV_COLOR_NUCL, Tview,
};
use super::region;

const TV_MAX_GOTO: i32 = 48;
const TV_MAX_LISTREF: i32 = 6;

/// `A_UNDERLINE`; colour pairs are `n << 8` like `COLOR_PAIR(n)`.
const UNDERLINE: u32 = 1 << 17;

#[derive(Clone, Copy, PartialEq, Eq)]
struct Cell {
    ch: u8,
    attr: u32,
}

const BLANK: Cell = Cell { ch: b' ', attr: 0 };

/// A `h` x `w` grid of cells resized to `nh` x `nw`, keeping the overlap.
fn regrid(cells: &[Cell], h: i32, w: i32, nh: i32, nw: i32) -> Vec<Cell> {
    let mut out = vec![BLANK; (nh.max(0) * nw.max(0)) as usize];
    for y in 0..h.min(nh).max(0) {
        for x in 0..w.min(nw).max(0) {
            out[(y * nw + x) as usize] = cells[(y * w + x) as usize];
        }
    }
    out
}

/// A curses `WINDOW`.
struct Win {
    y0: i32,
    x0: i32,
    h: i32,
    w: i32,
    cells: Vec<Cell>,
    touched: Vec<bool>,
    cy: i32,
    cx: i32,
    attrs: u32,
}

impl Win {
    fn new(h: i32, w: i32, y0: i32, x0: i32) -> Win {
        let n = (h.max(0) * w.max(0)) as usize;
        Win {
            y0,
            x0,
            h,
            w,
            cells: vec![BLANK; n],
            touched: vec![true; h.max(0) as usize],
            cy: 0,
            cx: 0,
            attrs: 0,
        }
    }

    fn erase(&mut self) {
        self.cells.fill(BLANK);
        self.touched.fill(true);
        self.cy = 0;
        self.cx = 0;
    }

    /// `wresize`: keep the overlapping cells, blank the rest, touch every line.
    fn resize(&mut self, h: i32, w: i32) {
        if h == self.h && w == self.w {
            return;
        }
        self.cells = regrid(&self.cells, self.h, self.w, h, w);
        self.h = h;
        self.w = w;
        self.touched = vec![true; h.max(0) as usize];
        self.cy = self.cy.min(h - 1).max(0);
        self.cx = self.cx.min(w - 1).max(0);
    }

    /// ncurses' `adjust_window` during `resize_term`, from a `cur` to a `to` screen size.
    fn adjust(&mut self, cur: (i32, i32), to: (i32, i32)) {
        let (mut lines, mut cols) = (self.h, self.w);
        if self.y0 >= cur.0 {
            // Below the old screen: move up (or down) by what the screen lost (or gained).
            self.y0 += to.0 - cur.0;
        } else if lines == cur.0 && to.0 != cur.0 {
            lines = to.0;
        }
        lines = lines.min(to.0);
        cols = cols.min(to.1);
        if cols == cur.1 && to.1 != cur.1 {
            cols = to.1;
        }
        self.resize(lines, cols);
    }

    fn wmove(&mut self, y: i32, x: i32) -> bool {
        if y < 0 || x < 0 || y >= self.h || x >= self.w {
            return false;
        }
        self.cy = y;
        self.cx = x;
        true
    }

    fn put(&mut self, y: i32, x: i32, ch: u8) {
        let i = (y * self.w + x) as usize;
        self.cells[i] = Cell {
            ch,
            attr: self.attrs,
        };
        self.touched[y as usize] = true;
    }

    /// `waddch` at the cursor: control characters as `^X`, wrapping at the right edge, failing
    /// at the bottom right (no scrolling).
    fn addch(&mut self, ch: u8) -> bool {
        if ch < 0x20 || ch == 0x7f {
            return self.addch_raw(b'^') && self.addch_raw(ch ^ 0x40);
        }
        self.addch_raw(ch)
    }

    fn addch_raw(&mut self, ch: u8) -> bool {
        if self.cy >= self.h || self.cx >= self.w {
            return false;
        }
        self.put(self.cy, self.cx, ch);
        self.cx += 1;
        if self.cx >= self.w {
            if self.cy + 1 >= self.h {
                self.cx = self.w - 1;
                return false;
            }
            self.cx = 0;
            self.cy += 1;
        }
        true
    }

    fn mvaddch(&mut self, y: i32, x: i32, ch: u8) {
        if self.wmove(y, x) {
            self.addch(ch);
        }
    }

    fn mvprintw(&mut self, y: i32, x: i32, s: &[u8]) {
        if self.wmove(y, x) {
            for &c in s {
                if !self.addch(c) {
                    break;
                }
            }
        }
    }

    /// `wborder(win, '|', '|', '-', '-', '+', '+', '+', '+')`
    fn border(&mut self) {
        let a = self.attrs;
        self.attrs = 0;
        for x in 0..self.w {
            self.put(0, x, b'-');
            self.put(self.h - 1, x, b'-');
        }
        for y in 0..self.h {
            self.put(y, 0, b'|');
            self.put(y, self.w - 1, b'|');
        }
        for (y, x) in [
            (0, 0),
            (0, self.w - 1),
            (self.h - 1, 0),
            (self.h - 1, self.w - 1),
        ] {
            self.put(y, x, b'+');
        }
        self.attrs = a;
    }
}

/// `stdscr`, the three windows and the virtual screen.
pub struct Term {
    rows: i32,
    cols: i32,
    std: Win,
    wgoto: Option<Win>,
    whelp: Option<Win>,
    wlistref: Option<Win>,
    /// What the terminal should show (curses' `newscr`) and what it shows.
    phys: Vec<Cell>,
    shown: Vec<Option<Cell>>,
    cursor: (i32, i32),
    inverse: bool,
    out: io::Stdout,
}

impl Screen for Term {
    fn mvaddch(&mut self, y: i32, x: i32, ch: u8) {
        self.std.mvaddch(y, x, ch);
    }
    fn mvprintw(&mut self, _mcol: i32, y: i32, x: i32, s: &[u8]) {
        self.std.mvprintw(y, x, s);
    }
    fn attron(&mut self, a: u32) {
        // A colour pair replaces the current one, as in ncurses.
        if a & 0xff00 != 0 {
            self.std.attrs &= !0xff00;
        }
        self.std.attrs |= a;
    }
    fn attroff(&mut self, a: u32) {
        if a & 0xff00 != 0 {
            self.std.attrs &= !0xff00;
        }
        self.std.attrs &= !a;
    }
    fn clear(&mut self) {
        self.std.erase();
    }
    fn colorpair(&self, n: i32) -> u32 {
        ((n as u32) << 8) & 0xff00
    }
    fn underline(&self) -> u32 {
        UNDERLINE
    }
}

/// Terminal size as curses sees it: positive `LINES`/`COLUMNS` override the terminal's.
fn screen_size() -> io::Result<(i32, i32)> {
    let (w, h) = terminal::size()?;
    let env = |k: &str| {
        std::env::var(k)
            .ok()
            .map(|v| super::htsopts::atoi(&v))
            .filter(|&v| v > 0)
    };
    Ok((
        env("LINES").unwrap_or(i32::from(h)),
        env("COLUMNS").unwrap_or(i32::from(w)),
    ))
}

/// `newwin`: ncurses makes a window of any positive size, even one reaching past the screen
/// (it is clipped when shown, so on a 24-line terminal the help window shows its top 19 lines).
fn newwin(h: i32, w: i32, y: i32, x: i32) -> Option<Win> {
    (h > 0 && w > 0 && y >= 0 && x >= 0).then(|| Win::new(h, w, y, x))
}

/// A key as curses' `getch` with `keypad` on reports it.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Key {
    Ch(u8),
    Left,
    Right,
    Up,
    Down,
    SLeft,
    SRight,
    Backspace,
    BTab,
    Resize,
    Interrupt,
    Other,
}

fn colour(c: u8) -> Color {
    match c {
        0 => Color::Black,
        1 => Color::DarkRed,
        2 => Color::DarkGreen,
        3 => Color::DarkYellow,
        4 => Color::DarkBlue,
        5 => Color::DarkMagenta,
        6 => Color::DarkCyan,
        _ => Color::Grey,
    }
}

/// `curses_init_colors`: (foreground, background) of pairs 0-9 as curses colour numbers. Pair 0
/// is curses' default, white on black: samtools never calls `use_default_colors`, so its whole
/// screen, blank cells included, is white on black.
fn pair(n: u32, inverse: bool) -> Option<(u8, u8)> {
    const BLACK: u8 = 0;
    const RED: u8 = 1;
    const GREEN: u8 = 2;
    const YELLOW: u8 = 3;
    const BLUE: u8 = 4;
    const MAGENTA: u8 = 5;
    const CYAN: u8 = 6;
    const WHITE: u8 = 7;
    if n == 0 {
        return Some((WHITE, BLACK));
    }
    Some(if inverse {
        match n {
            1 => (WHITE, BLUE),
            2 => (BLACK, GREEN),
            3 => (BLACK, YELLOW),
            4 => (BLACK, WHITE),
            5 => (BLACK, GREEN),
            6 => (BLACK, CYAN),
            7 => (WHITE, MAGENTA),
            8 => (WHITE, RED),
            9 => (WHITE, BLUE),
            _ => return None,
        }
    } else {
        match n {
            1 => (BLUE, BLACK),
            2 => (GREEN, BLACK),
            3 => (YELLOW, BLACK),
            4 => (WHITE, BLACK),
            5 => (GREEN, BLACK),
            6 => (CYAN, BLACK),
            7 => (MAGENTA, BLACK),
            8 => (RED, BLACK),
            9 => (BLUE, BLACK),
            _ => return None,
        }
    })
}

impl Term {
    /// `curses_tv_init` after `base_tv_init`: `initscr`, the windows, colours; sets the view's
    /// size from the terminal.
    pub fn init(tv: &mut Tview) -> io::Result<Term> {
        let (rows, cols) = screen_size()?;
        terminal::enable_raw_mode()?;
        let mut out = io::stdout();
        out.queue(terminal::EnterAlternateScreen)?;
        out.queue(terminal::Clear(terminal::ClearType::All))?;
        out.flush()?;
        tv.mrow = rows;
        tv.mcol = cols;
        let n = (rows.max(0) * cols.max(0)) as usize;
        Ok(Term {
            rows,
            cols,
            std: Win::new(rows, cols, 0, 0),
            wgoto: newwin(3, TV_MAX_GOTO + 10, 10, 5),
            whelp: newwin(30, 40, 5, 5),
            wlistref: newwin(8, TV_MAX_GOTO + 10, 3, 5),
            phys: vec![BLANK; n],
            shown: vec![None; n],
            cursor: (0, 0),
            inverse: false,
            out,
        })
    }

    /// `endwin`
    pub fn end(mut self) {
        let _ = self.out.queue(SetAttribute(Attribute::Reset));
        let _ = self.out.queue(terminal::LeaveAlternateScreen);
        let _ = self.out.flush();
        let _ = terminal::disable_raw_mode();
    }

    /// Copy a window's touched lines to the virtual screen and show it (`wrefresh`).
    fn refresh_win(&mut self, which: u8) {
        let win = match which {
            0 => Some(&mut self.std),
            1 => self.wgoto.as_mut(),
            2 => self.whelp.as_mut(),
            _ => self.wlistref.as_mut(),
        };
        let Some(win) = win else { return };
        for y in 0..win.h {
            if !win.touched[y as usize] {
                continue;
            }
            win.touched[y as usize] = false;
            let py = win.y0 + y;
            if py < 0 || py >= self.rows {
                continue;
            }
            for x in 0..win.w {
                let px = win.x0 + x;
                if px < 0 || px >= self.cols {
                    continue;
                }
                self.phys[(py * self.cols + px) as usize] = win.cells[(y * win.w + x) as usize];
            }
        }
        self.cursor = (win.y0 + win.cy, win.x0 + win.cx);
        let _ = self.paint();
    }

    fn style(&mut self, a: u32) -> io::Result<()> {
        self.out.queue(SetAttribute(Attribute::Reset))?;
        if let Some((fg, bg)) = pair((a >> 8) & 0xff, self.inverse) {
            self.out.queue(SetForegroundColor(colour(fg)))?;
            self.out.queue(SetBackgroundColor(colour(bg)))?;
        }
        if a & UNDERLINE != 0 {
            self.out.queue(SetAttribute(Attribute::Underlined))?;
        }
        Ok(())
    }

    /// Send the cells that changed since the last paint.
    fn paint(&mut self) -> io::Result<()> {
        let mut cur: Option<u32> = None;
        for y in 0..self.rows {
            let mut x = 0;
            while x < self.cols {
                let i = (y * self.cols + x) as usize;
                let c = self.phys[i];
                if self.shown[i] == Some(c) {
                    x += 1;
                    continue;
                }
                self.out.queue(cursor::MoveTo(x as u16, y as u16))?;
                let mut run = String::new();
                let a = c.attr;
                while x < self.cols {
                    let i = (y * self.cols + x) as usize;
                    let c = self.phys[i];
                    if c.attr != a || self.shown[i] == Some(c) {
                        break;
                    }
                    run.push(if c.ch.is_ascii() { c.ch as char } else { '?' });
                    self.shown[i] = Some(c);
                    x += 1;
                }
                if cur != Some(a) {
                    self.style(a)?;
                    cur = Some(a);
                }
                self.out.queue(Print(run))?;
            }
        }
        self.out.queue(SetAttribute(Attribute::Reset))?;
        let (cy, cx) = self.cursor;
        let (cx, cy) = (cx.min(self.cols - 1).max(0), cy.min(self.rows - 1).max(0));
        self.out.queue(cursor::MoveTo(cx as u16, cy as u16))?;
        self.out.flush()
    }

    /// Repaint everything (colour pairs changed).
    fn repaint_all(&mut self) {
        self.shown.fill(None);
        let _ = self.paint();
    }

    fn read_key(&mut self) -> Key {
        loop {
            let ev = match event::read() {
                Ok(e) => e,
                Err(_) => return Key::Interrupt,
            };
            match ev {
                Event::Resize(..) => {
                    let Ok((rows, cols)) = screen_size() else {
                        continue;
                    };
                    if (rows, cols) == (self.rows, self.cols) {
                        continue;
                    }
                    self.resize_term(rows, cols);
                    return Key::Resize;
                }
                Event::Key(k) => {
                    if k.kind == KeyEventKind::Release {
                        continue;
                    }
                    return map_key(k);
                }
                _ => continue,
            }
        }
    }

    /// `getch()`: refresh `stdscr`, then read a key.
    fn getch(&mut self) -> Key {
        self.refresh_win(0);
        self.read_key()
    }

    /// `wgetch(win)`
    fn wgetch(&mut self, which: u8) -> Option<Key> {
        let present = match which {
            1 => self.wgoto.is_some(),
            2 => self.whelp.is_some(),
            _ => self.wlistref.is_some(),
        };
        if !present {
            return None; // ERR
        }
        self.refresh_win(which);
        Some(self.read_key())
    }

    /// ncurses' `resize_term` on a size change (seen by `wgetch`): grow the lines, then the
    /// columns, then shrink, adjusting every window (and the screen image, which keeps its
    /// contents) at each step; the whole screen is repainted on the next refresh.
    fn resize_term(&mut self, to_rows: i32, to_cols: i32) {
        let mut cur = (self.rows, self.cols);
        let step = |t: &mut Term, cur: (i32, i32), to: (i32, i32)| {
            t.std.adjust(cur, to);
            for w in [&mut t.wgoto, &mut t.whelp, &mut t.wlistref]
                .into_iter()
                .flatten()
            {
                w.adjust(cur, to);
            }
            t.phys = regrid(&t.phys, cur.0, cur.1, to.0, to.1);
            t.rows = to.0;
            t.cols = to.1;
        };
        if to_rows > cur.0 {
            step(self, cur, (to_rows, cur.1));
            cur.0 = to_rows;
        }
        if to_cols > cur.1 {
            step(self, cur, (cur.0, to_cols));
            cur.1 = to_cols;
        }
        if to_rows < cur.0 || to_cols < cur.1 {
            step(self, cur, (to_rows, to_cols));
        }
        self.shown = vec![None; (self.rows * self.cols).max(0) as usize];
        let _ = self.out.queue(terminal::Clear(terminal::ClearType::All));
    }

    /// `curses_loop` after the first draw.
    pub fn run(&mut self, tv: &mut Tview, tid0: i32, pos0: i64) -> Result<(), DrawError> {
        let (mut tid, mut pos) = (tid0, pos0);
        tv.draw_aln(self, tid, pos)?;
        loop {
            let c = self.getch();
            match c {
                Key::Ch(b'?') => self.win_help(),
                Key::Ch(b'\x1b') | Key::Ch(b'q') => return Ok(()),
                Key::Interrupt => {
                    let t = std::mem::replace(self, Term::dead());
                    t.end();
                    std::process::exit(130);
                }
                Key::Ch(b'/') | Key::Ch(b'g') => self.win_goto(tv, &mut tid, &mut pos),
                Key::Ch(b'm') => tv.color_for = TV_COLOR_MAPQ,
                Key::Ch(b'b') => tv.color_for = TV_COLOR_BASEQ,
                Key::Ch(b'n') => tv.color_for = TV_COLOR_NUCL,
                Key::Ch(b'c') => tv.color_for = TV_COLOR_COL,
                Key::Ch(b'z') => tv.color_for = TV_COLOR_COLQ,
                Key::Ch(b'v') => {
                    tv.inverse = !tv.inverse;
                    self.inverse = tv.inverse;
                    self.repaint_all();
                }
                Key::Ch(b's') => tv.no_skip = !tv.no_skip,
                Key::Ch(b'r') => tv.show_name = !tv.show_name,
                Key::Left | Key::Ch(b'h') => pos -= 1,
                Key::Right | Key::Ch(b'l') => pos += 1,
                Key::SLeft | Key::Ch(b'H') => pos -= 20,
                Key::SRight | Key::Ch(b'L') => pos += 20,
                Key::Ch(b'.') => tv.is_dot = !tv.is_dot,
                Key::Ch(b'N') => tv.base_for = TV_BASE_NUCL,
                Key::Ch(b'C') => tv.base_for = TV_BASE_COLOR_SPACE,
                Key::Ch(b'i') => tv.ins = !tv.ins,
                Key::Ch(b'\x08') => pos -= 1000,
                Key::Ch(b'\x0c') => pos += 1000,
                Key::Ch(b' ') => pos += i64::from(tv.mcol),
                Key::Up | Key::Ch(b'j') => tv.row_shift -= 1,
                Key::Ch(b'J') => tv.row_shift -= 20,
                Key::Down | Key::Ch(b'k') => tv.row_shift += 1,
                Key::Ch(b'K') => tv.row_shift += 20,
                Key::Backspace | Key::Ch(b'\x7f') => pos -= i64::from(tv.mcol),
                Key::Resize => {
                    tv.mrow = self.std.h;
                    tv.mcol = self.std.w;
                }
                _ => continue,
            }
            if pos < 0 {
                pos = 0;
            }
            if tv.row_shift < 0 {
                tv.row_shift = 0;
            }
            tv.draw_aln(self, tid, pos)?;
        }
    }

    /// A placeholder left behind when the real terminal is handed to [`Term::end`].
    fn dead() -> Term {
        Term {
            rows: 0,
            cols: 0,
            std: Win::new(0, 0, 0, 0),
            wgoto: None,
            whelp: None,
            wlistref: None,
            phys: Vec::new(),
            shown: Vec::new(),
            cursor: (0, 0),
            inverse: false,
            out: io::stdout(),
        }
    }

    /// `tv_win_help`
    fn win_help(&mut self) {
        let Some(win) = self.whelp.as_mut() else {
            return; // every call on the missing window fails; wgetch returns ERR at once
        };
        win.border();
        let lines: &[(i32, &str)] = &[
            (1, "        -=-    Help    -=- "),
            (3, "?          This window"),
            (4, "Arrows     Small scroll movement"),
            (5, "h,j,k,l    Small scroll movement"),
            (6, "H,J,K,L    Large scroll movement"),
            (7, "ctrl-H     Scroll 1k left"),
            (8, "ctrl-L     Scroll 1k right"),
            (9, "space      Scroll one screen"),
            (10, "backspace  Scroll back one screen"),
            (11, "g          Go to specific location"),
            (12, "m          Color for mapping qual"),
            (13, "n          Color for nucleotide"),
            (14, "b          Color for base quality"),
            (15, "c          Color for cs color"),
            (16, "z          Color for cs qual"),
            (17, ".          Toggle on/off dot view"),
            (18, "s          Toggle on/off ref skip"),
            (19, "r          Toggle on/off rd name"),
            (20, "N          Turn on nt view"),
            (21, "C          Turn on cs view"),
            (22, "i          Toggle on/off ins"),
            (23, "v          Inverse video"),
            (24, "q          Exit"),
            (26, "Underline:      Secondary or orphan"),
            (27, "Blue:    0-9    Green: 10-19"),
            (28, "Yellow: 20-29   White: >=30"),
        ];
        for &(r, s) in lines {
            win.mvprintw(r, 2, s.as_bytes());
        }
        self.refresh_win(2);
        if let Some(Key::Interrupt) = self.wgetch(2) {
            let t = std::mem::replace(self, Term::dead());
            t.end();
            std::process::exit(130);
        }
    }

    /// `tv_win_goto_get_completions`
    fn completions(tv: &Tview, s: &[u8], matches: &mut Vec<usize>) -> usize {
        let refs = tv.header.parsed().reference_sequences();
        let mut new_str: &[u8] = s;
        for (i, &c) in s.iter().enumerate().take(TV_MAX_GOTO as usize) {
            if c == b':' {
                new_str = &s[..i];
                break;
            }
        }
        if new_str.len() > TV_MAX_GOTO as usize {
            new_str = &new_str[..TV_MAX_GOTO as usize];
        }
        let is_different = new_str.len() != s.len();
        matches.clear();
        for (i, (name, _)) in refs.iter().enumerate() {
            let name: &[u8] = name.as_ref();
            if name.starts_with(new_str) {
                if is_different && name.len() == new_str.len() {
                    matches.clear();
                    matches.push(i);
                    return 1;
                } else if !is_different {
                    matches.push(i);
                }
            }
        }
        if is_different { 0 } else { matches.len() }
    }

    /// `tv_win_listref`
    fn listref(&mut self, tv: &Tview, matches: &[usize], num: usize, tab_index: i32, upper: i32) {
        let Some(win) = self.wlistref.as_mut() else {
            return;
        };
        win.erase();
        win.border();
        if num == 0 {
            win.mvprintw(3, 18, b"No references found.");
        }
        let refs = tv.header.parsed().reference_sequences();
        let offset = if upper < TV_MAX_LISTREF {
            0
        } else {
            upper - TV_MAX_LISTREF
        };
        let max = (num as i32).min(TV_MAX_LISTREF);
        for i in 0..max {
            let Some(&idx) = matches.get((i + offset) as usize) else {
                continue;
            };
            let Some((name, r)) = refs.get_index(idx) else {
                continue;
            };
            if tab_index == i + offset {
                win.mvprintw(i + 1, 1, b">");
            }
            let mut s = name.to_vec();
            s.extend_from_slice(format!("  length: {}", r.length().get() as u32 as i32).as_bytes());
            s.truncate((TV_MAX_GOTO - 1) as usize);
            win.mvprintw(i + 1, 2, &s);
        }
        if upper < num as i32 {
            win.mvprintw(TV_MAX_LISTREF - 1, TV_MAX_GOTO + 8, b"|");
            win.mvprintw(TV_MAX_LISTREF, TV_MAX_GOTO + 8, b"v");
        }
        if offset > 0 {
            win.mvprintw(1, TV_MAX_GOTO + 8, b"^");
            win.mvprintw(2, TV_MAX_GOTO + 8, b"|");
        }
        self.refresh_win(3);
    }

    /// `tv_win_goto`
    fn win_goto(&mut self, tv: &Tview, tid: &mut i32, pos: &mut i64) {
        let names = region::Names::new(&tv.header);
        let refs = tv.header.parsed().reference_sequences();
        let mut s: Vec<u8> = Vec::new();
        let mut matches: Vec<usize> = Vec::new();
        let (mut tab_index, mut upper) = (0i32, TV_MAX_LISTREF);
        let mut is_tabbing = false;
        if let Some(w) = self.wgoto.as_mut() {
            w.erase();
            w.border();
        }
        if let Some((name, _)) = usize::try_from(*tid).ok().and_then(|t| refs.get_index(t)) {
            s = name.to_vec();
            s.extend_from_slice(format!(":{}", tv.left_pos + 1).as_bytes());
            s.truncate(TV_MAX_GOTO as usize);
        }
        if let Some(w) = self.wgoto.as_mut() {
            let mut t = b"Goto: ".to_vec();
            t.extend_from_slice(&s);
            w.mvprintw(1, 2, &t);
        }
        let mut num = Self::completions(tv, &s, &mut matches);
        self.listref(tv, &matches, num, tab_index, upper);
        loop {
            let mut invalid = false;
            let Some(c) = self.wgetch(1) else { return };
            self.refresh_win(1);
            let tabbing = matches!(c, Key::Ch(9) | Key::Up | Key::Down | Key::BTab);
            match c {
                Key::Backspace | Key::Ch(0x08) | Key::Ch(0x7f) => {
                    s.pop();
                }
                Key::Ch(b'\n') | Key::Ch(b'\r') => {
                    if s.first() == Some(&b'=') {
                        let txt = String::from_utf8_lossy(&s[1..]).into_owned();
                        let beg = strtoll_prefix(&txt).wrapping_sub(1);
                        if beg > 0 {
                            *pos = beg;
                            return;
                        }
                    } else if let Some((t, b, _)) = region::parse_region(&s, &names)
                        && t >= 0
                    {
                        *tid = t;
                        *pos = b;
                        return;
                    }
                    invalid = true;
                }
                _ if tabbing => {
                    if is_tabbing {
                        if matches!(c, Key::Up | Key::BTab) {
                            tab_index -= 1;
                        } else {
                            tab_index += 1;
                        }
                        if tab_index >= num as i32 {
                            tab_index = 0;
                            upper = TV_MAX_LISTREF;
                        } else if tab_index < 0 {
                            tab_index = if num == 0 { 0 } else { num as i32 - 1 };
                            upper = if num == 0 {
                                TV_MAX_LISTREF
                            } else {
                                num as i32 - 1
                            };
                        }
                        if num > 0 {
                            if tab_index >= upper {
                                upper += 1;
                            }
                            if tab_index < upper - TV_MAX_LISTREF {
                                upper -= 1;
                            }
                        }
                    } else {
                        is_tabbing = true;
                    }
                    if num > 0
                        && let Some((name, _)) = matches
                            .get(tab_index as usize)
                            .and_then(|&m| refs.get_index(m))
                    {
                        s = name.to_vec();
                        s.push(b':');
                        s.truncate(TV_MAX_GOTO as usize);
                    }
                }
                Key::Ch(ch) if ch.is_ascii_graphic() => {
                    if (s.len() as i32) < TV_MAX_GOTO {
                        s.push(ch);
                    }
                }
                Key::Ch(0x17) => s.clear(),
                Key::Ch(0x1b) => return,
                Key::Interrupt => {
                    let t = std::mem::replace(self, Term::dead());
                    t.end();
                    std::process::exit(130);
                }
                // The screen was resized in wgetch; samtools treats the key as unknown.
                _ => {}
            }
            if let Some(w) = self.wgoto.as_mut() {
                for i in 0..TV_MAX_GOTO {
                    w.mvaddch(1, 8 + i, b' ');
                }
                if invalid {
                    w.mvprintw(1, TV_MAX_GOTO - 1, b"[Invalid]");
                }
                w.mvprintw(1, 8, &s);
            }
            if !tabbing {
                tab_index = 0;
                upper = TV_MAX_LISTREF;
                num = Self::completions(tv, &s, &mut matches);
            }
            self.listref(tv, &matches, num, tab_index, upper);
        }
    }
}

/// `strtoll(s, &p, 10)` (leading space, sign, digits; saturating).
fn strtoll_prefix(s: &str) -> i64 {
    let b = s.as_bytes();
    let mut i = 0;
    while i < b.len() && matches!(b[i], b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r') {
        i += 1;
    }
    let neg = i < b.len() && b[i] == b'-';
    if i < b.len() && (b[i] == b'-' || b[i] == b'+') {
        i += 1;
    }
    let mut v: i64 = 0;
    let mut over = false;
    while i < b.len() && b[i].is_ascii_digit() {
        match v
            .checked_mul(10)
            .and_then(|x| x.checked_add(i64::from(b[i] - b'0')))
        {
            Some(x) if !over => v = x,
            _ => over = true,
        }
        i += 1;
    }
    match (over, neg) {
        (true, false) => i64::MAX,
        (true, true) => i64::MIN,
        (false, true) => -v,
        (false, false) => v,
    }
}

fn map_key(k: KeyEvent) -> Key {
    let ctrl = k.modifiers.contains(KeyModifiers::CONTROL);
    let shift = k.modifiers.contains(KeyModifiers::SHIFT);
    match k.code {
        KeyCode::Char(c) if ctrl && c.is_ascii_alphabetic() => {
            let b = (c.to_ascii_lowercase() as u8) - b'a' + 1;
            if b == 3 { Key::Interrupt } else { Key::Ch(b) }
        }
        KeyCode::Char(c) if c.is_ascii() => Key::Ch(c as u8),
        KeyCode::Enter => Key::Ch(b'\r'),
        KeyCode::Tab => Key::Ch(9),
        KeyCode::BackTab => Key::BTab,
        KeyCode::Backspace => Key::Backspace,
        KeyCode::Esc => Key::Ch(0x1b),
        KeyCode::Left if shift => Key::SLeft,
        KeyCode::Right if shift => Key::SRight,
        KeyCode::Left => Key::Left,
        KeyCode::Right => Key::Right,
        KeyCode::Up => Key::Up,
        KeyCode::Down => Key::Down,
        _ => Key::Other,
    }
}
