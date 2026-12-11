//! Consensus calls on worker threads for a serial pileup (samx's default threads).
//!
//! The main thread walks the pileup and hands each column's reads ([`Item`]s, a copy of what the
//! consensus reads) to a [`Pipe`] in batches. Workers call the consensus of every column (and
//! render `-f pileup` lines); the main thread takes the batches back in order and runs the
//! column callbacks with the results. The consensus of a column depends only on its items, so
//! the output is the same as calling it in the walk.

use std::collections::BTreeMap;
use std::sync::mpsc::{Receiver, Sender, SyncSender, channel, sync_channel};
use std::sync::{Arc, Mutex};
use std::thread::Scope;

use super::plp::Item;

/// A column handed to the consensus: where it is and how many reads it has.
#[derive(Clone, Copy)]
pub struct Col {
    /// `tid` of the list's first read
    pub tid: i32,
    pub pos: i64,
    pub nth: i32,
    pub depth: i32,
}

/// Columns, their items (`depth` each, in column order) and what the workers made of them.
#[derive(Default)]
pub struct Batch {
    seq: u64,
    pub cols: Vec<Col>,
    pub items: Vec<Item>,
    /// `(cb, cq)` per column
    pub res: Vec<(i32, i32)>,
    /// `-f pileup`: the output lines, column `i` ending at `ends[i]` (empty when not printed).
    pub text: Vec<u8>,
    pub ends: Vec<usize>,
}

impl Batch {
    fn clear(&mut self) {
        self.cols.clear();
        self.items.clear();
        self.res.clear();
        self.text.clear();
        self.ends.clear();
    }
}

/// A batch is sent on once it holds this many items or columns.
const BATCH_ITEMS: usize = 1 << 15;
const BATCH_COLS: usize = 1 << 12;

type Done = std::thread::Result<Batch>;

pub struct Pipe {
    jobs: SyncSender<Batch>,
    done: Receiver<Done>,
    cur: Batch,
    spare: Vec<Batch>,
    /// Batches sent, and the sequence number of the next one to hand back.
    sent: u64,
    next: u64,
    parked: BTreeMap<u64, Batch>,
    max_in_flight: u64,
}

impl Pipe {
    /// Start `n` workers in `s`, each running `f` on the batches it takes.
    pub fn start<'scope, 'env, F>(s: &'scope Scope<'scope, 'env>, n: usize, f: &'env F) -> Pipe
    where
        F: Fn(&mut Batch) + Sync,
    {
        let n = n.max(1);
        let (jtx, jrx) = sync_channel::<Batch>(2 * n);
        let jrx = Arc::new(Mutex::new(jrx));
        let (dtx, drx) = channel::<Done>();
        for _ in 0..n {
            let jrx = Arc::clone(&jrx);
            let dtx: Sender<Done> = dtx.clone();
            s.spawn(move || {
                loop {
                    let job = match jrx.lock() {
                        Ok(rx) => rx.recv(),
                        Err(_) => return,
                    };
                    let Ok(mut b) = job else {
                        return;
                    };
                    let r = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                        f(&mut b);
                    }));
                    let failed = r.is_err();
                    if dtx.send(r.map(|()| b)).is_err() || failed {
                        return;
                    }
                }
            });
        }
        Pipe {
            jobs: jtx,
            done: drx,
            cur: Batch::default(),
            spare: Vec::new(),
            sent: 0,
            next: 0,
            parked: BTreeMap::new(),
            max_in_flight: 2 * n as u64 + 1,
        }
    }

    /// Where the walk appends the items of the next column.
    pub fn items(&mut self) -> &mut Vec<Item> {
        &mut self.cur.items
    }

    /// Add a column, its items appended by the walk; the batch goes to the workers when full.
    pub fn push(&mut self, col: Col) {
        self.cur.cols.push(col);
        if self.cur.items.len() >= BATCH_ITEMS || self.cur.cols.len() >= BATCH_COLS {
            self.submit();
        }
    }

    /// Send the current batch to the workers (if it has columns).
    pub fn submit(&mut self) {
        if self.cur.cols.is_empty() {
            return;
        }
        let next = self.spare.pop().unwrap_or_default();
        let mut b = std::mem::replace(&mut self.cur, next);
        b.seq = self.sent;
        self.sent += 1;
        if self.jobs.send(b).is_err() {
            // Only when a worker failed; its panic comes back through `done`.
            self.wait_failure();
        }
    }

    /// More batches in flight than the workers need to stay busy.
    pub fn over_limit(&self) -> bool {
        self.sent - self.next > self.max_in_flight
    }

    /// The next batch in order: `None` when nothing is in flight, or (without `wait`) when it
    /// is not back yet.
    pub fn next_done(&mut self, wait: bool) -> Option<Batch> {
        loop {
            if let Some(b) = self.parked.remove(&self.next) {
                self.next += 1;
                return Some(b);
            }
            if self.next == self.sent {
                return None;
            }
            let r = if wait {
                self.done.recv().ok()
            } else {
                self.done.try_recv().ok()
            };
            match r {
                Some(Ok(b)) => {
                    self.parked.insert(b.seq, b);
                }
                Some(Err(p)) => std::panic::resume_unwind(p),
                None if wait => panic!("consensus workers stopped"),
                None => return None,
            }
        }
    }

    /// Return a batch taken with [`Self::next_done`] for reuse.
    pub fn recycle(&mut self, mut b: Batch) {
        b.clear();
        self.spare.push(b);
    }

    fn wait_failure(&mut self) -> ! {
        loop {
            match self.done.recv() {
                Ok(Err(p)) => std::panic::resume_unwind(p),
                Ok(Ok(_)) => {}
                Err(_) => panic!("consensus workers stopped"),
            }
        }
    }
}
