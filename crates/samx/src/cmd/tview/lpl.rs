//! Row ("level") assignment for tview: samtools 1.25 `bam_lpileup.c` (`tview_func`).
//!
//! A read keeps the level it got at its first base; when it ends, its level goes on a list of
//! free slots, which a later read may take once the slot's gap counter has run down. Kept as C
//! does it, including what follows from its memory pool:
//! - a slot node fresh from `calloc` has a gap counter of 0, a node recycled from the pool keeps
//!   the `TV_GAP` (2) `mp_free` gave it, so whether a level can be reused at the next position
//!   depends on the allocation history;
//! - a read whose first base is also its last never returns its level;
//! - after each position the free list is cut to levels in use there and sorted by
//!   (counter, level);
//! - the 28-bit `level` and 4-bit `cnt` bit fields.

const TV_GAP: u8 = 2;

#[derive(Clone, Copy, Default)]
struct FreeNode {
    level: u32,
    cnt: u8,
    next: Option<u32>,
}

/// `bam_lplbuf_t` without the pileup buffer itself (the caller owns that).
pub struct Lpl {
    nodes: Vec<FreeNode>,
    /// `mempool_t`'s free stack.
    pool: Vec<u32>,
    head: u32,
    tail: u32,
    n_nodes: usize,
    max_level: i32,
    cur_level: Vec<i32>,
    pre_level: Vec<i32>,
    n_pre: usize,
    aux: Vec<u32>,
}

impl Default for Lpl {
    fn default() -> Self {
        Self::new()
    }
}

impl Lpl {
    pub fn new() -> Lpl {
        let mut l = Lpl {
            nodes: Vec::new(),
            pool: Vec::new(),
            head: 0,
            tail: 0,
            n_nodes: 0,
            max_level: 0,
            cur_level: Vec::new(),
            pre_level: Vec::new(),
            n_pre: 0,
            aux: Vec::new(),
        };
        let n = l.mp_alloc();
        l.head = n;
        l.tail = n;
        l
    }

    fn mp_alloc(&mut self) -> u32 {
        match self.pool.pop() {
            Some(i) => i,
            None => {
                self.nodes.push(FreeNode::default());
                (self.nodes.len() - 1) as u32
            }
        }
    }

    fn mp_free(&mut self, i: u32) {
        let n = &mut self.nodes[i as usize];
        n.next = None;
        n.cnt = TV_GAP;
        self.pool.push(i);
    }

    /// `bam_lplbuf_reset` (the pileup buffer is reset by the caller).
    pub fn reset(&mut self) {
        let mut p = self.head;
        while let Some(q) = self.nodes[p as usize].next {
            self.mp_free(p);
            p = q;
        }
        self.head = self.tail;
        self.max_level = 0;
        self.n_pre = 0;
        self.n_nodes = 0;
    }

    /// Levels for the reads at one position (`is_head`, `is_tail` per read, in pileup order).
    /// Returns the levels in `out` (same order). Call [`Lpl::finish`] after drawing.
    pub fn assign(&mut self, heads_tails: &[(bool, bool)], out: &mut Vec<i32>) -> i32 {
        let n = heads_tails.len();
        self.cur_level.resize(n.max(self.cur_level.len()), 0);
        // update cnt
        let mut p = self.head;
        while let Some(q) = self.nodes[p as usize].next {
            let nd = &mut self.nodes[p as usize];
            if nd.cnt > 0 {
                nd.cnt -= 1;
            }
            p = q;
        }
        let mut max_level = 0i32;
        let mut l = 0usize;
        for (i, &(is_head, is_tail)) in heads_tails.iter().enumerate() {
            if is_head {
                let h = self.head as usize;
                if self.nodes[h].next.is_some() && self.nodes[h].cnt == 0 {
                    let next = self.nodes[h].next.unwrap_or(self.tail);
                    self.cur_level[i] = self.nodes[h].level as i32;
                    self.mp_free(self.head);
                    self.head = next;
                    self.n_nodes -= 1;
                } else {
                    self.max_level = self.max_level.wrapping_add(1);
                    self.cur_level[i] = self.max_level;
                }
            } else {
                // samtools asserts this exists (l < n_pre); a read that is neither new nor
                // carried over cannot come from the pileup engine.
                self.cur_level[i] = self.pre_level.get(l).copied().unwrap_or(0);
                l += 1;
                if is_tail {
                    let t = self.tail as usize;
                    self.nodes[t].level = (self.cur_level[i] as u32) & 0x0fff_ffff;
                    let nn = self.mp_alloc();
                    self.nodes[self.tail as usize].next = Some(nn);
                    self.tail = nn;
                    self.n_nodes += 1;
                }
            }
            if self.cur_level[i] > max_level {
                max_level = self.cur_level[i];
            }
        }
        out.clear();
        out.extend_from_slice(&self.cur_level[..n]);
        max_level
    }

    /// The rest of `tview_func` after the draw callback.
    pub fn finish(&mut self, heads_tails: &[(bool, bool)], max_level: i32) {
        let n = heads_tails.len();
        if self.n_nodes > 0 {
            self.aux.clear();
            let mut p = self.head;
            while let Some(q) = self.nodes[p as usize].next {
                if self.nodes[p as usize].level as i64 > i64::from(max_level) {
                    self.mp_free(p);
                } else {
                    self.aux.push(p);
                }
                p = q;
            }
            self.n_nodes = self.aux.len();
            if self.n_nodes > 0 {
                let nodes = &self.nodes;
                self.aux.sort_by_key(|&i| {
                    let n = &nodes[i as usize];
                    (n.cnt, n.level)
                });
                for i in 0..self.aux.len() {
                    let next = self.aux.get(i + 1).copied().unwrap_or(self.tail);
                    self.nodes[self.aux[i] as usize].next = Some(next);
                }
                self.head = self.aux[0];
            } else {
                self.head = self.tail;
            }
        }
        self.max_level = max_level;
        self.pre_level.clear();
        for (i, &(_, is_tail)) in heads_tails.iter().enumerate() {
            if !is_tail {
                self.pre_level.push(self.cur_level[i]);
            }
        }
        self.n_pre = self.pre_level.len();
        let _ = n;
    }
}
