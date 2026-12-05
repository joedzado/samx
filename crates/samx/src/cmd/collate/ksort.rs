//! The two pieces of samtools collate that fix its output order, ported exactly: the read-name
//! hash of `bamshuf.c` (`hash_X31_Wang`) and htslib's `ks_introsort` (`ksort.h`), which is not
//! stable, so records that compare equal come out in the order its partitioning leaves them.

/// `hash_Wang`
#[inline]
pub fn hash_wang(mut key: u32) -> u32 {
    key = key.wrapping_add(!(key << 15));
    key ^= key >> 10;
    key = key.wrapping_add(key << 3);
    key ^= key >> 6;
    key = key.wrapping_add(!(key << 11));
    key ^= key >> 16;
    key
}

/// `hash_X31_Wang` on a C string (`s` ends at its first NUL). `char` is signed on the reference
/// platform (x86-64), so bytes >= 0x80 are sign-extended.
#[inline]
pub fn hash_x31_wang(s: &[u8]) -> u32 {
    let mut it = s.iter().take_while(|&&c| c != 0);
    let Some(&first) = it.next() else {
        return 0;
    };
    let mut h = first as i8 as u32;
    for &c in it {
        h = (h << 5).wrapping_sub(h).wrapping_add(c as i8 as u32);
    }
    hash_wang(h)
}

/// `__ks_insertsort`
fn insertsort<T: Copy>(a: &mut [T], lt: &mut impl FnMut(&T, &T) -> bool) {
    for i in 1..a.len() {
        let mut j = i;
        while j > 0 && lt(&a[j], &a[j - 1]) {
            a.swap(j, j - 1);
            j -= 1;
        }
    }
}

/// `ks_combsort`
fn combsort<T: Copy>(a: &mut [T], lt: &mut impl FnMut(&T, &T) -> bool) {
    #[allow(clippy::excessive_precision)]
    const SHRINK_FACTOR: f64 = 1.2473309501039786540366528676643;
    let n = a.len();
    let mut gap = n;
    loop {
        if gap > 2 {
            gap = (gap as f64 / SHRINK_FACTOR) as usize;
            if gap == 9 || gap == 10 {
                gap = 11;
            }
        }
        let mut do_swap = false;
        for i in 0..n.saturating_sub(gap) {
            let j = i + gap;
            if lt(&a[j], &a[i]) {
                a.swap(i, j);
                do_swap = true;
            }
        }
        if !(do_swap || gap > 2) {
            break;
        }
    }
    if gap != 1 {
        insertsort(a, lt);
    }
}

/// `ks_introsort`: quicksort with median-of-three pivots, combsort when too deep, partitions of
/// at most 16 left for a final insertion sort.
pub fn introsort<T: Copy>(a: &mut [T], lt: &mut impl FnMut(&T, &T) -> bool) {
    let n = a.len();
    if n < 1 {
        return;
    }
    if n == 2 {
        if lt(&a[1], &a[0]) {
            a.swap(0, 1);
        }
        return;
    }
    let mut d: i32 = 2;
    while (1u64 << d) < n as u64 {
        d += 1;
    }
    let mut stack: Vec<(usize, usize, i32)> = Vec::new();
    let (mut s, mut t) = (0usize, n - 1);
    d <<= 1;
    loop {
        if s < t {
            d -= 1;
            if d == 0 {
                combsort(&mut a[s..=t], lt);
                t = s;
                continue;
            }
            let (mut i, mut j) = (s, t);
            let mut k = i + ((j - i) >> 1) + 1;
            if lt(&a[k], &a[i]) {
                if lt(&a[k], &a[j]) {
                    k = j;
                }
            } else {
                k = if lt(&a[j], &a[i]) { i } else { j };
            }
            let rp = a[k];
            if k != t {
                a.swap(k, t);
            }
            loop {
                loop {
                    i += 1;
                    if !lt(&a[i], &rp) {
                        break;
                    }
                }
                loop {
                    j -= 1;
                    if !(i <= j && lt(&rp, &a[j])) {
                        break;
                    }
                }
                if j <= i {
                    break;
                }
                a.swap(i, j);
            }
            a.swap(i, t);
            if i - s > t - i {
                if i - s > 16 {
                    stack.push((s, i - 1, d));
                }
                s = if t - i > 16 { i + 1 } else { t };
            } else {
                if t - i > 16 {
                    stack.push((i + 1, t, d));
                }
                t = if i - s > 16 { i - 1 } else { s };
            }
        } else {
            match stack.pop() {
                None => {
                    insertsort(a, lt);
                    return;
                }
                Some((l, r, dd)) => {
                    s = l;
                    t = r;
                    d = dd;
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn hashes() {
        assert_eq!(hash_x31_wang(b""), 0);
        assert_eq!(hash_x31_wang(b"\0abc"), 0);
        // Stops at the NUL.
        assert_eq!(hash_x31_wang(b"ab\0cd"), hash_x31_wang(b"ab"));
        // Sign extension of high bytes.
        let h = (0xffu8 as i8 as u32 as u64 * 31 + (b'a' as u64)) as u32;
        assert_eq!(hash_x31_wang(b"\xffa"), hash_wang(h));
    }

    /// Sorts by the first field only; the second records the original position, so the test sees
    /// the (unstable) arrangement of ties.
    fn check(v: &[u32]) {
        let mut a: Vec<(u32, usize)> = v.iter().copied().zip(0..).collect();
        introsort(&mut a, &mut |x: &(u32, usize), y: &(u32, usize)| x.0 < y.0);
        assert!(a.windows(2).all(|w| w[0].0 <= w[1].0));
        let mut seen: Vec<usize> = a.iter().map(|x| x.1).collect();
        seen.sort_unstable();
        assert_eq!(seen, (0..v.len()).collect::<Vec<_>>());
    }

    #[test]
    fn sorts() {
        check(&[]);
        check(&[3]);
        check(&[2, 1]);
        check(&[5, 1, 4, 1, 5, 9, 2, 6, 5, 3, 5]);
        let mut x: u32 = 12345;
        let v: Vec<u32> = (0..5000)
            .map(|_| {
                x = x.wrapping_mul(1_103_515_245).wrapping_add(12345);
                (x >> 16) % 50
            })
            .collect();
        check(&v);
        check(&(0..3000).rev().collect::<Vec<_>>());
        check(&vec![7; 1000]);
    }

    #[test]
    fn combsort_sorts() {
        let mut a: Vec<u32> = (0..300).map(|i| (i * 7919) % 301).collect();
        combsort(&mut a, &mut |x: &u32, y: &u32| x < y);
        assert!(a.windows(2).all(|w| w[0] <= w[1]));
    }
}
