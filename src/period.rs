//! Period estimation from a histogram of previous-occurrence distances.
//!
//! In a tandem array the distances pile up at the repeat period and its
//! multiples. The strongest peak is the period at which copies are most
//! alike: in a higher-order repeat (HOR) that is the HOR unit, with weaker
//! peaks at multiples of the monomer. The fundamental (monomer) period is
//! the smallest peak of which the strongest is a multiple and whose other
//! multiples are also supported (the KITE founder rule; a homopolymer run
//! inside a monomer gives a small-distance peak whose multiples are not).

/// Peaks below this fraction of the top peak are ignored.
const PEAK_FRAC: f64 = 0.05;
/// Multiples of a fundamental count as supported at this fraction of the top.
const MULT_FRAC: f64 = 0.02;

/// Periods read from a distance histogram.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PeriodEst {
    /// strongest period (bp)
    pub top: u32,
    /// fundamental period (bp); equals `top` unless `top` is a multiple
    pub fund: u32,
    /// round(top / fund)
    pub mult: u32,
    /// distances within the top peak's tolerance
    pub top_count: u32,
    /// all distances counted
    pub n: u32,
}

/// Tolerance around a period of `d` bp (2%, at least 0).
#[inline]
pub fn tol(d: usize) -> usize {
    d / 50
}

/// The window around period `d` in which a peak must stand out:
/// `lo..d` on the left, `d + 1..=hi` on the right.
#[inline]
fn peak_window(d: usize, dm: usize) -> (usize, usize) {
    let t = tol(d).max(1);
    (d.saturating_sub(t).max(1), (d + t).min(dm))
}

/// Periods `d` in `1..=dm` whose smoothed count is non-zero, above every
/// count in `lo..d` and at least every count in `d + 1..=hi`
/// ([`peak_window`]), ascending. Both ends of the window only move right as
/// d grows, so a deque of decreasing counts per side gives each window's
/// maximum in one pass (scanning each window took O(dm²/50)).
fn local_peaks(sm: &[u64], dm: usize) -> Vec<(usize, u64)> {
    let mut peaks = Vec::new();
    // left: indices < d, counts decreasing from the front
    let (mut lq, mut lh) = (Vec::with_capacity(dm + 1), 0usize);
    // right: indices in d + 1..=hi, counts decreasing from the front
    let (mut rq, mut rh) = (Vec::with_capacity(dm + 1), 0usize);
    let mut next_r = 2usize;
    let push = |q: &mut Vec<usize>, h: usize, i: usize| {
        while q.len() > h && sm[*q.last().unwrap()] <= sm[i] {
            q.pop();
        }
        q.push(i);
    };
    for d in 1..=dm {
        let (lo, hi) = peak_window(d, dm);
        if d >= 2 {
            push(&mut lq, lh, d - 1);
        }
        while lh < lq.len() && lq[lh] < lo {
            lh += 1;
        }
        while next_r <= hi {
            push(&mut rq, rh, next_r);
            next_r += 1;
        }
        while rh < rq.len() && rq[rh] <= d {
            rh += 1;
        }
        let v = sm[d];
        if v == 0 {
            continue;
        }
        let left_ok = lh == lq.len() || sm[lq[lh]] < v;
        let right_ok = rh == rq.len() || sm[rq[rh]] <= v;
        if left_ok && right_ok {
            peaks.push((d, v));
        }
    }
    peaks
}

/// Estimates periods from distances (0 = no previous occurrence, ignored).
/// `None` when fewer than 20 distances are at most `dmax`.
pub fn estimate(ds: &[u32], dmax: u32) -> Option<PeriodEst> {
    let dm = dmax as usize;
    let mut h = vec![0u32; dm + 1];
    let mut n = 0u32;
    for &d in ds {
        if d > 0 && d <= dmax {
            h[d as usize] += 1;
            n += 1;
        }
    }
    if n < 20 {
        return None;
    }
    let mut pre = vec![0u64; dm + 2];
    for i in 0..=dm {
        pre[i + 1] = pre[i] + h[i] as u64;
    }
    let range = |lo: usize, hi: usize| pre[hi.min(dm) + 1] - pre[lo.max(1)];
    let sm: Vec<u64> = (0..=dm)
        .map(|d| if d == 0 { 0 } else { range(d.saturating_sub(tol(d)), d + tol(d)) })
        .collect();
    let peaks = local_peaks(&sm, dm);
    // a smoothed peak is a plateau as wide as its tolerance: move each to the
    // weighted centre of the raw counts under it
    let centre = |d: usize| -> usize {
        let t = tol(d);
        let (lo, hi) = (d.saturating_sub(t).max(1), (d + t).min(dm));
        let (mut sw, mut s) = (0u64, 0u64);
        for x in lo..=hi {
            sw += h[x] as u64 * x as u64;
            s += h[x] as u64;
        }
        if s == 0 { d } else { ((sw as f64 / s as f64).round() as usize).max(1) }
    };
    let mut peaks: Vec<(usize, u64)> = peaks.into_iter().map(|(d, v)| (centre(d), v)).collect();
    peaks.sort_unstable();
    peaks.dedup_by_key(|p| p.0);
    let &(top, top_v) = peaks.iter().max_by(|a, b| a.1.cmp(&b.1).then(b.0.cmp(&a.0)))?;
    let max_near = |x: usize| -> u64 {
        let t = tol(x).max(1);
        (x.saturating_sub(t).max(1)..=(x + t).min(dm)).map(|y| sm[y]).max().unwrap_or(0)
    };
    let mut fund = top;
    for &(d, v) in &peaks {
        if d >= top {
            break;
        }
        if (v as f64) < PEAK_FRAC * top_v as f64 {
            continue;
        }
        let mult = (top as f64 / d as f64).round();
        if mult < 2.0 {
            continue;
        }
        if (top as f64 - mult * d as f64).abs() > (0.03 * top as f64).max(2.0) {
            continue;
        }
        let mi = mult as usize;
        let step = top as f64 / mult;
        let sup = (1..mi)
            .filter(|&j| max_near((j as f64 * step).round() as usize) as f64 >= MULT_FRAC * top_v as f64)
            .count();
        if sup as f64 >= 0.5 * (mi - 1) as f64 {
            fund = d;
            break;
        }
    }
    let (top, fund) = (top as u32, fund as u32);
    let mult = ((top as f64 / fund as f64).round() as u32).max(1);
    Some(PeriodEst { top, fund, mult, top_count: top_v as u32, n })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The peak test as it was: every window scanned.
    fn local_peaks_scan(sm: &[u64], dm: usize) -> Vec<(usize, u64)> {
        let mut peaks = Vec::new();
        for d in 1..=dm {
            let v = sm[d];
            if v == 0 {
                continue;
            }
            let (lo, hi) = peak_window(d, dm);
            if (lo..d).all(|x| sm[x] < v) && (d + 1..=hi).all(|x| sm[x] <= v) {
                peaks.push((d, v));
            }
        }
        peaks
    }

    #[test]
    fn local_peaks_match_the_scan() {
        let mut x = 0x9e37_79b9_7f4a_7c15u64;
        let mut r = || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x
        };
        for trial in 0..3000 {
            let dm = [1usize, 2, 3, 10, 49, 50, 51, 100, 300, 1000, 10_000][trial % 11];
            // sparse, dense, flat (ties) and smooth counts
            let kind = (trial / 11) % 4;
            let mut sm = vec![0u64; dm + 1];
            for d in 1..=dm {
                sm[d] = match kind {
                    0 => if r() % 20 == 0 { r() % 50 } else { 0 },
                    1 => r() % 1000,
                    2 => r() % 3,
                    _ => ((d as f64 / 7.0).sin() * 40.0 + 41.0) as u64 + r() % 2,
                };
            }
            assert_eq!(local_peaks(&sm, dm), local_peaks_scan(&sm, dm), "trial {trial}: dm {dm}, kind {kind}");
        }
    }

    #[test]
    fn simple_period() {
        let mut ds = vec![178u32; 500];
        ds.extend(vec![356u32; 100]);
        ds.extend(vec![177u32; 50]);
        let e = estimate(&ds, 10_000).unwrap();
        assert_eq!(e.top, 178);
        assert_eq!(e.fund, 178);
        assert_eq!(e.mult, 1);
    }

    #[test]
    fn hor_period() {
        // 12-mer HOR of a 171 bp monomer: top at 2052, monomer peaks at j*171
        let mut ds = vec![2052u32; 1000];
        for j in 1..12 {
            ds.extend(vec![171 * j; 80]);
        }
        let e = estimate(&ds, 10_000).unwrap();
        assert_eq!(e.top, 2052);
        assert_eq!(e.fund, 171);
        assert_eq!(e.mult, 12);
    }

    #[test]
    fn homopolymer_peak_is_not_fundamental() {
        let mut ds = vec![178u32; 1000];
        ds.extend(vec![1u32; 200]);
        let e = estimate(&ds, 10_000).unwrap();
        assert_eq!(e.fund, 178);
    }
}
