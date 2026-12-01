//! Higher-order repeat (HOR) structure of a decomposed array.
//!
//! In a HOR array, monomer i is far more alike to monomer i+h (the same
//! position in the next HOR copy) than to its neighbours. For a sample of
//! monomers, the k-mer containment of monomer i in monomer i−s is averaged
//! for each shift s; a HOR shows a peak at h well above the background.
//! Each monomer is then marked as HOR-supported when its containment in
//! monomer i−h passes [`SUPPORT`] (about 96% identity at k = 12, the CAP
//! atlas threshold), and runs of at least four supported monomers count.

use crate::array::MonomerCopy;

/// Containment counted as a HOR pair (0.96^12 ≈ 0.61).
pub const SUPPORT: f64 = 0.6;

/// Most monomers per HOR unit looked for (also the most a consensus is
/// split into by [`crate::consensus::sub_period`]).
pub const MAX_MULT: usize = 64;

/// Higher-order repeat structure of an array: HOR units of `mult` monomers.
#[derive(Clone, Debug, PartialEq)]
pub struct Hor {
    /// monomers per HOR unit
    pub mult: u32,
    /// median HOR unit length (bp)
    pub unit_bp: u32,
    /// fraction of monomers in runs of ≥4 consecutive HOR-supported monomers
    pub fraction: f64,
    /// mean containment at shift `mult`
    pub sim: f64,
    /// median containment at other shifts
    pub background: f64,
    /// k-mer size the containments were measured with
    pub k: usize,
}

impl Hor {
    /// Identity between consecutive HOR copies implied by the mean
    /// containment at the HOR shift (containment ≈ identity^k).
    pub fn copy_identity(&self) -> f64 {
        if self.sim <= 0.0 { 0.0 } else { self.sim.powf(1.0 / self.k as f64) }
    }
}

fn kset(s: &[u8], a: usize, b: usize, k: usize) -> Vec<u32> {
    let mask = (1u32 << (2 * k)) - 1;
    let mut v = Vec::with_capacity(b.saturating_sub(a));
    let (mut km, mut valid) = (0u32, 0usize);
    for &c in &s[a..b] {
        if c > 3 {
            valid = 0;
            continue;
        }
        km = ((km << 2) | c as u32) & mask;
        valid += 1;
        if valid >= k {
            v.push(km);
        }
    }
    v.sort_unstable();
    v.dedup();
    v
}

/// |x ∩ y| / |x| for sorted, deduplicated sets.
fn containment(x: &[u32], y: &[u32]) -> f64 {
    if x.is_empty() {
        return 0.0;
    }
    let (mut i, mut j, mut n) = (0, 0, 0usize);
    while i < x.len() && j < y.len() {
        match x[i].cmp(&y[j]) {
            std::cmp::Ordering::Less => i += 1,
            std::cmp::Ordering::Greater => j += 1,
            std::cmp::Ordering::Equal => {
                n += 1;
                i += 1;
                j += 1;
            }
        }
    }
    n as f64 / x.len() as f64
}

/// HOR structure of the monomers `copies` (absolute coordinates in `s`),
/// or `None` when there is no HOR. `k` up to 15.
pub fn analyse(s: &[u8], copies: &[MonomerCopy], k: usize) -> Option<Hor> {
    let k = k.clamp(4, 15);
    let n = copies.len();
    if n < 12 {
        return None;
    }
    let ks = |i: usize| kset(s, copies[i].start as usize, copies[i].end as usize, k);
    let hmax = (n / 3).min(MAX_MULT);
    let nanch = (n - hmax).min(300);
    let mut prof = vec![0f64; hmax + 1];
    for t in 0..nanch {
        let i = hmax + t * (n - hmax) / nanch;
        let ki = ks(i);
        for (sft, p) in prof.iter_mut().enumerate().skip(1) {
            *p += containment(&ki, &ks(i - sft));
        }
    }
    for p in prof.iter_mut() {
        *p /= nanch as f64;
    }
    let mut best = 1;
    for s_ in 2..=hmax {
        if prof[s_] > prof[best] {
            best = s_;
        }
    }
    // the smallest divisor of the best shift that does nearly as well
    for d in 1..best {
        if best % d == 0 && prof[d] >= 0.9 * prof[best] {
            best = d;
            break;
        }
    }
    if best < 2 {
        return None;
    }
    let mut others: Vec<f64> = (1..=hmax).filter(|s_| s_ % best != 0).map(|s_| prof[s_]).collect();
    if others.is_empty() {
        return None;
    }
    others.sort_by(f64::total_cmp);
    let background = others[others.len() / 2];
    let sim = prof[best];
    if sim < 0.3 || sim < 1.5 * background {
        return None;
    }
    // per-monomer support, rolling window of k-mer sets
    let mut window: std::collections::VecDeque<Vec<u32>> = (0..best).map(&ks).collect();
    let mut sup = vec![false; n];
    for i in best..n {
        let ki = ks(i);
        sup[i] = containment(&ki, &window[0]) >= SUPPORT;
        window.pop_front();
        window.push_back(ki);
    }
    let mut in_runs = 0usize;
    let mut run = 0usize;
    for &x in sup.iter().chain(std::iter::once(&false)) {
        if x {
            run += 1;
        } else {
            if run >= 4 {
                in_runs += run;
            }
            run = 0;
        }
    }
    let mut units: Vec<u32> = (best..n).map(|i| copies[i].end - copies[i - best].end).collect();
    units.sort_unstable();
    let unit_bp = units[units.len() / 2];
    Some(Hor { mult: best as u32, unit_bp, fraction: in_runs as f64 / n as f64, sim, background, k })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::wrap::decompose;

    fn rng(seed: u64) -> impl FnMut() -> u64 {
        let mut x = seed;
        move || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x
        }
    }

    fn mutate(u: &[u8], rate: u64, r: &mut impl FnMut() -> u64) -> Vec<u8> {
        u.iter().map(|&b| if r() % 1000 < rate { ((b as u64 + 1 + r() % 3) % 4) as u8 } else { b }).collect()
    }

    #[test]
    fn finds_a_six_monomer_hor() {
        let mut r = rng(3);
        let base: Vec<u8> = (0..171).map(|_| (r() % 4) as u8).collect();
        // six monomer types ~75% alike, each HOR copy ~99% alike
        let types: Vec<Vec<u8>> = (0..6).map(|_| mutate(&base, 250, &mut r)).collect();
        let mut s = Vec::new();
        for _ in 0..60 {
            for t in &types {
                s.extend(mutate(t, 10, &mut r));
            }
        }
        let cs = decompose(&s, &base);
        let mono: Vec<MonomerCopy> =
            cs.iter().map(|c| MonomerCopy { start: c.start, end: c.end, cost: c.cost }).collect();
        let h = analyse(&s, &mono, 12).expect("hor");
        assert_eq!(h.mult, 6, "{h:?}");
        assert!((h.unit_bp as i64 - 6 * 171).abs() < 20, "{h:?}");
        assert!(h.fraction > 0.8, "{h:?}");
    }

    #[test]
    fn no_hor_in_a_plain_array() {
        let mut r = rng(5);
        let base: Vec<u8> = (0..178).map(|_| (r() % 4) as u8).collect();
        let mut s = Vec::new();
        for _ in 0..300 {
            s.extend(mutate(&base, 60, &mut r));
        }
        let cs = decompose(&s, &base);
        let mono: Vec<MonomerCopy> =
            cs.iter().map(|c| MonomerCopy { start: c.start, end: c.end, cost: c.cost }).collect();
        assert_eq!(analyse(&s, &mono, 12), None);
    }
}
