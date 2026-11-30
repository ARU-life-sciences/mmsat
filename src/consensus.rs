//! Monomer consensus without multiple alignment.
//!
//! A seed comes from the k-mer de Bruijn graph of the array: start at the
//! most frequent k-mer and follow the most frequent successor until the walk
//! closes a cycle (Satellite Repeat Finder does the same). The seed is then
//! polished by star alignment: decompose sample stretches of the array
//! against it, align the copies to it and take a majority vote per
//! position, inserting or deleting where most copies do. A few rounds
//! converge.

use crate::align::{Op, global_ops};
use crate::fx::FxHashMap;
use crate::wrap;

/// The base sequence of the heaviest k-mer cycle through the most frequent
/// k-mer, or `None` if the walk dead-ends or runs past 4×`target`. Cycles
/// shorter than half `target` (a homopolymer loop, say) are stepped past.
pub fn debruijn_cycle(text: &[u8], k: usize, target: usize) -> Option<Vec<u8>> {
    let k = k.clamp(3, 31);
    let mask: u64 = (1u64 << (2 * k)) - 1;
    let mut counts: FxHashMap<u64, u32> = FxHashMap::default();
    let (mut km, mut valid) = (0u64, 0usize);
    for &c in text {
        if c > 3 {
            valid = 0;
            continue;
        }
        km = ((km << 2) | c as u64) & mask;
        valid += 1;
        if valid >= k {
            *counts.entry(km).or_insert(0) += 1;
        }
    }
    let (&start, _) = counts.iter().max_by(|a, b| a.1.cmp(b.1).then(b.0.cmp(a.0)))?;
    let get = |x: u64| counts.get(&x).copied().unwrap_or(0);
    let mut path = vec![start];
    let mut pos: FxHashMap<u64, usize> = FxHashMap::default();
    pos.insert(start, 0);
    let max_steps = 4 * target + 64;
    let min_cycle = (target / 2).max(1);
    loop {
        if path.len() > max_steps {
            return None;
        }
        let cur = *path.last().expect("path");
        let suf = (cur << 2) & mask;
        let mut cands: Vec<(u32, u64)> =
            (0..4u64).map(|b| (get(suf | b), suf | b)).filter(|x| x.0 > 0).collect();
        cands.sort_by(|a, b| b.0.cmp(&a.0).then(a.1.cmp(&b.1)));
        let mut moved = false;
        for &(_, nx) in &cands {
            if let Some(&pi) = pos.get(&nx) {
                if path.len() - pi >= min_cycle {
                    return Some(path[pi..].iter().map(|&x| (x & 3) as u8).collect());
                }
                continue;
            }
            pos.insert(nx, path.len());
            path.push(nx);
            moved = true;
            break;
        }
        if !moved {
            return None;
        }
    }
}

/// Shortest monomer [`sub_period`] will split a consensus into.
pub const MIN_SUB: usize = 20;

/// The monomer length of a consensus that is itself a tandem of `d` ≥ 2
/// diverged monomers (a dimer, or a whole HOR unit), if its copies of the
/// first `m/d` bases reach `min_identity` on average; the smallest such
/// monomer, with `d` up to [`crate::hor::MAX_MULT`].
pub fn sub_period(cons: &[u8], min_identity: f64) -> Option<usize> {
    let m = cons.len();
    if m < 2 * MIN_SUB {
        return None;
    }
    let text: Vec<u8> = cons.iter().chain(cons).chain(cons).copied().collect();
    for d in (2..=crate::hor::MAX_MULT.min(m / MIN_SUB)).rev() {
        let q = (m as f64 / d as f64).round() as usize;
        if q < MIN_SUB {
            continue;
        }
        let cs = wrap::decompose(&text, &cons[..q]);
        if cs.len() < 3 {
            continue;
        }
        // skip the template's own copies (at multiples of m): only the other
        // d - 1 monomers of the consensus say whether it is a tandem
        let inner = &cs[1..cs.len() - 1];
        let (mut edits, mut len) = (0u64, 0u64);
        for c in inner {
            let ph = c.start as usize % m;
            if ph < q / 4 || ph > m - q / 4 {
                continue;
            }
            edits += c.cost as u64;
            len += (c.len() as usize).max(q) as u64;
        }
        if len > 0 && 1.0 - edits as f64 / len as f64 >= min_identity {
            return Some(q);
        }
    }
    None
}

/// Number of copies to align per polishing round for a consensus of `m` bp
/// (keeps a round near 3×10^7 DP cells).
pub fn copies_for(m: usize) -> usize {
    (30_000_000 / (m * m).max(1)).clamp(5, 300)
}

/// Polishes `cons` against copies found in `segs` (stretches of the array),
/// for at most `iters` rounds or until it stops changing.
pub fn refine(mut cons: Vec<u8>, segs: &[&[u8]], max_copies: usize, iters: usize) -> Vec<u8> {
    for _ in 0..iters {
        let m = cons.len();
        if m == 0 {
            break;
        }
        let mut copies: Vec<&[u8]> = Vec::new();
        for seg in segs {
            let cs = wrap::decompose(seg, &cons);
            if cs.len() < 3 {
                continue;
            }
            for c in &cs[1..cs.len() - 1] {
                let len = c.len() as usize;
                if 2 * len >= m && 2 * len <= 3 * m + 2 {
                    copies.push(&seg[c.start as usize..c.end as usize]);
                }
            }
        }
        if copies.len() < 3 {
            break;
        }
        if copies.len() > max_copies {
            let n = copies.len();
            copies = (0..max_copies).map(|i| copies[i * n / max_copies]).collect();
        }
        let new = vote(&cons, &copies);
        if new.is_empty() || new == cons {
            break;
        }
        cons = new;
    }
    cons
}

/// One round of star-alignment voting.
pub fn vote(cons: &[u8], copies: &[&[u8]]) -> Vec<u8> {
    let m = cons.len();
    let mut bv = vec![[0u32; 5]; m];
    let mut ins_n = vec![0u32; m + 1];
    let mut ins_s: Vec<FxHashMap<Vec<u8>, u32>> = (0..=m).map(|_| FxHashMap::default()).collect();
    for q in copies {
        let ops = global_ops(q, cons);
        let (mut qi, mut ri) = (0usize, 0usize);
        let mut ins: Vec<u8> = Vec::new();
        for op in ops {
            match op {
                Op::I => {
                    ins.push(q[qi]);
                    qi += 1;
                }
                Op::M | Op::D => {
                    if !ins.is_empty() {
                        ins_n[ri] += 1;
                        *ins_s[ri].entry(std::mem::take(&mut ins)).or_insert(0) += 1;
                    }
                    if op == Op::M {
                        let b = q[qi];
                        if b < 4 {
                            bv[ri][b as usize] += 1;
                        }
                        qi += 1;
                    } else {
                        bv[ri][4] += 1;
                    }
                    ri += 1;
                }
            }
        }
        if !ins.is_empty() {
            ins_n[m] += 1;
            *ins_s[m].entry(ins).or_insert(0) += 1;
        }
    }
    // the consensus is circular: an insertion after the last base is one
    // before the first
    let tail = std::mem::take(&mut ins_s[m]);
    for (k, v) in tail {
        *ins_s[0].entry(k).or_insert(0) += v;
    }
    ins_n[0] += ins_n[m];
    let n = copies.len() as u32;
    let mut out = Vec::with_capacity(m + 8);
    for i in 0..m {
        if ins_n[i] * 2 > n
            && let Some((s, _)) = ins_s[i].iter().max_by(|a, b| a.1.cmp(b.1).then(b.0.cmp(a.0)))
        {
            out.extend_from_slice(s);
        }
        let v = &bv[i];
        let (bi, bvv) =
            (0..4).map(|b| (b, v[b])).max_by(|a, b| a.1.cmp(&b.1).then(b.0.cmp(&a.0))).expect("4");
        if v[4] > bvv {
            continue;
        }
        out.push(if bvv == 0 { cons[i] } else { bi as u8 });
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::align::circular;

    fn rng(seed: u64) -> impl FnMut() -> u64 {
        let mut x = seed;
        move || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x
        }
    }

    /// Tandem copies of `unit` at roughly `div` divergence (substitutions
    /// and 1-bp indels).
    pub(crate) fn mutated_array(unit: &[u8], copies: usize, div: f64, seed: u64) -> Vec<u8> {
        let mut r = rng(seed);
        let mut out = Vec::new();
        let p = (div * 1e6) as u64;
        for _ in 0..copies {
            for &b in unit {
                let x = r() % 1_000_000;
                if x < p * 8 / 10 {
                    out.push(((b as u64 + 1 + r() % 3) % 4) as u8);
                } else if x < p * 9 / 10 {
                    continue;
                } else if x < p {
                    out.push(b);
                    out.push((r() % 4) as u8);
                } else {
                    out.push(b);
                }
            }
        }
        out
    }

    #[test]
    fn sub_period_of_a_dimer() {
        let mut r = rng(9);
        let a: Vec<u8> = (0..170).map(|_| (r() % 4) as u8).collect();
        // second monomer ~80% like the first
        let b: Vec<u8> = a.iter().map(|&x| if r() % 100 < 20 { ((x as u64 + 1 + r() % 3) % 4) as u8 } else { x }).collect();
        let dimer: Vec<u8> = a.iter().chain(&b).copied().collect();
        assert_eq!(sub_period(&dimer, 0.7), Some(170));
        // a random 340-mer has no sub-period
        let rnd: Vec<u8> = (0..340).map(|_| (r() % 4) as u8).collect();
        assert_eq!(sub_period(&rnd, 0.7), None);
    }

    #[test]
    fn recovers_consensus_from_divergent_copies() {
        let mut r = rng(42);
        let unit: Vec<u8> = (0..178).map(|_| (r() % 4) as u8).collect();
        let arr = mutated_array(&unit, 300, 0.15, 7);
        let seed = debruijn_cycle(&arr, 13, 178).expect("cycle");
        assert!((seed.len() as i64 - 178).abs() < 18, "seed len {}", seed.len());
        let segs: Vec<&[u8]> = vec![&arr[..]];
        let cons = refine(seed, &segs, 200, 5);
        let (cost, _) = circular(&cons, &unit);
        assert!(cost <= 2, "consensus differs from truth by {cost}");
    }
}

