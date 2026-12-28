//! Periodicity contrast of the copies of any mmsat array, as the diverged detector's test
//! (src/diverged.rs: `pair_score`, `shuffled`, `pair_scores`, `self_similar`, `periodic`;
//! keep the copies in step): per pair of neighbouring copies, the alignment score of copy i-1
//! with copy i (in phase) less the higher of its scores with as many bases half a period on
//! (out of phase) and with copy i shuffled (the shuffle alone when the consensus resembles
//! itself half a period on), less CONTRAST a base and PAIR_BIAS a pair; the maximal runs of pairs whose contrast
//! less PAIR_BIAS a pair is MIN_Z standard deviations of background (NULL_SD per root base)
//! or more are kept.
//!
//!     rustc -O --edition 2021 bench/copy_contrast.rs -o copy_contrast
//!     copy_contrast GENOME.fa PREFIX.arrays.tsv PREFIX.monomers.tsv [MIN_PERIOD] > arrays.contrast.tsv
//!
//! GENOME.fa must be plain FASTA (decompress first). Arrays of a period below MIN_PERIOD
//! (default 50) are skipped. One row per array: its detector, period, copies, pairs, pairs
//! below the line, kept runs, bp outside them, and whether it would be split (more than one
//! run), trimmed (one run short of the array) or dropped (no run); and its interior runs of at
//! least two background copies (copies whose pairs on both sides are below the line) and their
//! bp, where splitting at background copies would cut it. A summary by detector and period
//! class goes to stderr.
use std::collections::HashMap;
use std::io::{BufRead, BufReader, Write};

const S_MATCH: i32 = 1;
const S_MISS: i32 = 1;
const S_GAP: i32 = 2;
const NEG: i32 = i32::MIN / 4;
const NB: u8 = 4;
const CONTRAST: f64 = 0.08;
const PAIR_BIAS: f64 = 2.0;
const NULL_SD: f64 = 0.9;
const MIN_Z: f64 = 3.0;

fn pair_score(x: &[u8], y: &[u8], h: usize) -> i32 {
    let (n, m) = (x.len(), y.len());
    if n == 0 || m == 0 {
        return -S_GAP * (n + m) as i32;
    }
    let h = h.max(m.div_ceil(n) + 1);
    let lo_of = |i: usize| (i * m / n).saturating_sub(h);
    let hi_of = |i: usize| (i * m / n + h).min(m);
    let mut prev = vec![NEG; 2 * h + 1];
    let mut cur = vec![NEG; 2 * h + 1];
    let (mut plo, mut phi) = (0, hi_of(0));
    for (j, v) in prev.iter_mut().enumerate().take(phi + 1) {
        *v = -S_GAP * j as i32;
    }
    for i in 1..=n {
        let (lo, hi) = (lo_of(i), hi_of(i));
        let xi = x[i - 1];
        let mut left = NEG;
        for j in lo..=hi {
            let up = if j >= plo && j <= phi { prev[j - plo] } else { NEG };
            let diag = if j > plo && j <= phi + 1 {
                prev[j - 1 - plo] + if xi == y[j - 1] && xi < NB { S_MATCH } else { -S_MISS }
            } else {
                NEG
            };
            let v = if j == 0 { -S_GAP * i as i32 } else { (up - S_GAP).max(diag).max(left - S_GAP) };
            cur[j - lo] = v;
            left = v;
        }
        std::mem::swap(&mut prev, &mut cur);
        (plo, phi) = (lo, hi);
    }
    prev[m - plo]
}

fn pair_contrast(s: &[u8], a: (usize, usize), b: (usize, usize), first: bool, last: bool, m: usize, sub: bool) -> Option<(i32, usize)> {
    let ((xa, mut xb), (mut ya, yb)) = (a, b);
    if first && xb - xa < yb - ya {
        ya = yb - (xb - xa);
    }
    if last && yb - ya < xb - xa {
        xb = xa + (yb - ya);
    }
    let ny = yb - ya;
    let c0 = if ya + m / 2 + ny <= s.len() { ya + m / 2 } else { xa.checked_sub(m / 2)? };
    if c0 + ny > s.len() {
        return None;
    }
    let h = (m / 10).clamp(4, 32);
    let x = &s[xa..xb];
    let t = shuffled(&s[ya..yb], ya as u64);
    let o = pair_score(x, &s[ya..yb], h);
    let u = pair_score(x, &t, h);
    Some((o - if sub { u } else { u.max(pair_score(x, &s[c0..c0 + ny], h)) }, ny))
}

fn shuffled(y: &[u8], seed: u64) -> Vec<u8> {
    let mut t = y.to_vec();
    let mut r = seed ^ 0x9e37_79b9_7f4a_7c15;
    for i in (1..t.len()).rev() {
        r ^= r << 13;
        r ^= r >> 7;
        r ^= r << 17;
        t.swap(i, (r % (i as u64 + 1)) as usize);
    }
    t
}

fn self_similar(c: &[u8]) -> bool {
    let m = c.len();
    let h = (m / 10).clamp(4, 32);
    let rot: Vec<u8> = c[m / 2..].iter().chain(&c[..m / 2]).copied().collect();
    2 * pair_score(c, &rot, h) >= m as i32 + pair_score(c, &shuffled(c, m as u64), h)
}

/// Ruzzo-Tompa maximal segments, as src/segment.rs.
fn max_segments(w: &[f64]) -> Vec<(usize, usize)> {
    let mut segs: Vec<(usize, usize, f64, f64)> = Vec::new();
    let mut cum = 0.0;
    for (i, &x) in w.iter().enumerate() {
        let before = cum;
        cum += x;
        if x <= 0.0 {
            continue;
        }
        let mut cur = (i, i + 1, before, cum);
        loop {
            let mut j = segs.len();
            while j > 0 && segs[j - 1].2 >= cur.2 {
                j -= 1;
            }
            if j == 0 || segs[j - 1].3 >= cur.3 {
                segs.push(cur);
                break;
            }
            cur = (segs[j - 1].0, cur.1, segs[j - 1].2, cur.3);
            segs.truncate(j - 1);
        }
    }
    segs.into_iter().map(|s| (s.0, s.1)).collect()
}

fn code(c: u8) -> u8 {
    match c {
        b'A' | b'a' => 0,
        b'C' | b'c' => 1,
        b'G' | b'g' => 2,
        b'T' | b't' => 3,
        _ => NB,
    }
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let min_period: usize = a.get(4).map_or(50, |x| x.parse().unwrap());
    // arrays: (seq, array) -> (length, period, detector, consensus like itself half a period on)
    let mut info: HashMap<(String, String), (usize, usize, String, bool)> = HashMap::new();
    let mut hdr: Vec<String> = Vec::new();
    for line in BufReader::new(std::fs::File::open(&a[2]).unwrap()).lines() {
        let line = line.unwrap();
        let f: Vec<&str> = line.split('\t').collect();
        if line.starts_with("#seq") {
            hdr = f.iter().map(|x| x.trim_start_matches('#').to_string()).collect();
            continue;
        }
        if line.starts_with('#') {
            continue;
        }
        let col = |n: &str| f[hdr.iter().position(|h| h == n).unwrap()];
        let per: usize = col("period").parse().unwrap();
        if per >= min_period {
            let cons: Vec<u8> = col("consensus").bytes().map(code).collect();
            info.insert((col("seq").to_string(), col("array").to_string()), (col("length").parse().unwrap(), per, col("detector").to_string(), self_similar(&cons)));
        }
    }
    let mut copies: HashMap<(String, String), Vec<(usize, usize)>> = HashMap::new();
    for line in BufReader::new(std::fs::File::open(&a[3]).unwrap()).lines() {
        let line = line.unwrap();
        if line.starts_with('#') {
            continue;
        }
        let f: Vec<&str> = line.split('\t').collect();
        let key = (f[0].to_string(), f[3].to_string());
        if info.contains_key(&key) {
            copies.entry(key).or_default().push((f[1].parse().unwrap(), f[2].parse().unwrap()));
        }
    }
    let mut by_seq: HashMap<String, Vec<(String, String)>> = HashMap::new();
    for k in copies.keys() {
        by_seq.entry(k.0.clone()).or_default().push(k.clone());
    }
    let out = std::io::stdout();
    let mut out = std::io::BufWriter::new(out.lock());
    writeln!(out, "seq\tarray\tdetector\tperiod\tlength\tcopies\tpairs\tpairs_below\truns\tbp_outside\tcall\tbg_runs\tbg_bp").unwrap();
    // summary: (detector, class) -> arrays, bp, split, trimmed, dropped, bp outside
    let mut sum: HashMap<(String, &str), [usize; 9]> = HashMap::new();
    let (mut name, mut seq) = (String::new(), Vec::new());
    let mut lines = BufReader::new(std::fs::File::open(&a[1]).unwrap()).lines();
    loop {
        let l = lines.next();
        let at_end = l.is_none();
        let l = l.map(|x| x.unwrap());
        if at_end || l.as_deref().is_some_and(|x| x.starts_with('>')) {
            if let Some(keys) = by_seq.get(&name) {
                for k in keys {
                    let (len, per, det, sub) = &info[k];
                    let mut cs = copies[k].clone();
                    cs.sort();
                    let n = cs.len();
                    let mut ls: Vec<usize> = cs.iter().map(|c| c.1 - c.0).collect();
                    ls.sort();
                    let m = ls[n / 2].max(2);
                    let mut w = Vec::new();
                    let mut dn = Vec::new();
                    let mut below = 0;
                    for i in 1..n {
                        let (d, ny) = pair_contrast(&seq, cs[i - 1], cs[i], i == 1, i == n - 1, m, *sub).unwrap_or((0, cs[i].1 - cs[i].0));
                        let x = d as f64 - CONTRAST * ny as f64 - PAIR_BIAS;
                        below += (x <= 0.0) as usize;
                        w.push(x);
                        dn.push((d as f64, ny as f64));
                    }
                    // interior runs of at least two background copies: copies whose pairs on
                    // both sides are below the line
                    let (mut bg_runs, mut bg_bp, mut j) = (0, 0, 1);
                    while j + 1 < n {
                        if w[j - 1] <= 0.0 && w[j] <= 0.0 {
                            let j0 = j;
                            while j + 1 < n && w[j - 1] <= 0.0 && w[j] <= 0.0 {
                                j += 1;
                            }
                            if j - j0 >= 2 {
                                bg_runs += 1;
                                bg_bp += cs[j - 1].1 - cs[j0].0;
                            }
                        } else {
                            j += 1;
                        }
                    }
                    let runs: Vec<(usize, usize)> =
                        max_segments(&w)
                            .into_iter()
                            .filter(|&(s, e)| {
                                let (sd, sn) = dn[s..e].iter().fold((0.0, 0.0), |(sd, sn), &(d, ny)| (sd + d - PAIR_BIAS, sn + ny));
                                sd >= MIN_Z * NULL_SD * f64::sqrt(sn)
                            })
                            .collect();
                    let kept: usize = runs.iter().map(|&(s, e)| cs[e].1 - cs[s].0).sum();
                    let span = cs[n - 1].1 - cs[0].0;
                    let outside = span.saturating_sub(kept);
                    let call = if runs.is_empty() {
                        "dropped"
                    } else if runs.len() > 1 {
                        "split"
                    } else if outside > 0 {
                        "trimmed"
                    } else {
                        "kept"
                    };
                    writeln!(out, "{}\t{}\t{det}\t{per}\t{len}\t{n}\t{}\t{below}\t{}\t{outside}\t{call}\t{bg_runs}\t{bg_bp}", k.0, k.1, n - 1, runs.len()).unwrap();
                    let class = if *per < 500 { "p50-499" } else { "p>=500" };
                    let e = sum.entry((det.clone(), class)).or_default();
                    e[0] += 1;
                    e[1] += len;
                    e[2] += (call == "split") as usize;
                    e[3] += (call == "trimmed") as usize;
                    e[4] += (call == "dropped") as usize;
                    e[5] += outside;
                    e[6] += (bg_runs > 0) as usize;
                    e[7] += bg_runs;
                    e[8] += bg_bp;
                }
            }
            if at_end {
                break;
            }
            name = l.unwrap()[1..].split_whitespace().next().unwrap_or("").to_string();
            seq.clear();
        } else {
            seq.extend(l.unwrap().bytes().filter(|c| !c.is_ascii_whitespace()).map(code));
        }
    }
    let mut keys: Vec<_> = sum.keys().cloned().collect();
    keys.sort();
    eprintln!("detector\tperiod\tarrays\tbp\tsplit\ttrimmed\tdropped\tbp_outside_runs\tarrays_with_bg_runs\tbg_runs\tbg_bp");
    for k in keys {
        let e = sum[&k];
        eprintln!("{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}", k.0, k.1, e[0], e[1], e[2], e[3], e[4], e[5], e[6], e[7], e[8]);
    }
}
