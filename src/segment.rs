//! All maximal scoring subsequences (Ruzzo & Tompa 1999).

/// Returns the maximal-scoring segments of `scores` as half-open index
/// ranges, in order. Each has a positive total, and no segment can be
/// extended or merged with a neighbour to score more.
pub fn max_segments(scores: &[f64]) -> Vec<(usize, usize)> {
    struct Seg {
        start: usize,
        end: usize,
        l: f64, // cumulative score before start
        r: f64, // cumulative score at end
    }
    let mut segs: Vec<Seg> = Vec::new();
    let mut cum = 0.0f64;
    for (i, &s) in scores.iter().enumerate() {
        let before = cum;
        cum += s;
        if s <= 0.0 {
            continue;
        }
        let mut cur = Seg { start: i, end: i + 1, l: before, r: cum };
        loop {
            let j = segs.iter().rposition(|g| g.l < cur.l);
            match j {
                None => {
                    segs.push(cur);
                    break;
                }
                Some(j) => {
                    if segs[j].r >= cur.r {
                        segs.push(cur);
                        break;
                    }
                    let (start, l) = (segs[j].start, segs[j].l);
                    segs.truncate(j);
                    cur = Seg { start, end: cur.end, l, r: cur.r };
                }
            }
        }
    }
    segs.into_iter().map(|g| (g.start, g.end)).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ruzzo_tompa_example() {
        // the paper's example: 4,-5,3,-3,1,2,-2,2,-2,1,5
        let s = [4.0, -5.0, 3.0, -3.0, 1.0, 2.0, -2.0, 2.0, -2.0, 1.0, 5.0];
        assert_eq!(max_segments(&s), vec![(0, 1), (2, 3), (4, 11)]);
    }

    #[test]
    fn split_by_deep_dip() {
        let mut s = vec![1.0; 10];
        s.extend(vec![-3.0; 10]);
        s.extend(vec![1.0; 5]);
        assert_eq!(max_segments(&s), vec![(0, 10), (20, 25)]);
        // a shallow dip is bridged
        let mut s = vec![1.0; 10];
        s.push(-2.0);
        s.extend(vec![1.0; 10]);
        assert_eq!(max_segments(&s), vec![(0, 21)]);
    }
}
