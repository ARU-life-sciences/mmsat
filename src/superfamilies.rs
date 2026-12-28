//! Superfamilies: families that are one satellite at different lengths
//! (`mmsat find --superfamilies`, [`crate::Analyses::superfamilies`]).
//!
//! `find` puts arrays in one family when their consensuses are 0.7 alike
//! and of lengths within a ratio of 1.3. The same satellite can then make
//! several families: an array whose monomer types are about 20% or more
//! apart is called at its higher-order repeat unit of k monomers, and one
//! whose monomer's two halves are alike enough at half a monomer. In human
//! CHM13 families of 7 and 13 alpha-satellite monomers join the 171 bp
//! family; across the seven T2T primates, `mmsat compare` joins families
//! of 80 and 87 bp (half a monomer), 340 bp (two) and 2,053 bp (twelve) to
//! it.
//!
//! A superfamily is a founder family and the families that join it, by the
//! rule `mmsat compare` joins families at a multiple or fraction of
//! another's length ([`crate::compare`], same code). Largest family first,
//! a family of [`SuperfamilyParams::min_unit`] to
//! [`SuperfamilyParams::max_unit`] bp joins a larger family:
//! - at k times its length (k ≥ 2, within
//!   [`SuperfamilyParams::max_len_diff`] of k times) when its consensus
//!   matches the larger consensus repeated k times at
//!   [`SuperfamilyParams::min_identity`] or more (exact circular edit
//!   distance over every rotation and both strands);
//! - at 1/k of its length when its own arrays read as the larger
//!   consensus: of its eight largest arrays of its own unit, those whose
//!   middle (4,000 bp, or two lengths of the larger consensus if more)
//!   aligns to that consensus read circularly at that identity, and at
//!   least as well as to the family's own, hold half their bases or more.
//!   (A fraction's consensus blends the parts of the monomer its copies
//!   alternate between, so it is not compared repeated.)
//!
//! A family joins the candidate it fits best (multiples before fractions,
//! then fewer differences per base) that has not itself joined another: so
//! every member is linked to its founder directly, and loosely similar
//! families cannot chain into one superfamily. The founder is the largest
//! family (by total length) of its superfamily. Candidates come from shared
//! k-mers (at most 32 per family).
//!
//! Families of two units that are not a multiple of one another (HOR units
//! of 12 and 16 monomers, say) are linked only through a founder at the
//! monomer, when that is the largest; families of under 50 bp (short
//! satellites, microsatellites) are left alone, as `find` already groups
//! short arrays by their exact unit. The arrays and families never change.

use crate::array::Array;
use crate::family::Family;
use crate::multiples::{self, FRACTION_ARRAYS, FoldParams, Stretch};
use crate::packed::Packed;

pub use crate::multiples::Multiple;

/// Settings for [`crate::Analyses::superfamilies`].
#[derive(Clone, Debug)]
pub struct SuperfamilyParams {
    /// Lowest identity, 1 − circular edit distance / longer length, of a
    /// family's consensus to a larger one repeated k times (a multiple),
    /// and of a fraction's arrays to the larger consensus (default 0.7, as
    /// for arrays to share a family).
    pub min_identity: f64,
    /// Largest difference in length from k times the larger consensus (or
    /// 1/k of it), as a fraction of the joined family's side: its
    /// consensus, or that repeated k times (default 0.15).
    pub max_len_diff: f64,
    /// Families with shorter consensuses neither join nor are joined
    /// (default 50 bp).
    pub min_unit: usize,
    /// Nor with longer ones (default 10,000 bp, `find`'s longest period).
    pub max_unit: usize,
}

impl Default for SuperfamilyParams {
    fn default() -> Self {
        Self { min_identity: 0.7, max_len_diff: 0.15, min_unit: 50, max_unit: 10_000 }
    }
}

/// A family's place in its superfamily ([`crate::Report::superfamilies`]).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Superfamily {
    /// The superfamily's founder (index into [`crate::Report::families`]):
    /// the family itself for the founder.
    pub founder: usize,
    /// The family's unit against the founder's consensus:
    /// [`Multiple::ONE`] for the founder, [`Multiple::Times`]`(k)` for k
    /// times its length (a unit of k monomers), [`Multiple::Part`]`(k)` for
    /// 1/k of it.
    pub relation: Multiple,
    /// True when the family's consensus matches the founder's on the same
    /// strand.
    pub strand: bool,
    /// Identity (1 − circular edit distance / longer length) of the
    /// family's consensus to the founder's repeated k times (a multiple),
    /// or of its consensus repeated k times to the founder's (a fraction;
    /// which may be below [`SuperfamilyParams::min_identity`]: fractions
    /// join by their arrays); 1 for the founder.
    pub identity: f64,
    /// For a fraction: identity of its arrays to the founder's consensus,
    /// 1 − edits / bases read, summed over the arrays read that fit.
    pub array_identity: Option<f64>,
}

/// Each family's superfamily, parallel to `families` (largest first, as
/// `find` numbers them): `None` for a family in none (no other family
/// joined it, and it joined none). `bases` are the arrays' bases, parallel
/// to `arrays`.
pub(crate) fn find(arrays: &[Array], families: &[Family], bases: &[Packed], sp: &SuperfamilyParams) -> Vec<Option<Superfamily>> {
    let fp = FoldParams { min_identity: sp.min_identity, max_len_diff: sp.max_len_diff, min_unit: sp.min_unit, max_unit: sp.max_unit };
    let cons: Vec<&[u8]> = families.iter().map(|f| f.consensus.as_slice()).collect();
    // a family's largest arrays whose own unit is its length (within the
    // window; a family may hold arrays of a unit up to 1.3 times as long or
    // short, which say nothing of its consensus), largest first (ties to
    // the earlier sequence and start), each on the family's strand; only
    // their middles are kept
    let stretches = |j: usize| -> Vec<Stretch> {
        let f = &families[j];
        let lc = f.consensus.len();
        f.members
            .iter()
            .filter(|&&ai| {
                let a = &arrays[ai];
                a.consensus.len().abs_diff(lc) as f64 <= sp.max_len_diff * lc as f64 + 1e-9 && bases[ai].len() == a.len()
            })
            .take(FRACTION_ARRAYS)
            .map(|&ai| {
                let mut codes = Vec::new();
                bases[ai].unpack_into(&mut codes);
                Stretch::new(codes, arrays[ai].strand, sp.max_unit)
            })
            .collect()
    };
    let (host_of, st) = multiples::find_hosts(&cons, &fp, stretches);
    crate::timing::timing!(
        "superfamilies: {} candidate pairs in {:.2}s; fits in {:.2}s: {} by consensus ({:.2}s of threads), {} by arrays ({:.2}s)",
        st.pairs,
        st.cands_s,
        st.fits_s,
        st.by_cons.0,
        st.by_cons.1,
        st.by_arrays.0,
        st.by_arrays.1
    );
    let mut out: Vec<Option<Superfamily>> = vec![None; families.len()];
    for (j, x) in host_of.iter().enumerate() {
        let Some((h, join)) = x else { continue };
        out[j] = Some(Superfamily {
            founder: *h,
            relation: join.fold.multiple,
            strand: join.fold.strand,
            identity: join.fold.identity(),
            array_identity: join.arrays.map(|(c, l)| 1.0 - c as f64 / l.max(1) as f64),
        });
        out[*h].get_or_insert(Superfamily { founder: *h, relation: Multiple::ONE, strand: true, identity: 1.0, array_identity: None });
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Params, Sequence, find_arrays};

    struct Rng(u64);
    impl Rng {
        fn next(&mut self) -> u64 {
            self.0 ^= self.0 << 13;
            self.0 ^= self.0 >> 7;
            self.0 ^= self.0 << 17;
            self.0
        }
        fn seq(&mut self, n: usize) -> Vec<u8> {
            (0..n).map(|_| b"ACGT"[(self.next() % 4) as usize]).collect()
        }
        fn near(&mut self, s: &[u8], pct: u64) -> Vec<u8> {
            s.iter().map(|&b| if self.next() % 100 < pct { b"ACGT"[(self.next() % 4) as usize] } else { b }).collect()
        }
    }

    /// A family at half the monomer joins the monomer's family by its
    /// arrays: three arrays of a 171 bp monomer and a fourth, which `find`
    /// puts in their family, taken out into a family of its own at half the
    /// monomer's consensus (as `find` makes when an array is called at half
    /// a monomer). When the array keeps its monomer unit (an array of
    /// another unit in a family of half its length) it is not read, and the
    /// family joins nothing.
    #[test]
    fn a_family_at_half_the_monomer_joins_by_its_arrays() {
        let mut g = Rng(0x4a1f);
        let m = g.seq(171);
        let mut chrom = |n: usize| -> Vec<u8> {
            let v = g.near(&m, 3);
            let mut s = g.seq(3000);
            for _ in 0..n {
                let c = g.near(&v, 2);
                s.extend(c);
            }
            s.extend(g.seq(3000));
            s
        };
        let seqs: Vec<Sequence> = [("m1", 60), ("m2", 60), ("m3", 60), ("half", 80)]
            .into_iter()
            .map(|(name, n)| Sequence::from_ascii(name, &chrom(n)))
            .collect();
        let r = find_arrays(&seqs, &Params::default());
        let bases: Vec<Packed> = r.arrays.iter().map(|a| Packed::new(&seqs[a.seq].codes[a.start..a.end])).collect();
        let ai = r.arrays.iter().position(|a| r.seq_name(a) == "half").expect("the fourth array");
        let mono = r.arrays[ai].family;
        assert_eq!(r.families.len(), 1, "one family to start with");
        let run = |recut: bool| {
            let (mut arrays, mut families) = (r.arrays.clone(), r.families.clone());
            let f = &mut families[mono];
            f.members.retain(|&x| x != ai);
            f.total_bp -= arrays[ai].len();
            let half = f.consensus[..f.consensus.len() / 2].to_vec();
            let a = &mut arrays[ai];
            if recut {
                a.consensus.truncate(a.consensus.len() / 2);
            }
            a.family = families.len();
            families.push(Family { consensus: half, members: vec![ai], total_bp: a.len(), n_seqs: 1 });
            find(&arrays, &families, &bases, &SuperfamilyParams::default())
        };
        let sf = run(true);
        let h = sf[1].expect("the half family joins");
        assert_eq!((h.founder, h.relation), (mono, Multiple::Part(2)), "{h:?}");
        assert!(h.array_identity.is_some_and(|x| x > 0.9), "{h:?}");
        assert_eq!(sf[mono].map(|s| (s.founder, s.relation)), Some((mono, Multiple::ONE)));
        assert_eq!(run(false), [None, None]);
    }
}
