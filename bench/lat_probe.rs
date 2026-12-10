// Latency of AVX2 ops on this CPU: a loop of 8 dependent copies of one instruction (inline asm, so
// nothing is folded away), in ns and in cycles (vpaddd = 1). Build: rustc -O -C target-cpu=x86-64-v3
// lat_probe.rs; run it on a compute node (bq). On EPYC 7713: vpermd 8.5 cycles, vpermq 6.5,
// vperm2i128 3.8, in-lane shuffles and blends 1.
use std::arch::asm;
use std::arch::x86_64::*;
use std::time::Instant;
const N: u64 = 20_000_000;
macro_rules! lat {
    ($ins:literal) => {{
        let mut x: __m256i = unsafe { _mm256_set1_epi32(1) };
        let k: __m256i = unsafe { _mm256_setr_epi32(0, 0, 1, 2, 3, 4, 5, 6) };
        let mut n = N;
        let t = Instant::now();
        unsafe {
            asm!("2:", $ins, $ins, $ins, $ins, $ins, $ins, $ins, $ins, "/* {k} */", "dec {n}", "jnz 2b",
                 x = inout(ymm_reg) x, k = in(ymm_reg) k, n = inout(reg) n, options(nostack));
        }
        std::hint::black_box((x, n));
        t.elapsed().as_secs_f64() / (8 * N) as f64 * 1e9
    }};
}
fn main() {
    let add = lat!("vpaddd {x}, {x}, {k}");
    let r = |name: &str, ns: f64| println!("{name:12} {ns:.3} ns  {:.1} cycles", ns / add);
    r("vpaddd", add);
    r("vpmaxsd", lat!("vpmaxsd {x}, {x}, {k}"));
    r("vpermd", lat!("vpermd {x}, {k}, {x}"));
    r("vpermq", lat!("vpermq {x}, {x}, 0x93"));
    r("vperm2i128", lat!("vperm2i128 {x}, {x}, {x}, 0x01"));
    r("vpshufd", lat!("vpshufd {x}, {x}, 0x93"));
    r("vpslldq", lat!("vpslldq {x}, {x}, 4"));
    r("vpalignr", lat!("vpalignr {x}, {x}, {k}, 12"));
    r("vpblendd", lat!("vpblendd {x}, {x}, {k}, 1"));
    r("vpblendvb", lat!("vpblendvb {x}, {x}, {k}, {k}"));
    r("vpcmpgtd", lat!("vpcmpgtd {x}, {x}, {k}"));
    r("vpshufb", lat!("vpshufb {x}, {x}, {k}"));
}
