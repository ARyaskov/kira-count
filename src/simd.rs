//! Interval-overlap filtering: portable scalar reference plus
//! runtime-detected SIMD paths.
//!
//! Portability contract: no target features are enabled at compile time
//! (no `-C target-feature` and no feature-gated build), so a portable
//! binary starts and runs on any x86-64 host without AVX2 and any
//! aarch64 host; SIMD is selected only through runtime detection in
//! [`dispatch_filter_overlaps`].
//!
//! The AVX2 path uses SIGNED 64-bit compares (`_mm256_cmpgt_epi64`), so
//! any coordinate at or above `i64::MAX` (legal in the crate's unsigned
//! [`Interval`]) falls back to the scalar path, where comparisons are
//! unsigned and exact.
//!
//! NEON path: compiled for aarch64 targets but NOT measured on this host
//! (x86-64); aarch64 NEON compares u64 lanes unsigned and needs no
//! fallback guard.
//!
//! No performance numbers are claimed anywhere in this module: no
//! speedup was measured on this host. The scalar reference is used
//! directly for small candidate sets, where vector setup typically
//! outweighs the compare work (heuristic threshold, not measured).

use crate::interval::Interval;

/// Available compute backend for this process.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Backend {
    /// Portable scalar reference.
    Scalar,
    /// AVX2 detected at runtime (x86-64 only).
    Avx2,
    /// NEON (aarch64 only; baseline on that architecture).
    Neon,
}

/// Detects the backend once per call. x86-64 uses runtime feature
/// detection; aarch64 NEON is architectural (always present).
pub fn backend() -> Backend {
    #[cfg(target_arch = "x86_64")]
    {
        if std::arch::is_x86_feature_detected!("avx2") {
            Backend::Avx2
        } else {
            Backend::Scalar
        }
    }
    #[cfg(target_arch = "aarch64")]
    {
        if std::arch::is_aarch64_feature_detected!("neon") {
            Backend::Neon
        } else {
            Backend::Scalar
        }
    }
    #[cfg(not(any(target_arch = "x86_64", target_arch = "aarch64")))]
    {
        Backend::Scalar
    }
}

/// Stable name of [`backend`] (`"scalar"`, `"avx2"`, `"neon"`).
pub fn backend_name() -> &'static str {
    match backend() {
        Backend::Scalar => "scalar",
        Backend::Avx2 => "avx2",
        Backend::Neon => "neon",
    }
}

/// Scalar reference: clears `out` and appends the indices of all
/// intervals overlapping `q`. Used directly for small candidate sets and
/// as the correctness oracle for the SIMD paths.
pub fn filter_overlaps(intervals: &[Interval], q: Interval, out: &mut Vec<u32>) {
    out.clear();
    for (index, interval) in intervals.iter().enumerate() {
        if interval.overlaps(&q) {
            out.push(index as u32);
        }
    }
}

/// Whether every coordinate involved fits the SIGNED 64-bit compares the
/// AVX2 path performs. Coordinates at or above `i64::MAX` would wrap to
/// negative when reinterpreted as `i64` and compare incorrectly.
#[cfg(target_arch = "x86_64")]
fn signed_comparable(intervals: &[Interval], q: &Interval) -> bool {
    let fits = |value: u64| value < i64::MAX as u64;
    fits(q.start)
        && fits(q.end)
        && intervals
            .iter()
            .all(|interval| fits(interval.start) && fits(interval.end))
}

/// AVX2 path: 4 lanes of signed 64-bit `start < q.end` and
/// `end > q.start` compares per chunk. Requires ALL coordinates below
/// `i64::MAX` (checked by the dispatcher) because the intrinsics are
/// signed.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn filter_overlaps_avx2(intervals: &[Interval], q: Interval, out: &mut Vec<u32>) {
    use std::arch::x86_64::{
        __m256i, _mm256_and_si256, _mm256_castsi256_pd, _mm256_cmpgt_epi64, _mm256_loadu_si256,
        _mm256_movemask_pd, _mm256_set1_epi64x,
    };
    out.clear();
    let q_start = _mm256_set1_epi64x(q.start as i64);
    let q_end = _mm256_set1_epi64x(q.end as i64);
    let (chunks, remainder) = intervals.as_chunks::<4>();
    for (chunk_index, chunk) in chunks.iter().enumerate() {
        // Interval has no guaranteed memory layout, so lanes are gathered
        // into dense arrays before the unaligned loads.
        let starts = [
            chunk[0].start,
            chunk[1].start,
            chunk[2].start,
            chunk[3].start,
        ];
        let ends = [chunk[0].end, chunk[1].end, chunk[2].end, chunk[3].end];
        // SAFETY: the AVX2 intrinsics require the `avx2` target feature,
        // which is enabled on this function and was runtime-verified by
        // the only caller (`dispatch_filter_overlaps`). Both loads read
        // full 32-byte stack arrays of four u64 lanes via unaligned
        // loads, in bounds by construction.
        unsafe {
            let start_lanes = _mm256_loadu_si256(starts.as_ptr().cast::<__m256i>());
            let end_lanes = _mm256_loadu_si256(ends.as_ptr().cast::<__m256i>());
            // start < q.end AND end > q.start (signed compares).
            let mask = _mm256_and_si256(
                _mm256_cmpgt_epi64(q_end, start_lanes),
                _mm256_cmpgt_epi64(end_lanes, q_start),
            );
            // The sign bit of each f64 lane reinterprets the all-ones
            // i64 mask.
            let mask = _mm256_movemask_pd(_mm256_castsi256_pd(mask)) as u32;
            for lane in 0..4 {
                if mask & (1 << lane) != 0 {
                    out.push((chunk_index * 4 + lane) as u32);
                }
            }
        }
    }
    let base = chunks.len() * 4;
    for (index, interval) in remainder.iter().enumerate() {
        if interval.overlaps(&q) {
            out.push((base + index) as u32);
        }
    }
}

/// NEON path: 2 lanes of unsigned 64-bit compares per chunk. Compiled for
/// aarch64 targets only and NOT measured on this host.
#[cfg(target_arch = "aarch64")]
#[target_feature(enable = "neon")]
unsafe fn filter_overlaps_neon(intervals: &[Interval], q: Interval, out: &mut Vec<u32>) {
    use std::arch::aarch64::{
        vandq_u64, vcgtq_u64, vcltq_u64, vdupq_n_u64, vgetq_lane_u64, vld1q_u64,
    };
    out.clear();
    let q_start = vdupq_n_u64(q.start);
    let q_end = vdupq_n_u64(q.end);
    let (chunks, remainder) = intervals.as_chunks::<2>();
    for (chunk_index, chunk) in chunks.iter().enumerate() {
        let starts = [chunk[0].start, chunk[1].start];
        let ends = [chunk[0].end, chunk[1].end];
        // SAFETY: NEON is baseline on aarch64 and this function is only
        // called after runtime confirmation; both loads read full 16-byte
        // stack arrays of two u64 lanes, in bounds by construction.
        unsafe {
            let start_lanes = vld1q_u64(starts.as_ptr());
            let end_lanes = vld1q_u64(ends.as_ptr());
            // start < q.end AND end > q.start (unsigned compares).
            let mask = vandq_u64(vcltq_u64(start_lanes, q_end), vcgtq_u64(end_lanes, q_start));
            let lanes = [vgetq_lane_u64::<0>(mask), vgetq_lane_u64::<1>(mask)];
            for (lane, bits) in lanes.into_iter().enumerate() {
                if bits & 1 == 1 {
                    out.push((chunk_index * 2 + lane) as u32);
                }
            }
        }
    }
    let base = chunks.len() * 2;
    for (index, interval) in remainder.iter().enumerate() {
        if interval.overlaps(&q) {
            out.push((base + index) as u32);
        }
    }
}

/// Clears `out` and appends the indices of all intervals overlapping `q`,
/// choosing the scalar path for small candidate sets and the
/// runtime-detected SIMD path otherwise.
pub fn dispatch_filter_overlaps(intervals: &[Interval], q: Interval, out: &mut Vec<u32>) {
    // Small sets: vector setup typically outweighs the compare work
    // (heuristic threshold, not measured).
    const SIMD_MIN: usize = 64;
    if intervals.len() < SIMD_MIN {
        filter_overlaps(intervals, q, out);
        return;
    }
    #[cfg(target_arch = "x86_64")]
    if backend() == Backend::Avx2 && signed_comparable(intervals, &q) {
        // SAFETY: `avx2` was just detected at runtime; the signed-compare
        // coordinate guard above is the documented precondition of the
        // function.
        unsafe {
            filter_overlaps_avx2(intervals, q, out);
        }
        return;
    }
    #[cfg(target_arch = "aarch64")]
    if backend() == Backend::Neon {
        // SAFETY: `neon` was just confirmed by runtime detection; the
        // NEON path compares unsigned and has no coordinate guard.
        unsafe {
            filter_overlaps_neon(intervals, q, out);
        }
        return;
    }
    filter_overlaps(intervals, q, out);
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Deterministic LCG for fixed-seed randomized fixtures.
    struct Lcg(u64);

    impl Lcg {
        fn next(&mut self) -> u64 {
            self.0 = self
                .0
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            self.0 >> 33
        }

        fn below(&mut self, bound: u64) -> u64 {
            self.next() % bound
        }
    }

    #[test]
    fn backend_detection_is_consistent() {
        let detected = backend();
        let name = backend_name();
        assert_eq!(
            name,
            match detected {
                Backend::Scalar => "scalar",
                Backend::Avx2 => "avx2",
                Backend::Neon => "neon",
            }
        );
        // Portable binaries must start without compile-time features:
        // the value comes from runtime detection only.
        #[cfg(target_arch = "x86_64")]
        assert!(matches!(detected, Backend::Avx2 | Backend::Scalar));
    }

    #[test]
    fn empty_input_yields_empty_output() {
        let mut out = vec![9u32; 3]; // must be cleared, not appended to
        filter_overlaps(&[], Interval { start: 0, end: 10 }, &mut out);
        assert!(out.is_empty());
        dispatch_filter_overlaps(&[], Interval { start: 0, end: 10 }, &mut out);
        assert!(out.is_empty());
    }

    #[test]
    fn small_set_fast_path_matches_expectation() {
        let intervals = vec![
            Interval { start: 0, end: 5 },
            Interval { start: 10, end: 20 },
            Interval { start: 5, end: 8 },
        ];
        let mut out = Vec::new();
        // Below the SIMD threshold: scalar fast path.
        dispatch_filter_overlaps(&intervals, Interval { start: 4, end: 11 }, &mut out);
        assert_eq!(out, vec![0, 1, 2]);
        filter_overlaps(
            &intervals,
            Interval {
                start: 100,
                end: 200,
            },
            &mut out,
        );
        assert!(out.is_empty());
    }

    #[test]
    fn scalar_and_avx2_agree_on_randomized_sets() {
        let mut rng = Lcg(0x5EED_2026_1201);
        for case in 0..20 {
            // Lengths cross the dispatch threshold and leave a tail
            // (n % 4 != 0) so the AVX2 remainder path is exercised too.
            let n = 65 + rng.below(200) as usize;
            let intervals: Vec<Interval> = (0..n)
                .map(|_| {
                    let start = rng.below(10_000);
                    Interval {
                        start,
                        end: start + 1 + rng.below(100),
                    }
                })
                .collect();
            for _ in 0..5 {
                let start = rng.below(10_000);
                let q = Interval {
                    start,
                    end: start + 1 + rng.below(200),
                };
                let mut expected = Vec::new();
                filter_overlaps(&intervals, q, &mut expected);
                let mut dispatched = Vec::new();
                dispatch_filter_overlaps(&intervals, q, &mut dispatched);
                assert_eq!(dispatched, expected, "dispatch case {case} q {q:?}");

                #[cfg(target_arch = "x86_64")]
                if std::arch::is_x86_feature_detected!("avx2") {
                    let mut avx2_out = Vec::new();
                    // SAFETY: avx2 was just detected at runtime on this
                    // host; coordinates are far below i64::MAX.
                    unsafe {
                        filter_overlaps_avx2(&intervals, q, &mut avx2_out);
                    }
                    assert_eq!(avx2_out, expected, "avx2 case {case} q {q:?}");
                }
            }
        }
    }

    #[test]
    fn huge_coordinates_fall_back_to_scalar() {
        let intervals = vec![
            Interval { start: 0, end: 100 },
            Interval {
                start: u64::MAX - 3,
                end: u64::MAX,
            },
            Interval {
                start: u64::MAX - 100,
                end: u64::MAX - 90,
            },
        ];
        let q = Interval {
            start: u64::MAX - 5,
            end: u64::MAX - 1,
        };
        let mut expected = Vec::new();
        filter_overlaps(&intervals, q, &mut expected);
        assert_eq!(expected, vec![1]);
        let mut out = Vec::new();
        dispatch_filter_overlaps(&intervals, q, &mut out);
        assert_eq!(out, expected, "huge coordinates must fall back exactly");
    }
}
