# Algorithms

The data structures and algorithms actually implemented in this crate, with their costs.
Where a cost is stated, it is the analytic bound of the implementation shown; no performance
was measured on real workloads (see the Status section of README.md).

## 1. Elementary-interval (breakpoint) set operations

`interval::resolve_mode` computes which features a read hits under the three standard modes
without per-base iteration.

**Construction.** Let `R = {r_1..r_k}` be the read's aligned blocks and, for each feature
`i`, `F_i = {s_1..s_m}` its annotated segments (an exon list merged across isoforms and
chromosomes). Take the sorted, deduplicated set of all endpoints

```
B = sort_unique({ start(r), end(r) for r in R } ∪ { start(s), end(s) for s in F_i, all i })
```

Consecutive boundaries `(b_j, b_{j+1})` form *elementary intervals* `e_j`. Because every
block and segment boundary is a breakpoint, each elementary interval lies entirely inside or
entirely outside every block and every segment.

**Formal definitions.** Let `S(e) = { i : ∃ segment of feature i covering e }` and
`E_read = { e : some block of R covers e }` (the elementary intervals covered by the read).
Then:

* **Union**: `∪_{e ∈ E_read} S(e)` — any feature covering at least one read-covered base.
* **IntersectionStrict**: `∩_{e ∈ E_read} S(e)` — the intersection over all read-covered
  elementary intervals; if any `S(e)` is empty the result is empty, so the read must be
  covered by the same features everywhere it is covered.
* **IntersectionNonempty**: `∩_{e ∈ E_read, S(e) ≠ ∅} S(e)` — positions outside all features
  are ignored; empty when no covered position has a feature.

**Cost.** With `p = 2·(k + Σ m_i)` breakpoints, construction is `O(p log p)`; the sweep
touches each elementary interval once and, for each, tests membership of every candidate
block/segment linearly, giving `O(p·(k + Σ m_i))` in the worst case for the implementation
in `resolve_mode`. The result is a sorted, deduplicated list of feature ids. Reads without
blocks return empty.

These set operations run **over annotated segments, not per reference base** — the number of
elementary intervals is bounded by breakpoints, not by read/genome length.

## 2. Feature index: sorted intervals + prefix-max-end query

`index::FeatureIndex` stores, per chromosome, parallel arrays `starts`, `ends`, `fids` of
block entries sorted by `(start, end, feature_id)`, plus `prefix_max_end[i]` = maximum `end`
over entries `0..=i` (nondecreasing by construction).

**Query** (a candidate lookup for interval `q`): binary search for the first entry with
`start >= q.start`; scan left while `prefix_max_end[j] >= q.start` to find the earliest entry
that can still overlap `q`; scan right while `starts[i] < q.end`, keeping entries that
actually overlap. The prefix maximum prunes whole prefixes whose every entry ends before
`q.start`, so the scan visits only entries whose *ancestor range* can overlap `q`.

**Cost.** `O(log n)` to locate plus `O(t)` for the `t` entries in the overlap range. Memory
is `3·n` machine words of entries + `n` words of prefix maxima per chromosome (plus the
shared interned name vectors). Identical block lists of the same feature on the same
chromosome are deduplicated; different block lists (isoforms) coalesce into one merged
segment list per feature.

The `.kci` file adds a **bin index** (default bin size 16,384): per chromosome, the index of
the first entry whose start lies in or after each bin, at most one stored bin per entry. It
narrows the search to a chromosome sub-range; readers clamp positions beyond the last stored
bin.

## 3. External hash partitioning (fragment grouping)

`pairing` groups records by QNAME. For `--order pos` and `--order unsorted` (mates may be far
apart or unknown), memory is bounded by **hash partitioning**:

1. **Pass 1 (write).** Every record is encoded as a length-prefixed frame (`u32` payload
   length + payload, little-endian; payload sanity cap 64 MiB so a corrupt length cannot
   trigger a huge allocation) and appended to one of **64 temporary files** selected by
   `fnv1a(QNAME) mod 64`. All records with the same QNAME land in the same partition.
2. **Pass 2 (read).** Each partition is loaded one at a time into a
   `HashMap<QNAME, Vec<AlignmentRecord>>`; groups are emitted in sorted-QNAME order; the map
   is dropped before the next partition is loaded.

**Bounded memory.** Peak working set is the largest partition plus one in-memory map; the
`--memory-limit` value caps each partition's buffer. Nothing is discarded: `record_counts()`
reports records read vs placed into fragments and the two must be equal after a full drain,
otherwise a warning is recorded. Orphans, cross-chromosome pairs and unmapped mates group by
QNAME exactly like any other record; TLEN is never substituted for mate alignment blocks.

**Cost.** Two sequential I/O passes (`O(N)` records written + read), `O(1)` partition
routing per record, `O(P log P)` sort per partition for ordered emission. For
`--order name` groups stream one at a time while an exact set checks whether a name has
appeared before. If that set exceeds its budget or detects a reopened group, a file input
is retried with external grouping. Alignment-unit counting streams without grouping.

## 4. Fixed-point fractional accumulation (i128, SCALE = 1e9)

All weights are fixed-point integers: `1.0 == SCALE = 1_000_000_000` stored in `i128`.

* A unit assigned to `n` distinct features with alignment multiplicity `nh` gets the
  **multiplicative weight** `SCALE / n` under HTSeq `--nonunique fraction` (the `NH` tag
  does not divide), and `SCALE / (n · nh)` under the featureCounts-style `--fraction` path.
* The division is exact only when `n · nh` divides `SCALE`; otherwise the remainder is
  dropped (truncation), which biases totals downward by at most one count unit. There is no
  floating-point renormalization.
* `Counter` keeps two vectors: `integer: Vec<u64>` for full-weight (`== SCALE`)
  contributions and `fractional: Vec<i128>` for partial weights. Totals are
  `integer·SCALE + fractional`, rendered by `fmt_fixed` as an exact decimal with trailing
  zeros trimmed (no floating point anywhere in formatting).

**Why order-independent.** Integer addition in `i128` is associative, commutative and exact;
there is no rounding at accumulate time and no intermediate float. Which thread adds which
weight therefore cannot change the sum, so per-worker counters can be merged in any order
with identical results (they are merged in fixed worker-index order anyway, for
reproducible warning ordering). Floating-point accumulation would reintroduce order
dependence; that is exactly what the design avoids.

**Scale limits.** `SCALE` = 1e9 supports weights down to 1e-9; `i128` overflow is not
reachable for realistic count magnitudes (≈1.7e38 headroom). The trade-off: weights finer
than 1e-9 truncate to zero — one more reason totals can round below the assigned-unit sum.

## 5. FNV-1a fingerprints

`fnv1a(bytes)`: 64-bit FNV-1a, offset basis `0xcbf29ce484222325`, prime
`0x00000100000001b3`, wrapping multiply — stable across runs and platforms, no dependency.
Used in two places:

* **Pairing partitioning** (`pairing`): `fnv1a(QNAME) mod 64` routes records to partitions.
* **KCI index integrity** (`kci`): the *content fingerprint* is FNV-1a 64 over the canonical
  serialization `tag u32 ‖ length u64 ‖ payload` of every section in ascending tag order —
  i.e. over the normalized derived index content, recomputable from the file itself; the
  *params fingerprint* covers the build parameters (`feature_type`, `group_by`, `format`).
  `validate --index` recomputes and compares these; per-section CRC32 is checked on load.
* The annotation source used for a count run is also fingerprinted (`kci-<hex>` for index
  input, a file hash for direct annotation) and reported with the run.

FNV-1a is a checksum/fingerprint, not a cryptographic hash; collision resistance is that of
plain FNV-1a 64.

## 6. AVX2 overlap filtering with a signed-64 guard and scalar fallback

`simd::dispatch_filter_overlaps` filters candidate intervals that overlap a query interval,
per read block:

* **Portable scalar** `filter_overlaps` is the correctness oracle and is used directly for
  small candidate sets (`< 64` intervals — an unmeasured heuristic threshold where vector
  setup typically outweighs the compares).
* **AVX2 path** (x86-64, runtime-detected via `is_x86_feature_detected!("avx2")`) compares
  four starts and four ends per 256-bit register using **signed** 64-bit compares
  (`_mm256_cmpgt_epi64`). Because crate coordinates are unsigned, any value at or above
  `i64::MAX` would wrap negative when reinterpreted as `i64`; `signed_comparable` therefore
  checks every coordinate in the candidate set and the query, and falls back to scalar when
  the guard fails. Coordinates below `i64::MAX` compare identically signed or unsigned.
* **NEON path** (aarch64) compares lanes unsigned and needs no guard; it is architectural on
  that target.
* **Portability contract**: no target features are enabled at compile time (no
  `-C target-feature`, no feature-gated build), so one binary starts and runs on any
  x86-64 host without AVX2 and any aarch64 host.

**Cost.** AVX2 processes 4 intervals per compare-pair, `O(⌈n/4⌉)` lane operations vs `O(n)`
scalar compares, on the same asymptotics. **No speedup was measured** — the aarch64 path was
never executed on this host (x86-64) and no comparative benchmark exists; the module states
this explicitly and the numbers must come from future measured runs, not these docs.

## Cost summary

| Mechanism | Time (analytic) | Extra memory | Passes |
|---|---|---|---|
| Elementary-interval resolve | `O(p log p + p·(k + Σ m_i))` | `O(p)` | 1 |
| Index query (prefix max end) | `O(log n + t)` | `4n` words/chromosome | — |
| KCI bin narrowing | range lookup per bin | `≤ 1` u64 per entry | — |
| Hash partitioning | `O(N)` routing, 2 I/O passes | largest partition (+map) | 2 (1 for `name`) |
| Fixed-point accumulation | `O(1)` per contribution | `n` u64 + `n` i128 | — |
| FNV-1a fingerprint | `O(bytes)` | `O(1)` | 1 |
| AVX2 filter | `O(⌈n/4⌉)` lane ops, guarded | `O(1)` registers | — |
