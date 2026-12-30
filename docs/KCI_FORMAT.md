# KCI format specification

This document describes the **actual** on-disk layout produced by
`src/kci.rs` (`build`) and consumed by `load`/`validate`, precisely enough
to reimplement a reader or writer in another language. Everything here is
derived from the source; nothing is aspirational.

The precompiled index is OPTIONAL: direct annotation loading
(`annotation::parse` + `FeatureIndex::build`) is the default path; `.kci`
files are a caching optimization for repeated runs over the same
annotation. Files carry the extension `.kci`.

## Global rules

- All integers are little-endian.
- `ENDIAN_MARK = 0x01020304`; a byte-swapped file shows the reversed value
  `0x04030201` and is rejected with a clear error instead of being
  misparsed.
- Offsets are absolute file offsets. Every section payload starts at an
  8-byte-aligned offset; trailing padding bytes are zero.
- The parser is a bounds-checked, owned-value reader: no `transmute`, no
  `unsafe` casts in the parser (the only `unsafe` in the module is the
  read-only `mmap` under the optional `mmap` feature, and the mapped bytes
  still go through the identical validating parser). Declared counts are
  checked against the remaining payload size before any allocation
  (`bounded_count`), so corrupt input cannot cause attacker-controlled
  allocation.
- Attributes other than the grouping key and parents are **NOT stored**.
  Only the group identifier (typically `gene_id`), the strand and the
  exon blocks of each feature survive; the original GTF/GFF attribute map
  and parent links do not.
- **Aliases are resolved at build time.** `index --alias-map` maps
  chromosome names while parsing and the resolved names are what the
  `chromosomes` section stores. `count --index` therefore needs no alias
  table; passing `--alias-map` together with `--index` is rejected
  explicitly, and `--group-by`, `--feature-type` and, when passed,
  `--format` are cross-checked against the stored build parameters
  (tag 3): a conflicting value is an explicit configuration error,
  never silently ignored.

## Header (40 bytes)

| Offset | Size | Field | Value / meaning |
|---|---|---|---|
| 0 | 4 | magic | `4B "KCI\0"` (`KCI\0` = 0x4B 0x43 0x49 0x00) |
| 4 | 4 | version | u32, 1 through 5 |
| 8 | 4 | endian_mark | u32, `0x01020304` |
| 12 | 8 | flags | u64, reserved, **must be 0** in v1 |
| 20 | 8 | content_fingerprint | u64, FNV-1a 64 (see below) |
| 28 | 8 | params_fingerprint | u64, FNV-1a 64 over `BuildParams` |
| 36 | 4 | section_count | u32; 7 for a complete file, hard maximum 64 |

## Section directory (`section_count` × 32 bytes, starting at offset 40)

Each entry, in order:

| Offset in entry | Size | Field |
|---|---|---|
| 0 | 4 | tag (u32) |
| 4 | 4 | reserved, must be 0 |
| 8 | 8 | offset (u64, absolute, 8-byte aligned) |
| 16 | 8 | length (u64, payload byte length) |
| 24 | 4 | crc32 (u32 over the payload bytes) |
| 28 | 4 | reserved, must be 0 |

Both reserved fields being zero is validated. Duplicate tags, unknown
tags and out-of-bounds or misaligned payloads are rejected before any
payload is read.

## Payloads

Written in ascending tag order, each starting at an 8-byte-aligned offset
with zero padding after it.

### Tag 1 — `chromosomes`

`u32 count`, then `count` × length-prefixed UTF-8 strings:
`u32 byte_len` followed by `byte_len` UTF-8 bytes. Names are **sorted**
(byte order) and are interned chromosome ids; a chromosome's id is its
0-based index in this list.

### Tag 2 — `feature_ids`

Same encoding as tag 1: `u32 count`, `count` × length-prefixed strings,
sorted. A feature's id is its 0-based index here.

### Tag 3 — `feature_meta`

- `u32` feature count (= `feature_ids` count),
- three length-prefixed strings in order: the `BuildParams`
  `feature_type`, `group_by`, `format` (`gtf` / `gff3` / `bed` / `saf`),
- then exactly `count` × `u8` strand codes, one per feature id:
  `0` = `+`, `1` = `-`, `2` = unknown. A known strand supersedes an unknown
  strand. Conflicting known strands fail index construction.

### Tag 4 — `intervals`

- `u64` entry count,
- then entries × (`u64 start`, `u64 end`, `u32 fid`) — 20 bytes per entry.

All coordinates are **0-based half-open**. Entries are grouped by
chromosome in chromosome-id order and sorted by `(start, end, fid)`
within a chromosome; identical triples (same interval, same feature) are
deduplicated. This is a flat array; the per-chromosome ranges live in
tag 6.

### Tag 5 — `feature_sets`

- `u32` feature count,
- per feature: `u64` segment count, then segments × (`u64 start`,
  `u64 end`).

These are the feature's **merged** non-overlapping reference segments
across all chromosomes (adjacent and overlapping exon blocks collapse),
in ascending order. This is what the featureCounts-style `Length`
column and the slow counting oracle consume.

### Tag 6 — `chr_index`

- `u32` chromosome count,
- per chromosome: (`u64 first_entry`, `u64 entry_count`) — a range into
  the flat tag-4 array — followed by exactly `entry_count` × `u64`
  prefix-maximum-end values (nondecreasing). Value `k` is the maximum
  `end` of entries `[0..=k]` within this chromosome; queries use it to
  stop scanning early.

### Tag 7 — `bins`

- `u32 bin_size` (default 16,384; `BuildParams::bin_size`),
- `u32` chromosome count,
- per chromosome: `u64` bin count, then bin-count × `u64` first-entry
  indices — the index, within the chromosome's entry range, of the first
  entry whose `start` lies in or after the bin's base position.

At most one bin per entry is stored (`bin_count ≤ entry_count`); readers
clamp positions beyond the last stored bin. Bin `b` of chromosome `c`
covers bases `[b × bin_size, (b+1) × bin_size)`.

**Note:** the bins are stored and integrity-checked (CRC, structural
cross-checks, content fingerprint) for forward compatibility, but they
are NOT consumed by `to_feature_index` or `FeatureIndex::query` today —
queries scan the tag-6 prefix max-end ranges instead. No correctness
impact either way.

## Dictionary extensions

The original seven sections are present in every version. KCI v2 adds the
reference dictionary (tag 8), sorted by name, with a sequence length and
M5 value for each entry. KCI v3 adds build provenance (tag 9), including
the grouping rule, source annotation fingerprint and alias pairs.

KCI v4 requires both of those sections and stores the original FASTA order
in tag 10. It contains a `u32` contig count and one length-prefixed UTF-8
name per contig in source FASTA order. Names are the alias-resolved names
in tag 8. Each name must appear exactly once and have a length and M5
value in the dictionary. Tag 10 contributes to the content fingerprint,
while tag 9 also contributes to the parameters fingerprint. Older files
do not contain FASTA order evidence.

KCI v5 adds tag 11 when the source declares reference topology. The
section has a positive `u32` entry count followed by a sorted sequence of
unique length-prefixed contig names and a `u64` circular length for each.
A zero length means an explicitly linear contig. An omitted contig has
unknown topology. A known circular length must agree with any sequence
length in tag 8 and bound the normalized intervals for that contig. Tag 9
is required. Tags 8 and 10 remain optional, and tag 10 still requires
tag 8. Tag 11 contributes to the content fingerprint. Versions 1 to 4
remain readable and carry no annotation topology.

## Fingerprints

Both are FNV-1a 64: `hash = 0xcbf29ce484222325`, per byte
`hash ^= byte; hash *= 0x00000100000001b3` (wrapping multiply).

- **content_fingerprint**: FNV-1a over the canonical serialization
  `tag u32 || length u64 || payload bytes` for every section in ascending
  tag order. This is a fingerprint over the **derived, normalized index
  content** (interned names, strands, deduplicated sorted entries,
  chromosome ranges, merged segments, bins) — content fully determined by
  the input records and recomputable from the file itself, not a hash of
  the raw annotation text.
- **params_fingerprint**: FNV-1a over
  `len32(feature_type) || feature_type || len32(group_by) || group_by ||
  len32(format) || format || u32 bin_size` (all little-endian). The same
  four values are also stored in the `feature_meta` and `bins` sections,
  and `load` recomputes the fingerprint from the stored values and
  compares.

## Deterministic build rules

`build` is a pure function of the annotation records and `BuildParams`:

1. Reject `bin_size == 0` and any block with `start >= end`.
2. Intern chromosomes and group ids via `BTreeSet` → both sorted lists.
3. Emit one `(start, end, fid)` entry per feature block, bucketed by
   chromosome; sort each bucket and dedup.
4. Resolve the known strand per feature and reject conflicting known strands.
5. Flatten buckets into the parallel `starts/ends/fids` arrays with
   per-chromosome `(first, count)` ranges and compute running prefix max-end.
   Ranges in chromosome ID order must partition all entries with no gaps
   or overlaps. An empty range starts at the preceding range end.
6. Merge each feature's intervals across chromosomes into segments.
7. Compute bins per chromosome via binary search (`partition_point`).
8. Encode sections in ascending tag order, hash, write header +
   directory + payloads with alignment padding.

Identical input records and parameters therefore produce **byte-identical**
output regardless of input record order. `write_index` places the file
atomically (temp file + rename).

## Validation order (loader)

`load` performs these checks in order; any failure is a descriptive
`Corrupt` error, never a panic:

1. File length ≥ 40 bytes (else: "file too short for a KCI header").
2. Magic equals `KCI\0`.
3. Endian mark: `0x04030201` → explicit byte-swapped rejection; anything
   else ≠ `0x01020304` → unknown endianness.
4. The version must be supported and flags must equal 0.
5. `section_count ≤ 64` and header + directory fits the file.
6. Per directory entry: both reserved fields zero, tag known, tag not
   duplicated, offset 8-byte aligned, `offset + length` in bounds.
7. Per section: CRC32 of the payload matches the stored value.
8. All 7 required tags present, decoded in order into owned values
   (bounded counts before allocation; UTF-8 validated).
9. Structural cross-checks: strand count = feature count, feature-set
   count = feature count, interval arrays agree in length, all
   chromosome-indexed sections agree on chromosome count, `bin_size > 0`,
   per chromosome: entry ranges in bounds, prefix max-end nondecreasing
   and ≥ each entry's end, every `fid` in range, every interval
   `start < end`, bin count ≤ entry count, bin offsets nondecreasing and
   ≤ entry count.
10. Content fingerprint recomputed from payloads equals the header value.
11. Params fingerprint recomputed from the decoded `BuildParams` values
    equals the header value.

`validate` (the `inspect`-adjacent non-loading check) runs the same
header/directory/CRC/fingerprint checks and additionally collects all
problems into a report (`issues`) instead of returning early; only an
unreadable header is a hard error there.

## mmap

With the optional `mmap` feature, `load_mmap` uses a read-only mapping when
the operating system can prove the file immutable. Otherwise it uses the
buffered decoder. Both branches return an owned index.
`load_mmap_with_budget`, `load_file_with_budget` and `load_with_budget`
apply an explicit decoded table budget for mapped, buffered and in-memory
bytes respectively.
