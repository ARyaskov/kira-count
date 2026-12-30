#!/usr/bin/env python3
"""Add observed-locus tags and verify existing SAM reference identities."""

import argparse
import hashlib
import os
from pathlib import Path
import sys
import tempfile


def fail(message):
    raise ValueError(message)


def fasta_dictionary(path):
    result = {}
    name = None
    digest = None
    length = 0
    with open(path, "rb") as stream:
        for line in stream:
            if line.startswith(b">"):
                if name is not None:
                    result[name] = (length, digest.hexdigest())
                names = line[1:].split(None, 1)
                if not names:
                    fail("empty FASTA name")
                name = names[0].decode("utf-8")
                if not name or name in result:
                    fail(f"duplicate or empty FASTA name: {name!r}")
                digest = hashlib.md5(usedforsecurity=False)
                length = 0
            else:
                if name is None:
                    fail("FASTA sequence precedes its header")
                bases = b"".join(line.split()).upper()
                digest.update(bases)
                length += len(bases)
    if name is None:
        fail("empty FASTA")
    result[name] = (length, digest.hexdigest())
    return result


def end_of(fields, flag):
    if flag & 1:
        if bool(flag & 64) == bool(flag & 128):
            fail(f"{fields[0]}: paired record needs exactly one end flag")
        return 1 if flag & 64 else 2
    if flag & (64 | 128):
        fail(f"{fields[0]}: unpaired record has an end flag")
    return 0


def tags_of(fields):
    tags = {}
    for field in fields[11:]:
        parts = field.split(":", 2)
        if len(parts) != 3 or len(parts[0]) != 2 or parts[0] in tags:
            fail(f"{fields[0]}: malformed or repeated SAM tag")
        tags[parts[0]] = (parts[1], parts[2])
    return tags


def process_group(lines, references):
    records = []
    by_end = {0: [], 1: [], 2: []}
    for line in lines:
        fields = line.rstrip("\r\n").split("\t")
        if len(fields) < 11:
            fail("SAM record has fewer than 11 fields")
        try:
            flag = int(fields[1])
            pos = int(fields[3])
            pnext = int(fields[7])
        except ValueError:
            fail(f"{fields[0]}: invalid numeric SAM field")
        if flag < 0 or pos < 0 or pnext < 0 or fields[0] == "*":
            fail(f"{fields[0]}: invalid flag, position or QNAME")
        end = end_of(fields, flag)
        tags = tags_of(fields)
        if "XA" in tags:
            fail(f"{fields[0]}: XA can describe unreported alternative alignments")
        record = {"fields": fields, "flag": flag, "pos": pos, "pnext": pnext,
                  "end": end, "tags": tags}
        records.append(record)
        if not flag & 4 and fields[2] not in references:
            fail(f"{fields[0]}: alignment refers to an unknown reference")
        if not flag & (4 | 2048):
            if fields[2] == "*" or pos == 0:
                fail(f"{fields[0]}: mapped record lacks a reference or position")
            by_end[end].append(record)
    if by_end[0] and (by_end[1] or by_end[2]):
        fail(f"{records[0]['fields'][0]}: mixed paired and unpaired template")
    for group in by_end.values():
        if group and sum(not r["flag"] & 256 for r in group) != 1:
            fail(f"{records[0]['fields'][0]}: expected one primary alignment per mapped end")

    def mate_reference(record):
        ref = record["fields"][6]
        return record["fields"][2] if ref == "=" else ref

    if by_end[1] and by_end[2]:
        if len(by_end[1]) != len(by_end[2]):
            fail(f"{records[0]['fields'][0]}: unequal paired locus counts")
        unmatched = list(by_end[2])
        ordered_pairs = []
        for first in by_end[1]:
            matches = [second for second in unmatched
                       if mate_reference(first) == second["fields"][2]
                       and first["pnext"] == second["pos"]
                       and mate_reference(second) == first["fields"][2]
                       and second["pnext"] == first["pos"]
                       and not (first["flag"] & 8 or second["flag"] & 8)
                       and bool(first["flag"] & 32) == bool(second["flag"] & 16)
                       and bool(second["flag"] & 32) == bool(first["flag"] & 16)
                       and bool(first["flag"] & 256) == bool(second["flag"] & 256)]
            if len(matches) != 1:
                fail(f"{first['fields'][0]}: mate loci are not uniquely reciprocal")
            second = matches[0]
            unmatched.remove(second)
            ordered_pairs.append((first, second))
        for hit, pair in enumerate(ordered_pairs, 1):
            for record in pair:
                record["nh"], record["hi"] = len(ordered_pairs), hit
    else:
        for group in by_end.values():
            if group and group[0]["end"] and len(group) > 1:
                fail(f"{group[0]['fields'][0]}: cannot pair alternative singleton loci")
            for hit, record in enumerate(group, 1):
                if record["end"] and not record["flag"] & 8:
                    fail(f"{record['fields'][0]}: mapped mate is absent")
                record["nh"], record["hi"] = len(group), hit

    for record in records:
        if "nh" not in record:
            continue
        for tag in ("NH", "HI"):
            expected = str(record[tag.lower()])
            existing = record["tags"].get(tag)
            if existing is not None and existing != ("i", expected):
                fail(f"{record['fields'][0]}: existing {tag} disagrees with observed loci")
            if existing is None:
                record["fields"].append(f"{tag}:i:{expected}")
    return ["\t".join(record["fields"]) + "\n" for record in records]


def convert(source, destination, fasta, *, require_m5=False):
    references = fasta_dictionary(fasta)
    seen_refs = set()
    seen_names = set()
    missing_m5 = 0
    group = []
    current = None
    body_started = False
    with open(source, encoding="utf-8", newline="") as inp, open(destination, "w", encoding="utf-8", newline="") as out:
        for line in inp:
            if line.startswith("@"):
                if body_started:
                    fail("SAM header appears after an alignment")
                if line.startswith("@SQ\t"):
                    fields = line.rstrip("\r\n").split("\t")
                    attrs = {}
                    for item in fields[1:]:
                        key, separator, value = item.partition(":")
                        if not separator or key in attrs:
                            fail("malformed or duplicate @SQ field")
                        attrs[key] = value
                    name = attrs.get("SN")
                    if name not in references or name in seen_refs:
                        fail(f"unknown or duplicate @SQ name: {name!r}")
                    length, digest = references[name]
                    if attrs.get("LN") != str(length):
                        fail(f"@SQ length mismatch for {name}")
                    if "M5" in attrs and attrs["M5"].lower() != digest:
                        fail(f"@SQ M5 mismatch for {name}")
                    if "M5" not in attrs:
                        if require_m5:
                            fail(f"missing producer @SQ M5 for {name}")
                        missing_m5 += 1
                    seen_refs.add(name)
                    line = "\t".join(fields) + "\n"
                out.write(line)
                continue
            if not body_started:
                if seen_refs != references.keys():
                    fail("SAM and FASTA reference dictionaries differ")
                body_started = True
            name = line.split("\t", 1)[0]
            if name != current:
                if group:
                    out.writelines(process_group(group, seen_refs))
                    seen_names.add(current)
                if name in seen_names:
                    fail(f"noncontiguous QNAME: {name}")
                current, group = name, []
            group.append(line)
        if not body_started and seen_refs != references.keys():
            fail("SAM and FASTA reference dictionaries differ")
        if group:
            out.writelines(process_group(group, seen_refs))
    return missing_m5


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fasta", required=True, type=Path)
    parser.add_argument("--input", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--observed-alignments", required=True, action="store_true",
                        help="acknowledge NH counts emitted alignments, not undiscovered loci")
    parser.add_argument("--require-m5", action="store_true",
                        help="require an existing checksum for every SAM reference")
    args = parser.parse_args()
    if args.output.exists() or args.output.is_symlink():
        parser.error("output must not already exist")
    if args.output.resolve() in (args.input.resolve(), args.fasta.resolve()):
        parser.error("output must differ from both inputs")
    temp = None
    try:
        fd, temp = tempfile.mkstemp(prefix=".aligner-profile-", dir=args.output.parent)
        os.close(fd)
        missing_m5 = convert(args.input, temp, args.fasta, require_m5=args.require_m5)
        os.link(temp, args.output)
        if missing_m5:
            print(f"aligner profile: {missing_m5} reference(s) lack M5 and remain unverified",
                  file=sys.stderr)
    except (OSError, UnicodeError, ValueError) as error:
        print(f"aligner profile: {error}", file=sys.stderr)
        return 1
    finally:
        if temp is not None:
            os.unlink(temp)
    return 0


if __name__ == "__main__":
    sys.exit(main())
