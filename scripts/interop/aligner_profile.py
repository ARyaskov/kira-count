#!/usr/bin/env python3
"""Add observed-locus tags and verify existing SAM reference identities."""

import argparse
import hashlib
import os
from pathlib import Path
import subprocess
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


def convert(source, destination, fasta, *, require_m5, command):
    references = fasta_dictionary(fasta)
    seen_refs = set()
    missing_m5 = 0
    with open(source, "rb") as inp, open(destination, "wb") as out:
        for raw in inp:
            if not raw.startswith(b"@"):
                break
            line = raw.decode("utf-8")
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
        if seen_refs != references.keys():
            fail("SAM and FASTA reference dictionaries differ")
        os.lseek(inp.fileno(), 0, os.SEEK_SET)
        subprocess.run(command, stdin=inp, stdout=out, check=True)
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
    parser.add_argument("--kira-bin", default=os.environ.get("KIRA_COUNT_BIN", "kira-count"))
    parser.add_argument("--tmp-dir", type=Path)
    parser.add_argument("--memory-limit", default="64M")
    parser.add_argument("--max-temporary-bytes", type=int)
    parser.add_argument("--max-records-per-template", type=int)
    parser.add_argument("--max-bytes-per-template", type=int)
    args = parser.parse_args()
    command = [args.kira_bin, "tag-loci", "--observed-alignments", "--memory-limit", args.memory_limit]
    for key in ("tmp_dir", "max_temporary_bytes", "max_records_per_template", "max_bytes_per_template"):
        value = getattr(args, key)
        if value is not None:
            command.extend(["--" + key.replace("_", "-"), str(value)])
    if args.output.exists() or args.output.is_symlink():
        parser.error("output must not already exist")
    if args.output.resolve() in (args.input.resolve(), args.fasta.resolve()):
        parser.error("output must differ from both inputs")
    temp = None
    try:
        fd, temp = tempfile.mkstemp(prefix=".aligner-profile-", dir=args.output.parent)
        os.close(fd)
        missing_m5 = convert(args.input, temp, args.fasta, require_m5=args.require_m5, command=command)
        os.link(temp, args.output)
        if missing_m5:
            print(f"aligner profile: {missing_m5} reference(s) lack M5 and remain unverified",
                  file=sys.stderr)
    except (subprocess.CalledProcessError, OSError, UnicodeError, ValueError) as error:
        print(f"aligner profile: {error}", file=sys.stderr)
        return 1
    finally:
        if temp is not None:
            os.unlink(temp)
    return 0


if __name__ == "__main__":
    sys.exit(main())
