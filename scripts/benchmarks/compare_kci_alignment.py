"""Compare two release binaries on equivalent BAM and CRAM alignments."""

import argparse
from hashlib import file_digest, sha256
import json
import os
from pathlib import Path
import re
import statistics
import subprocess
import sys
from tempfile import TemporaryDirectory, TemporaryFile
from time import perf_counter


def digest(path):
    with open(path, "rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def execute(command):
    with TemporaryFile() as stdout, TemporaryFile() as stderr:
        started = perf_counter()
        child = subprocess.Popen(command, stdout=stdout, stderr=stderr)
        _, status, usage = os.wait4(child.pid, 0)
        elapsed = perf_counter() - started
        child.returncode = os.waitstatus_to_exitcode(status)
        stderr.seek(0)
        diagnostics = stderr.read().decode()
        if child.returncode:
            raise RuntimeError(f"{command}: {diagnostics}")
        stdout.seek(0)
        output = stdout.read()
        divisor = 1048576 if sys.platform == "darwin" else 1024
        metrics = {
            "ms": elapsed * 1000,
            "peak_mib": usage.ru_maxrss / divisor,
            "counts_sha256": sha256(output).hexdigest(),
        }
        for phase in (
            "KCI reading, decoding and checksums",
            "structural validation",
            "feature unions",
            "alignment counting",
        ):
            duration = re.search(rf"{phase} took ([0-9.]+)([^\s,]+)", diagnostics)
            if duration:
                value, unit = duration.groups()
                scales = {"s": 1000, "ms": 1, "\N{MICRO SIGN}s": 0.001, "ns": 1e-6}
                metrics.setdefault("phases_ms", {})[phase] = float(value) * scales[unit]
        return output, metrics


def sam_evidence(samtools, alignment, reference):
    command = [samtools, "view"]
    if reference:
        command.extend(["-T", reference])
    digest_out = sha256()
    records = 0
    with subprocess.Popen(
        [*command, alignment], stdout=subprocess.PIPE
    ) as producer:
        for line in producer.stdout:
            fields = line.rstrip(b"\n").split(b"\t")
            nh = [value for value in fields[11:] if value.startswith(b"NH:i:")]
            # Alignment counting does not use the sign of template length.
            # Some CRAM producers assign opposite signs to equal-start mates.
            fields[8] = str(abs(int(fields[8]))).encode("ascii")
            digest_out.update(b"\t".join([*fields[:11], *nh]) + b"\n")
            records += 1
        if producer.wait():
            raise RuntimeError(f"samtools failed reading {alignment}")
    return {"records": records, "core_sha256_ignoring_tlen_sign": digest_out.hexdigest()}


def compare(args):
    binaries = {"before": args.before, "after": args.after}
    binary_digests = {side: digest(path) for side, path in binaries.items()}
    if binary_digests["before"] == binary_digests["after"]:
        raise ValueError("expected two different release binaries")
    # Validate both executables before timing. First launch can include OS
    # executable validation that is independent of the counting path.
    for path in binaries.values():
        execute([path, "--version"])
    inputs = {"bam": args.bam, "cram": args.cram}
    evidence = {
        fmt: sam_evidence(args.samtools, path, args.reference if fmt == "cram" else None)
        for fmt, path in inputs.items()
    }
    if evidence["bam"] != evidence["cram"] or evidence["bam"]["records"] == 0:
        raise ValueError(f"BAM and CRAM alignment records differ: {evidence}")
    results = {
        "binaries": binary_digests,
        "inputs": {fmt: digest(path) for fmt, path in inputs.items()},
        "annotation_sha256": digest(args.annotation),
        "samtools": subprocess.check_output([args.samtools, "--version"], text=True).splitlines()[0],
        "records": evidence["bam"],
        "workloads": {},
    }
    if args.reference:
        results["reference_sha256"] = digest(args.reference)
    with TemporaryDirectory() as temporary:
        index = Path(temporary) / "annotation.kci"
        common = ["--threads", "1"]
        execute([
            args.before, *common, "--quiet", "index", "--annotation", args.annotation,
            "--output", index,
        ])
        results["index_sha256"] = digest(index)
        baseline = None
        for fmt, path in inputs.items():
            count = ["count", "--bam", path, "--unit", "alignment"]
            if fmt == "cram" and args.reference:
                count.extend(["--reference", args.reference])
            direct, _ = execute([
                args.before, *common, "--quiet", *count, "--annotation", args.annotation,
            ])
            if baseline is None:
                baseline = direct
                values = [int(row.rsplit(b"\t", 1)[1]) for row in direct.splitlines()]
                results["count_rows"] = len(values)
                results["assigned_alignments"] = sum(values)
                if not values or not sum(values):
                    raise ValueError("direct annotation produced no positive counts")
            if direct != baseline:
                raise ValueError(f"direct annotation disagrees for {fmt}")
            pairs = []
            for trial in range(args.pairs):
                observed = {}
                sides = ("before", "after") if trial % 2 == 0 else ("after", "before")
                for side in sides:
                    output, observed[side] = execute([
                        binaries[side], *common, "--verbose", *count, "--index", index,
                    ])
                    if output != baseline:
                        raise ValueError(f"{fmt} counts differ from direct annotation for {side}")
                pairs.append(observed)
            results["workloads"][fmt] = {
                "pairs": pairs,
                "median": {
                    side: {
                        key: statistics.median(pair[side][key] for pair in pairs)
                        for key in ("ms", "peak_mib")
                    }
                    for side in binaries
                },
            }
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("before", "after", "annotation", "bam", "cram", "output"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--reference", type=Path)
    parser.add_argument("--samtools", default="samtools")
    parser.add_argument("--pairs", type=int, default=2)
    args = parser.parse_args()
    if args.pairs < 1:
        parser.error("--pairs must be positive")
    report = compare(args)
    args.output.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
