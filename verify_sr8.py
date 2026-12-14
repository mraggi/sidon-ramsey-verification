#!/usr/bin/env python3
"""Verify the two SR(8) witnesses. Use --upper to also exclude [83]."""
import argparse
import itertools
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent
SRC = ROOT / "sr8"


def require(ok, message):
    if not ok:
        raise ValueError(message)


def check_rows(rows):
    require(isinstance(rows, list) and all(isinstance(row, list) for row in rows),
            "expected lists of points")
    require(sorted(map(len, rows)) == [10] * 6 + [11] * 2, "wrong sizes")
    flat = [x for row in rows for x in row]
    require(all(type(x) is int for x in flat) and sorted(flat) == list(range(1, 83)),
            "expected 1 through 82 exactly once")
    for row in rows:
        sums = [x + y for x, y in itertools.combinations_with_replacement(row, 2)]
        require(len(set(sums)) == len(sums), "equal sums within a class")


def canonical(rows):
    return min(tuple(sorted(tuple(sorted(abs(x - k) for x in row)) for row in rows))
               for k in (0, 83))


def verify_lower(work):
    source = SRC / "partitions.json"
    entries = json.loads(source.read_text())
    require(set(entries) == {"A", "B"}, "expected exactly two certificates")
    proof = (SRC / "proof.tex").read_text(encoding="utf-8").splitlines()
    for key, item in entries.items():
        require((item["n"], item["k"], item["lower_bound"]) == (82, 8, 83),
                "wrong certificate parameters")
        check_rows(item["parts"])
        rows = [[int(x) for x in re.findall(r"[0-9]+", line.split("&", 1)[1])]
                for line in proof if line.startswith("$" + key + "_")]
        require(rows == item["parts"], "proof table differs from certificate " + key)
    require(canonical(entries["A"]["parts"]) != canonical(entries["B"]["parts"]),
            "equivalent partitions")
    # Also use the repository's existing sum, difference and hash checks.
    subprocess.run([sys.executable, ROOT / "verify.py", "--lower-only",
                    "--lower-file", source, "--work", work], check=True)
    report = json.loads((work / "lower-report.json").read_text())
    require(set(report) == {"A", "B"} and all(r["lower_bound"] == 83 for r in report.values()),
            "incomplete lower-bound report")
    print("A and B match the proof and are inequivalent under reversal and relabeling.", flush=True)
    return entries


def build(path, work):
    exe = work / path.stem
    subprocess.run([os.environ.get("CXX", "g++"), "-std=c++17", "-O3", "-march=native",
                    "-fopenmp", path, "-o", exe], check=True)
    return exe


def construct(work, env, entries, discover):
    # Prove each small span bound before using it to prune the next catalogue.
    rulers = build(ROOT / "rulers.cpp", work)
    spans = [0, 1]
    catalogues = []
    for m, limit in enumerate([3, 6, 11, 17, 25, 34, 44, 81, 81], 3):
        path = work / f"rulers{m}.bin"
        info = json.loads(subprocess.check_output(
            [rulers, str(m), str(limit), ",".join(map(str, spans)), path], env=env))
        require(info["count"] and path.stat().st_size == m * info["count"],
                f"incomplete catalogue for {m} marks")
        spans.append(min(map(int, info["by_length"])))
        if m >= 10:
            catalogues.append(path)
    search = build(SRC / "search82.cpp", work)
    indices = [] if discover else [str(entries[label]["pair_index"]) for label in "AB"]
    output = subprocess.check_output([search, *catalogues, *indices], env=env, text=True)
    partitions = [json.loads(line) for line in output.splitlines()]
    require(len(partitions) == (1 if discover else 2), "incomplete constructive search")
    for rows, label in zip(partitions, "AB"):
        check_rows(rows)
        if discover:
            print(json.dumps(rows))
        else:
            require(sorted(rows) == sorted(entries[label]["parts"]), "wrong completion " + label)
            print("Reconstructed partition", label, flush=True)


def exclude(work, env):
    for name in ("upper", "crosscheck"):
        print(f"Running {name}.cpp", flush=True)
        exe = build(SRC / (name + ".cpp"), work)
        output = subprocess.check_output([exe], env=env, text=True)
        print(output, end="", flush=True)
        require(output.splitlines()[-1:] == ["VERIFIED SR(8) <= 83"], "missing upper-bound result")
    print("Both searches completed. SR(8) = 83.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--upper", action="store_true", help="run both complete exclusions of [83]")
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--replay", action="store_true", help="recover A and B from their pair indices")
    group.add_argument("--search", action="store_true", help="search from pair zero to the first success")
    parser.add_argument("--threads", type=int, default=4, help="OpenMP threads (default 4)")
    args = parser.parse_args()
    if args.threads < 1:
        parser.error("--threads must be positive")
    env = dict(os.environ, OMP_NUM_THREADS=str(args.threads))
    with tempfile.TemporaryDirectory() as temp:
        work = Path(temp)
        entries = verify_lower(work)
        if args.replay or args.search:
            construct(work, env, entries, args.search)
        if args.upper:
            exclude(work, env)
        else:
            print("Only the lower bound was checked. Use --upper to verify equality.")


if __name__ == "__main__":
    main()
