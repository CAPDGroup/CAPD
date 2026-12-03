#!/usr/bin/env python3
"""Puts side by side the results of IntervalBenchmark from several CAPD builds
(one build directory per interval type: TIGHT, FILIB, CXSC, NATIVE) and tells which one is the fastest.

Usage:
    compare_benchmark.py [--md file] benchmark_TIGHT.csv benchmark_FILIB.csv ...
    compare_benchmark.py --run quick|full [--rounds N] [--md file] DIR1 DIR2 ...

DIR is a CAPD build directory (configured with -DCAPD_BUILD_TESTS=ON and with IntervalBenchmark built).
With --run the benchmark is started in every directory; with --rounds N (default 1) the builds are run
N times in turn (A B C D A B C D ...) and the median of the rounds is reported, which reduces the influence
of CPU frequency changes and of other programs. Without --run the CSV files (or build directories
containing benchmark_*.csv) are only read.
--md writes the tables as markdown as well.
"""
import csv
import glob
import os
import statistics
import subprocess
import sys

EXE = os.path.join("capdAlg", "unitTests", "intervals", "IntervalBenchmark")
ORDER = ["tight", "filib", "cxsc", "native"]


def find_csvs(path):
    if os.path.isdir(path):
        return sorted(glob.glob(os.path.join(path, "**", "benchmark_*.csv"), recursive=True))
    return [path]


def read_csv(f):
    with open(f) as fh:
        return list(csv.DictReader(fh))


def main(argv):
    mode, rounds, md, paths = None, 1, None, []
    it = iter(argv)
    for a in it:
        if a == "--run":
            mode = next(it)
        elif a == "--rounds":
            rounds = int(next(it))
        elif a == "--md":
            md = next(it)
        else:
            paths.append(a)
    if not paths:
        print(__doc__)
        return 2

    times = {}    # backend -> workload -> [ms]
    width = {}    # backend -> workload -> max diam
    workloads = []

    def add(rows):
        for r in rows:
            b, w = r["backend"], r["workload"]
            times.setdefault(b, {}).setdefault(w, []).append(float(r["time_ms"]))
            width.setdefault(b, {})[w] = float(r["max_diam"])
            if w not in workloads:
                workloads.append(w)

    if mode:
        for k in range(rounds):
            for p in paths:
                out = os.path.join(p, "benchmark_run.csv")
                print("round %d/%d: %s" % (k + 1, rounds, p), file=sys.stderr)
                subprocess.run([os.path.join(p, EXE), "--" + mode, "--csv", out], check=True, stdout=subprocess.DEVNULL)
                add(read_csv(out))
    else:
        for p in paths:
            for f in find_csvs(p):
                add(read_csv(f))

    backends = [b for b in ORDER if b in times] + sorted(b for b in times if b not in ORDER)
    t = {b: {w: statistics.median(v) for w, v in times[b].items()} for b in backends}
    for b in backends:
        t[b]["TOTAL"] = sum(t[b][w] for w in workloads if w in t[b])
    rows = workloads + ["TOTAL"]

    lines = []

    def out(s=""):
        print(s)
        lines.append(s)

    def table(title, value, fmt, best=min):
        out("\n### " + title + "\n")
        out("| workload | " + " | ".join(backends) + " |")
        out("|---|" + "---:|" * len(backends))
        for w in rows:
            vals = {b: value(b, w) for b in backends}
            known = [v for v in vals.values() if v is not None]
            bst = best(known) if known else None
            cells = []
            for b in backends:
                v = vals[b]
                if v is None:
                    cells.append("-")
                else:
                    s = fmt(v)
                    cells.append("**%s**" % s if v == bst else s)
            out("| %s | %s |" % (w, " | ".join(cells)))

    table("Time [ms] (median)", lambda b, w: t[b].get(w), lambda v: "%.2f" % v)
    ref = backends[0]
    table("Time relative to %s (<1 means faster than %s)" % (ref, ref),
          lambda b, w: t[b][w] / t[ref][w] if w in t[b] and t[ref].get(w) else None, lambda v: "%.2f" % v)
    table("Max diameter of the result (smaller is better)",
          lambda b, w: width[b].get(w) if w != "TOTAL" else None, lambda v: "%.3e" % v)

    out("\n### Fastest interval type per workload\n")
    wins = {b: 0 for b in backends}
    for w in workloads:
        cand = [(t[b][w], b) for b in backends if w in t[b]]
        fastest = min(cand)
        second = sorted(cand)[1] if len(cand) > 1 else None
        wins[fastest[1]] += 1
        extra = " (%.2fx faster than %s)" % (second[0] / fastest[0], second[1]) if second else ""
        out("- %s: **%s**%s" % (w, fastest[1], extra))
    total = sorted((t[b]["TOTAL"], b) for b in backends)
    out("\nOverall fastest (sum of all workloads): **%s**, ranking: %s" %
        (total[0][1], " < ".join("%s (%.1f ms)" % (b, v) for v, b in total)))
    out("Workloads won: " + ", ".join("%s %d" % (b, wins[b]) for b in backends))

    if md:
        with open(md, "w") as fh:
            fh.write("# Interval types in CAPD: speed in typical computations\n\n")
            fh.write("Generated by `compare_benchmark.py` from `IntervalBenchmark`. Best value in each row is in bold.\n")
            fh.write("\n".join(lines) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
