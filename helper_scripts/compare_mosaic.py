#!/usr/bin/env python3
"""Compare ClinCNV mosaic (<sample>_mosaic.tsv) and ROH (<sample>_ROH.tsv) calls with the truth
of a simulated germline cohort (simulate_cohorts.py --mosaic-samples / --roh-samples).

A true event is found if a call of the same kind (loss, gain, CN-LOH; ROH) overlaps at least
50% of it. A call is false if it overlaps no true event of its kind (mosaic events also count
a ROH as a CN-LOH in all cells, and the reverse).

Usage: compare_mosaic.py --truth sim/germline/truth_cnvs.tsv --results res/normal [--out table.tsv]
"""
import argparse
import csv
import os


def read_table(path):
    rows = []
    if not os.path.exists(path):
        return None
    with open(path) as fh:
        header = None
        for line in fh:
            if line.startswith("##"):
                continue
            f = line.rstrip("\n").split("\t")
            if header is None:
                header = [h.lstrip("#") for h in f]
                continue
            rows.append(dict(zip(header, f)))
    return rows


def kind_of_truth(r):
    if r["origin"] == "roh":
        return "ROH"
    major, minor = int(r["major_cn"]), int(r["minor_cn"])
    if major + minor < 2:
        return "loss"
    if major + minor > 2:
        return "gain"
    return "CN-LOH"


def overlap(a0, a1, b0, b1):
    return max(0, min(a1, b1) - max(a0, b0))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--truth", required=True)
    ap.add_argument("--results", required=True, help="the normal/ folder of the ClinCNV output")
    ap.add_argument("--out", help="write one line per true event and per false call")
    args = ap.parse_args()
    truth = [r for r in csv.DictReader(open(args.truth), delimiter="\t") if r["origin"] in ("mosaic", "roh")]
    samples = sorted(d for d in os.listdir(args.results) if os.path.isdir(os.path.join(args.results, d)))
    lines = []
    found = {}
    false_calls = []
    noisy = []
    for s in samples:
        mosaic = read_table(os.path.join(args.results, s, s + "_mosaic.tsv")) or []
        roh = read_table(os.path.join(args.results, s, s + "_ROH.tsv")) or []
        with open(os.path.join(args.results, s, s + "_mosaic.tsv")) as fh:
            if "noisy" in fh.read():
                noisy.append(s)
        calls = [("mosaic", c["type"], c["chr"], int(c["start"]), int(c["end"]), c) for c in mosaic]
        calls += [("roh", "ROH", c["chr"], int(c["start"]), int(c["end"]), c) for c in roh]
        t_s = [t for t in truth if t["sample"] == s]
        for t in t_s:
            k = kind_of_truth(t)
            t0, t1 = int(t["start"]), int(t["end"])
            hit = [c for c in calls if c[1] == k and c[2] == t["chr"] and overlap(t0, t1, c[3], c[4]) >= 0.5 * (t1 - t0)]
            found.setdefault(k, []).append((float(t["cell_fraction"]), int(t["n_targets"]), bool(hit)))
            est = hit[0][5].get("cell_fraction", "") if hit else ""
            lines.append((s, k, t["chr"], t0, t1, t["n_targets"], t["cell_fraction"], "found" if hit else "missed", est))
        for c in calls:
            kinds = {c[1]} | ({"CN-LOH", "ROH"} if c[1] in ("CN-LOH", "ROH") else set())
            if not any(kind_of_truth(t) in kinds and t["chr"] == c[2] and overlap(int(t["start"]), int(t["end"]), c[3], c[4]) > 0 for t in t_s):
                false_calls.append((s, c[1], c[2], c[3], c[4]))
                lines.append((s, c[1], c[2], c[3], c[4], c[5].get("n_regions", c[5].get("n_snvs", "")), "", "false", c[5].get("cell_fraction", "")))
    print("true events found, by kind and cell fraction:")
    for k in sorted(found):
        by_f = {}
        for f, n, hit in found[k]:
            by_f.setdefault(f, []).append(hit)
        print("  %-7s %s" % (k, "  ".join("f=%.2f: %d/%d" % (f, sum(v), len(v)) for f, v in sorted(by_f.items()))))
    print("false calls: %d (%s)" % (len(false_calls), ", ".join("%s %s %s" % (c[0], c[1], c[2]) for c in false_calls)))
    print("samples flagged noisy: %d %s" % (len(noisy), " ".join(noisy)))
    if args.out:
        with open(args.out, "w") as fh:
            fh.write("sample\tkind\tchr\tstart\tend\tsize\ttrue_fraction\tresult\testimated_fraction\n")
            for l in lines:
                fh.write("\t".join(map(str, l)) + "\n")


if __name__ == "__main__":
    main()
