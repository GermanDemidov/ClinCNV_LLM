#!/usr/bin/env python3
"""Sweep a minimum log-likelihood over ClinCNV germline calls and score each cut.

Writes one row per threshold: rare deletion/duplication recall (raw and corrected
truth), deletion precision in samples with HGSVC3 truth, and calls per person.
usage: threshold_sweep.py --calls DIR/normal --label L --out out.tsv --thresholds 0 20 40 ...
       --del-raw --del-clean --del-all --dup-raw --dup-clean --dup-all
"""
import argparse, glob, os, subprocess, tempfile, statistics, sys

HERE = os.path.dirname(os.path.abspath(__file__))


def filter_calls(src, dst, t):
    counts = {}
    for f in glob.glob(os.path.join(src, "*", "*_cnvs.tsv")):
        s = os.path.basename(os.path.dirname(f))
        o = os.path.join(dst, s, os.path.basename(f))
        os.makedirs(os.path.dirname(o), exist_ok=True)
        nl = ng = 0
        with open(f) as fi, open(o, "w") as fo:
            for l in fi:
                if l.startswith("#"):
                    fo.write(l); continue
                x = l.split("\t")
                if float(x[4]) >= t:
                    fo.write(l)
                    cn = int(x[3]); nl += cn < 2; ng += cn > 2
        counts[s] = (nl, ng)
    return counts


def rare_counts(dst, n_samples):
    """Calls per person whose event is seen in <1% of the cohort (reciprocal overlap >= 50%)."""
    calls = []
    for f in glob.glob(os.path.join(dst, "*", "*_cnvs.tsv")):
        s = os.path.basename(os.path.dirname(f))
        for l in open(f):
            if l.startswith("#"):
                continue
            x = l.split("\t")
            calls.append((x[0], int(x[1]), int(x[2]), int(x[3]) < 2, s))
    by = {}
    for c in calls:
        by.setdefault((c[0], c[3]), []).append(c)
    rare = {}
    for key, v in by.items():
        v.sort(key=lambda c: c[1])
        for i, c in enumerate(v):
            carriers = {c[4]}
            for j in range(i - 1, -1, -1):  # a match is at most twice as long, so starts within 2x length
                d = v[j]
                if c[1] - d[1] > 2 * (c[2] - c[1]):
                    break
                ov = min(c[2], d[2]) - max(c[1], d[1])
                if ov > 0 and ov >= 0.5 * (c[2] - c[1]) and ov >= 0.5 * (d[2] - d[1]):
                    carriers.add(d[4])
            for j in range(i + 1, len(v)):
                d = v[j]
                if d[1] >= c[2]:
                    break
                ov = min(c[2], d[2]) - max(c[1], d[1])
                if ov >= 0.5 * (c[2] - c[1]) and ov >= 0.5 * (d[2] - d[1]):
                    carriers.add(d[4])
            if len(carriers) < 0.01 * n_samples or len(carriers) == 1:
                k = rare.setdefault(c[4], [0, 0]); k[0 if c[3] else 1] += 1
    return rare


def score(calls, truth, truth_all, kind, out):
    subprocess.run([sys.executable, os.path.join(HERE, "score_germline.py"), "--calls", calls, "--truth", truth,
                    "--truth-all", truth_all, "--label", "x", "--out", out, "--kind", kind],
                   check=True, stdout=subprocess.DEVNULL)
    r = {}
    for l in open(out).readlines()[1:]:
        x = l.rstrip("\n").split("\t")
        if x[4] != "" and x[5] != "":
            r[(x[1], x[2], x[3])] = (int(x[4]), int(x[5]))
    return r


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--calls", required=True)
    p.add_argument("--label", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--thresholds", type=float, nargs="+", required=True)
    for k in ("del-raw", "del-clean", "del-all", "dup-raw", "dup-clean", "dup-all"):
        p.add_argument("--" + k, required=True)
    p.add_argument("--rare-source", default="ont", help="truth source for rare deletion recall")
    a = p.parse_args()
    cols = ["label", "min_loglik", "loss_per_person", "gain_per_person", "rare_loss_per_person", "rare_gain_per_person", "rare_del_found_raw", "rare_del_raw",
            "rare_del_found_corrected", "rare_del_corrected", "rare_dup_found_raw", "rare_dup_raw",
            "rare_dup_found_corrected", "rare_dup_corrected",
            "del_calls_hgsvc3_samples", "del_calls_true", "del_precision", "singleton_del_calls",
            "singleton_del_true"]
    with open(a.out, "w") as o:
        o.write("\t".join(cols) + "\n")
        for t in a.thresholds:
            with tempfile.TemporaryDirectory() as td:
                cnt = filter_calls(a.calls, td, t)
                rare = rare_counts(td, len(cnt))
                dr = score(td, a.del_raw, a.del_all, "loss", td + "/dr.tsv")
                dc = score(td, a.del_clean, a.del_all, "loss", td + "/dc.tsv")
                gr = score(td, a.dup_raw, a.dup_all, "gain", td + "/gr.tsv")
                gc = score(td, a.dup_clean, a.dup_all, "gain", td + "/gc.tsv")
            rs = a.rare_source
            fr, nr = dr[("sensitivity", rs, "popAF<1%")]
            fc, nc = dc[("sensitivity", rs, "popAF<1%")]
            gk = [k for k in gr if k[2] == "popAF<1%" and k[0] != "precision"][0]
            gfr, gnr = gr[gk]; gfc, gnc = gc[[k for k in gc if k[2] == "popAF<1%" and k[0] != "precision"][0]]
            pt, pn = dr[("precision", "hgsvc3_samples", "loss")]
            st, sn = dr[("precision", "hgsvc3_samples", "loss,singleton")]
            lp = statistics.median(v[0] for v in cnt.values()); gp = statistics.median(v[1] for v in cnt.values())
            rl = statistics.median(rare.get(x, [0, 0])[0] for x in cnt)
            rg = statistics.median(rare.get(x, [0, 0])[1] for x in cnt)
            row = [a.label, t, lp, gp, rl, rg, fr, nr, fc, nc, gfr, gnr, gfc, gnc, pn, pt, pt / pn if pn else float("nan"), sn, st]
            o.write("\t".join(str(x) for x in row) + "\n"); o.flush()
            print(*row, flush=True)


if __name__ == "__main__":
    main()
