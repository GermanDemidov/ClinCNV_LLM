#!/usr/bin/env python3
"""Split tumor-only calls into likely somatic, likely germline and unconfirmed (CCLE benchmark, figure panel c).

Likely germline loci: regions covered by gain or loss calls (cell fraction >= 0.3, same direction) in at least two of the
normal fibroblast lines. A call counts as likely germline when at least half of it lies in such loci. Tumor calls that
the array confirms and that are not likely germline count as somatic. Autosomes only; copy-neutral LOH calls are left
out (the array scoring does not count them either).

usage: germline_like_calls.py --samples samples.tsv --setup on-target:r6_clincnv_calls.tsv:run6 \
           [--setup ...]   (label : scored tumor calls of score_tumor_only.py : folder with the fibroblast runs)
"""
import argparse
import io

import numpy as np
import pandas as pd


def read(folder, x):
    f = f"{folder}/tumorOnly/{x}/{x}_cnvs.tsv"
    txt = "".join(l for l in open(f) if not l.startswith("##"))
    d = pd.read_csv(io.StringIO(txt), sep="\t")
    d.columns = [c.lstrip("#") for c in d.columns]
    d = d[~d.chr.isin(["chrX", "chrY"])]
    d["dir"] = np.sign(d.CN_change.astype(float) - 2)
    return d


def iv_merge(iv):
    out = []
    for a, b in sorted(iv):
        if out and a <= out[-1][1]:
            out[-1][1] = max(out[-1][1], b)
        else:
            out.append([a, b])
    return out


def cover(iv, a, b):
    t = 0
    for x, y in iv:
        if y <= a or x >= b:
            continue
        t += min(y, b) - max(x, a)
    return t / (b - a)


def recurrent_loci(gl, min_lines=2):
    G = {}
    for (ch, dr), g in gl.groupby(["chr", "dir"]):
        ev = []
        for r in g.itertuples():
            ev += [(r.start, 1, r.s), (r.end, -1, r.s)]
        ev.sort(key=lambda e: (e[0], e[1]))
        cnt, start, iv = {}, None, []
        for pos, t, s in ev:
            before = sum(v > 0 for v in cnt.values())
            cnt[s] = cnt.get(s, 0) + t
            after = sum(v > 0 for v in cnt.values())
            if before < min_lines <= after:
                start = pos
            if after < min_lines <= before:
                iv.append((start, pos))
        G[(ch, dr)] = iv_merge(iv)
    return G


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--samples", required=True)
    p.add_argument("--setup", action="append", required=True)
    a = p.parse_args()
    S = pd.read_csv(a.samples, sep="\t")
    fib = list(S[S.role == "normal"].sample_id)
    n = len(fib)
    res = {}
    for setup in a.setup:
        label, table, folder = setup.split(":")
        F = pd.concat([read(folder, x).assign(s=x) for x in fib], ignore_index=True)
        F = F[F.dir != 0]
        gl = F[F.Purity >= 0.3]
        G = recurrent_loci(gl)
        isg = lambda ch, s0, e0, dr: cover(G.get((ch, dr), []), s0, e0) >= 0.5
        germ = np.array([isg(r.chr, r.start, r.end, r.dir) for r in gl.itertuples()], dtype=bool)
        C = pd.read_csv(table, sep="\t")
        nt = C["sample"].nunique()
        C["dir"] = np.sign(C.CN - 2)
        C["germ"] = [isg(r.chr, r.start, r.end, r.dir) for r in C.itertuples()]
        res[label] = {
            "tumor: confirmed, likely somatic": ((C.correct == 1) & ~C.germ).sum() / nt,
            "tumor: likely germline": C.germ.sum() / nt,
            "tumor: likely germline, confirmed by array": (C.germ & (C.correct == 1)).sum() / nt,
            "tumor: not confirmed": ((C.correct == 0) & ~C.germ).sum() / nt,
            "fibroblast: likely germline": germ.sum() / n,
            "fibroblast: other, cell fraction >= 0.3": (~germ).sum() / n,
            "fibroblast: cell fraction < 0.3": (F.Purity < 0.3).sum() / n,
            "likely germline loci (Mb)": sum(b - a for v in G.values() for a, b in v) / 1e6,
            "confirmed tumor calls, median length (kb)": C[C.correct == 1].eval("end - start").median() / 1e3,
            "tumor calls under 10 targets (share)": (C.n_targets_with_truth < 10).mean(),
        }
    print(pd.DataFrame(res).round(2).to_string())


if __name__ == "__main__":
    main()
