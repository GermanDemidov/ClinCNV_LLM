#!/usr/bin/env python3
"""Score ClinCNV tumor-only calls on CCLE exomes against SNP6 array segments.

Unit = exome target on chr1-22 (the array sees the whole genome, the exome only its
targets). For every tumor and target:

  truth  = array log2 ratio of the segment holding the target, minus the tumor's array
           baseline (median over its targets, so the most common copy level is 0, like
           ClinCNV's baseline); loss if <= -T, gain if >= +T (T = --thr, 0.2), else neutral.
  call   = ClinCNV CN_change of the call holding the target: < 2 loss, > 2 gain, else neutral.

Two truth versions (German's rule: one trusting the truth, one without likely truth errors):
  raw        all truth targets
  corrected  a truth CNA segment (run of targets with the same truth state) is dropped
             when the exome coverage of the tumor does not move in its direction:
             median log2(tumor / median of normals) over the segment, after centring the
             tumor like the truth, is within +-0.05 (or on the wrong side). Typical cause:
             the cell line changed between the array (2012) and the exome, or array noise.

Reported per CNA direction (loss, gain):
  target recall      truth CNA targets called in the same direction
  target precision   called targets whose truth (log2, no threshold) is on the same side
                     beyond T/2 (a looser rule, because array log2 is compressed)
  event recall       truth CNA segments with >= --min-targets targets, >= 50 % of targets called
  event precision    calls with >= 50 % of their targets in truth beyond T/2 on the same side
and also the baseline offset: median array log2 over targets ClinCNV calls neutral
(0 means ClinCNV and the array agree on which copy level is the baseline).

    score_tumor_only.py --samples samples.tsv --truth truth_hg38.tsv --bed targets_gc.bed \
        --calls clincnv_out/somatic --cov all.cov --out score_prefix
"""
import argparse
import bisect
import glob
import os
from collections import defaultdict

import numpy as np
import pandas as pd

AUTO = ["chr" + str(i) for i in range(1, 23)]


def load_bed(path):
    b = pd.read_csv(path, sep="\t", header=None, usecols=[0, 1, 2], names=["chr", "start", "end"])
    b = b[b.chr.isin(AUTO)].reset_index(drop=True)
    b["mid"] = (b.start + b.end) // 2
    return b


def assign(bed, segs, value_col, default=np.nan):
    """value of the segment holding each target midpoint"""
    out = np.full(len(bed), default, dtype=float)
    for c, g in segs.groupby("chr"):
        idx = np.where(bed.chr.values == c)[0]
        if not len(idx):
            continue
        g = g.sort_values("start")
        st, en, v = g.start.values, g.end.values, g[value_col].values
        mids = bed.mid.values[idx]
        k = np.searchsorted(st, mids, side="right") - 1
        ok = (k >= 0) & (mids < en[np.clip(k, 0, None)])
        out[idx[ok]] = v[k[ok]]
    return out


def find_calls(calls_dir, sid):
    hits = glob.glob(os.path.join(calls_dir, "**", f"{sid}_cnvs.tsv"), recursive=True)
    return hits[0] if hits else None


def read_calls(path):
    rows = [l.rstrip("\n").split("\t") for l in open(path) if l.strip() and not l.startswith("##")]
    head = [h.lstrip("#") for h in rows[0]]
    df = pd.DataFrame(rows[1:], columns=head)
    df = df.rename(columns={"chr": "chr"})
    for c in ("start", "end"):
        df[c] = df[c].astype(int)
    df["CN_change"] = df["CN_change"].astype(float)
    df["loglikelihood"] = df["loglikelihood"].astype(float)
    df["chr"] = df["chr"].where(df["chr"].str.startswith("chr"), "chr" + df["chr"])
    return df


def runs(states):
    """(start, end, state) runs of equal state in a 1d int array"""
    out, s = [], 0
    for i in range(1, len(states) + 1):
        if i == len(states) or states[i] != states[s]:
            out.append((s, i, states[s]))
            s = i
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--samples", required=True)
    p.add_argument("--truth", required=True)
    p.add_argument("--bed", required=True)
    p.add_argument("--calls", required=True)
    p.add_argument("--cov", required=True, help="coverage table with normals and tumors (for the truth flag)")
    p.add_argument("--thr", type=float, default=0.2)
    p.add_argument("--min-targets", type=int, default=10)
    p.add_argument("--flag-eps", type=float, default=0.05)
    p.add_argument("--min-loglik", type=float, default=0, help="ignore calls below this loglikelihood")
    p.add_argument("--baseline", choices=["array", "clincnv"], default="clincnv",
                   help="truth 0 = median array level (array) or the array level where ClinCNV calls 2 copies "
                        "(clincnv: scores the calls independently of the baseline choice) [clincnv]")
    p.add_argument("--out", required=True)
    a = p.parse_args()

    bed = load_bed(a.bed)
    s = pd.read_csv(a.samples, sep="\t")
    tumors = s[s.role == "tumor"]
    normals = list(s[s.role == "normal"].sample_id)
    truth = pd.read_csv(a.truth, sep="\t")
    cov = pd.read_csv(a.cov, sep="\t")
    cov = cov[cov.chr.isin(AUTO)].reset_index(drop=True)
    assert len(cov) == len(bed) and (cov.start.values == bed.start.values).all()
    nn = [n for n in normals if n in cov.columns]
    cn = cov[nn].values.astype(float)
    good = np.median(cn, axis=1) >= 10
    lib = cn[good].sum(axis=0)
    norm_ref = np.median(np.log2((cn + 0.5) / lib * 1e8), axis=1)

    per_sample, ev_rows, call_rows = [], [], []
    tot = defaultdict(lambda: defaultdict(float))
    for r in tumors.itertuples():
        sid = r.sample_id
        cp = find_calls(a.calls, sid)
        if cp is None or sid not in cov.columns:
            continue
        t = truth[truth["sample"] == sid]
        tl = assign(bed, t, "log2")
        has = ~np.isnan(tl) & good
        base = np.median(tl[has])
        tl = tl - base
        calls = read_calls(cp)
        calls = calls[calls.loglikelihood >= a.min_loglik]
        calls["state"] = np.sign(calls.CN_change - 2).astype(int)
        cstate = assign(bed, calls, "state", default=0).astype(int)
        offset = float(np.median(tl[has & (cstate == 0)])) if (has & (cstate == 0)).any() else 0.0
        if a.baseline == "clincnv":
            tl = tl - offset  # truth 0 = the copy level ClinCNV calls 2
        tstate = np.where(tl <= -a.thr, -1, np.where(tl >= a.thr, 1, 0))
        # exome log ratio for the truth flag, centred like the truth
        x = cov[sid].values.astype(float)
        er = np.log2((x + 0.5) / x[good].sum() * 1e8) - norm_ref
        nz = has & (cstate == 0)
        er = er - np.median(er[nz if (a.baseline == "clincnv" and nz.any()) else has])
        # truth CNA segments: runs over the targets that have truth
        idx = np.where(has)[0]
        flagged = np.zeros(len(bed), bool)
        segs = []
        for i0, i1, st in runs(tstate[idx]):
            ii = idx[i0:i1]
            if st == 0:
                continue
            m = np.median(er[ii])
            bad = (st * m) < a.flag_eps
            flagged[ii] = bad
            frac = np.mean(cstate[ii] == st)
            segs.append((st, len(ii), bad, frac, m))
            ev_rows.append((sid, bed.chr[ii[0]], bed.start[ii[0]], bed.end[ii[-1]], st, len(ii), int(bad),
                            round(frac, 3), round(float(m), 3), round(float(np.median(tl[ii])), 3)))
        # calls: event precision
        cev = []
        for c in calls.itertuples():
            ii = np.where((bed.chr.values == c.chr) & (bed.mid.values >= c.start) & (bed.mid.values < c.end) & has)[0]
            if not len(ii) or c.state == 0:
                continue
            ok = np.mean(c.state * tl[ii] >= a.thr / 2) >= 0.5
            cev.append((c.state, ok, len(ii)))
            call_rows.append((sid, c.chr, c.start, c.end, c.CN_change, float(c.Purity), c.loglikelihood, len(ii),
                              int(ok), round(float(np.median(tl[ii])), 3)))
        neutral = has & (cstate == 0)
        row = {"sample": sid, "cell_line": r.cell_line_name, "lineage": r.oncotree_lineage,
               "array_vs_clincnv_baseline": round(offset, 3),
               "n_calls": len(calls), "frac_called": round(float(np.mean(cstate[has] != 0)), 3),
               "frac_truth_cna": round(float(np.mean(tstate[has] != 0)), 3)}
        for d, name in ((-1, "loss"), (1, "gain")):
            for ver, keep in (("raw", has), ("corr", has & ~flagged)):
                tp_t = np.sum(keep & (tstate == d) & (cstate == d))
                pos_t = np.sum(keep & (tstate == d))
                tot[(ver, name)]["tp_t"] += tp_t
                tot[(ver, name)]["pos_t"] += pos_t
                ev = [e for e in segs if e[0] == d and e[1] >= a.min_targets and (ver == "raw" or not e[2])]
                tot[(ver, name)]["ev"] += len(ev)
                tot[(ver, name)]["ev_found"] += sum(e[3] >= 0.5 for e in ev)
                row[f"{name}_{ver}_target_recall"] = round(tp_t / pos_t, 3) if pos_t else np.nan
            called = has & (cstate == d)
            ok = called & (d * tl >= a.thr / 2)
            tot[("raw", name)]["call_t"] += called.sum()
            tot[("raw", name)]["call_ok_t"] += ok.sum()
            ce = [c for c in cev if c[0] == d]
            tot[("raw", name)]["calls"] += len(ce)
            tot[("raw", name)]["calls_ok"] += sum(c[1] for c in ce)
            row[f"{name}_target_precision"] = round(ok.sum() / called.sum(), 3) if called.sum() else np.nan
        per_sample.append(row)

    ps = pd.DataFrame(per_sample)
    ps.to_csv(a.out + "_per_sample.tsv", sep="\t", index=False)
    pd.DataFrame(ev_rows, columns=["sample", "chr", "start", "end", "truth_state", "n_targets", "flagged_no_exome_change",
                                   "frac_called_same", "exome_log2", "array_log2"]).to_csv(
        a.out + "_truth_segments.tsv", sep="\t", index=False)
    pd.DataFrame(call_rows, columns=["sample", "chr", "start", "end", "CN", "purity", "loglik", "n_targets_with_truth",
                                     "correct", "array_log2"]).to_csv(a.out + "_calls.tsv", sep="\t", index=False)
    lines = ["direction\ttruth\ttarget_recall\tevent_recall\tevents\ttarget_precision\tevent_precision\tcalls"]
    for name in ("loss", "gain"):
        pr = tot[("raw", name)]
        for ver in ("raw", "corr"):
            t = tot[(ver, name)]
            lines.append(f"{name}\t{ver}\t{t['tp_t']/max(t['pos_t'],1):.3f}\t{t['ev_found']/max(t['ev'],1):.3f}\t"
                         f"{int(t['ev'])}\t{pr['call_ok_t']/max(pr['call_t'],1):.3f}\t"
                         f"{pr['calls_ok']/max(pr['calls'],1):.3f}\t{int(pr['calls'])}")
    open(a.out + "_summary.tsv", "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))
    print(f"tumors scored: {len(ps)}; median |baseline offset| {ps.array_vs_clincnv_baseline.abs().median():.3f}")


if __name__ == "__main__":
    main()
