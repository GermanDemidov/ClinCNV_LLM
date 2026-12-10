#!/usr/bin/env python3
"""Overview figures of a simulated somatic cohort (simulate_cohorts.py) for the benchmark reports.

  <label>_cna_frequency.png       percent of tumors with a loss (total copy number < 2) and with a gain
                                  (> 2) at each target, from the truth; subclonal CNAs count too,
                                  copy-neutral LOH (2/0) counts as neither
  <label>_example_<sample>.png    whole-tumor view of one representative tumor (log2 ratio, BAF,
                                  truth and ClinCNV calls coloured by clonality), as in the main report

Usage:
  python3 helper_scripts/cohort_overview.py --sim sim40 --res res40 --label cohort_sim40 --out doc/benchmark/images
  python3 helper_scripts/cohort_overview.py --sim simTO --mode tumor_only --res res_to --label cohort_tumor_only \\
      --out doc/benchmark/images

The representative tumor (unless --sample is given) is the one whose altered fraction of the genome
is closest to the cohort median, among tumors with the most common number of clones.
"""
import argparse
import os
import sys
from collections import Counter, defaultdict

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import compare_simulation as cs  # noqa: E402
import benchmark_report as br  # noqa: E402

GAIN = "#d62728"
LOSS = "#1f77b4"


def load(sim, mode):
    bed = cs.read_bed(os.path.join(sim, "bed.bed"))
    folder = os.path.join(sim, mode)
    samples = cs.read_tsv(os.path.join(folder, "truth_samples.tsv"))
    tumors = [s for s in samples if s["sample"].endswith("_T")]
    truth = defaultdict(list)
    for r in cs.read_tsv(os.path.join(folder, "truth_cnvs.tsv")):
        if r["origin"] == "somatic":
            truth[r["sample"]].append(r)
    return bed, folder, tumors, truth


def state_matrix(bed, tumors, truth):
    """Per target and tumor: -1 loss, +1 gain, 0 otherwise."""
    m = np.zeros((len(bed[0]), len(tumors)), int)
    for j, s in enumerate(tumors):
        for t in truth[s["sample"]]:
            cn = int(t["total_cn"])
            if cn != 2:
                m[cs.targets_in(bed, t["chr"], int(t["start"]), int(t["end"])), j] = 1 if cn > 2 else -1
    return m


def plot_frequency(bed, genome, m, title, path):
    chroms, starts, _ = bed
    auto = ~np.isin(chroms, ["chrX", "chrY"])
    x = np.array([genome.pos(c, s) for c, s in zip(chroms, starts)])[auto]
    gain = 100 * (m[auto] > 0).mean(axis=1)
    loss = 100 * (m[auto] < 0).mean(axis=1)
    fig, ax = plt.subplots(figsize=(14, 3.2))
    ax.fill_between(x, 0, gain, step="mid", color=GAIN, lw=0, alpha=0.85, label="gain (total copy number > 2)")
    ax.fill_between(x, 0, -loss, step="mid", color=LOSS, lw=0, alpha=0.85, label="loss (total copy number < 2)")
    ax.axhline(0, color="#999", lw=0.6)
    ax.axhline(50, color="#bbb", lw=0.6, ls=":")
    ax.axhline(-50, color="#bbb", lw=0.6, ls=":")
    for c in genome.offset:
        ax.axvline(genome.offset[c], color="#ddd", lw=0.5, zorder=0)
    ax.set_xlim(0, genome.total)
    ax.set_ylim(-100, 100)
    ax.set_yticks([-100, -50, 0, 50, 100])
    ax.set_yticklabels(["100%", "50%", "0", "50%", "100%"], fontsize=8)
    ax.set_ylabel("% of tumors\nloss  |  gain", fontsize=9)
    ax.set_xticks([p for p, _ in genome.ticks])
    ax.set_xticklabels([l for _, l in genome.ticks], fontsize=7)
    ax.tick_params(axis="x", length=0)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    ax.legend(loc="upper right", fontsize=8, frameon=False, ncol=2)
    ax.set_title(title, loc="left", fontsize=10)
    fig.tight_layout()
    fig.savefig(path, dpi=100)
    plt.close(fig)


def pick_sample(bed, tumors, m):
    fga = (m != 0).mean(axis=0)
    common = Counter(s["n_clones"] for s in tumors).most_common(1)[0][0]
    med = np.median(fga)
    cand = [j for j, s in enumerate(tumors) if s["n_clones"] == common]
    return tumors[min(cand, key=lambda j: abs(fga[j] - med))]["sample"], fga


def example(args, bed, genome, folder, tumors, truth, sample, path):
    s = next(t for t in tumors if t["sample"] == sample)
    chroms, starts, _ = bed
    auto = ~np.isin(chroms, ["chrX", "chrY"])
    x = np.array([genome.pos(c, p) for c, p in zip(chroms, starts)])
    true_f = sorted([float(f) for f in s["cell_fractions"].split(";")], reverse=True)
    if args.mode == "tumor_normal":
        pair = s["paired_normal"]
        names_n, ncov = br.read_cov(os.path.join(folder, "normal.cov"))
        names_t, tcov = br.read_cov(os.path.join(folder, "tumor.cov"))
        t, nrm = tcov[:, names_t.index(sample)], ncov[:, names_n.index(pair)]
        tn, nn = t / np.median(t[auto]), nrm / np.median(nrm[auto])
        ratio = np.log2((tn + 1e-3) / (nn + 1e-3))
        bc, bp, bf = br.read_baf(os.path.join(folder, "bafs", sample + ".tsv"))
        _, _, nbf = br.read_baf(os.path.join(folder, "bafs", pair + ".tsv"))
        het = (nbf > 0.3) & (nbf < 0.7)
        header, calls = cs.read_calls(cs.result_file(args.res, "tumor_normal", sample, pair))
        hdr = next((l for l in header if "clonality by BAF" in l), "")
        inferred = sorted({float(v) for v in hdr.split(":")[-1].split(";") if v.strip() and float(v) > 0},
                          reverse=True)
        labels = {}
    else:
        # tumor-only: the tumor against the median of the background normals, BAF of the tumor alone
        names, cov = br.read_cov(os.path.join(folder, "normal.cov"))
        normals = [j for j, n in enumerate(names) if n.endswith("_N")]
        scaled = cov[:, normals] / np.median(cov[auto][:, normals], axis=0)
        t = cov[:, names.index(sample)]
        ratio = np.log2((t / np.median(t[auto]) + 1e-3) / (np.median(scaled, axis=1) + 1e-3))
        bc, bp, bf = br.read_baf(os.path.join(folder, "bafs", sample + ".tsv"))
        het = (bf > 0.05) & (bf < 0.95)
        header, calls = cs.read_calls(cs.result_file(args.res, "tumor_only", sample))
        inferred = sorted({cs.fnum(c.get("Purity")) for c in calls if 0 < cs.fnum(c.get("Purity")) < 1},
                          reverse=True)
        labels = dict(ratio_label="log2 tumor /\nnormal median", baf_label="tumor BAF\n(not hom.)",
                      clon_key="Purity")
    bx = np.array([genome.pos(c, p) for c, p in zip(bc[het], bp[het])])
    title = "%s (%s), %s: true clones %s, inferred %s" % (
        sample, s["sex"], args.label_text or args.label, "/".join("%.2f" % f for f in true_f),
        "/".join("%.3g" % f for f in inferred) or "-")
    br.draw_whole_tumor(genome, x[auto], ratio[auto], bx, bf[het], truth[sample], calls, title, path, **labels)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sim", required=True, help="simulate_cohorts.py --out folder")
    ap.add_argument("--mode", default="tumor_normal", choices=["tumor_normal", "tumor_only"])
    ap.add_argument("--res", help="ClinCNV --out folder of that cohort (for the example)")
    ap.add_argument("--label", required=True, help="file name prefix")
    ap.add_argument("--label-text", help="cohort name in the figure titles (default: --label)")
    ap.add_argument("--out", required=True)
    ap.add_argument("--sample", help="example tumor (default: a representative one)")
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    bed, folder, tumors, truth = load(args.sim, args.mode)
    genome = br.Genome(bed)
    m = state_matrix(bed, tumors, truth)
    name = args.label_text or args.label
    plot_frequency(bed, genome, m, "%s: percent of the %d tumors with a loss (down) or a gain (up), by target"
                   % (name, len(tumors)), os.path.join(args.out, "%s_cna_frequency.png" % args.label))
    sample, fga = pick_sample(bed, tumors, m)
    sample = args.sample or sample
    j = [t["sample"] for t in tumors].index(sample)
    print("%s: example %s, altered fraction %.2f (cohort median %.2f)" % (args.label, sample, fga[j], np.median(fga)))
    if args.res:
        example(args, bed, genome, folder, tumors, truth, sample,
                os.path.join(args.out, "%s_example_%s.png" % (args.label, sample)))


if __name__ == "__main__":
    main()
