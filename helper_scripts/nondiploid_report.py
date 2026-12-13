#!/usr/bin/env python3
"""Report "Working with non-diploid tumors": simulated near-triploid and whole-genome-doubled (WGD) tumors,
called without and with --triploid / --WGD, and the ##Baseline likelihoods line that tells them apart.

Usage:
  python3 helper_scripts/nondiploid_report.py --cohort tsim:R1def:R1flag --cohort tsim2:R2def:R2flag \\
      --plot-cohort tsim --out doc/nondiploid_tumors

--cohort SIM:RES_DEFAULT:RES_FLAG: simulate_cohorts.py output (with --wgd-tumors, --triploid-tumors and
--somatic-snvs), a ClinCNV tumor-normal run without flags (each pair with --normalSample/--tumorSample),
and runs of the non-diploid tumors with their flag (--WGD for wgd, --triploid for triploid tumors) into
one --out folder. Genome plots are drawn for the tumors of --plot-cohort. Needs numpy and matplotlib.
"""

import argparse
import os
import re
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import benchmark_report as br  # noqa: E402
import compare_simulation as cs  # noqa: E402

AUTOSOMES = ["chr%d" % i for i in range(1, 23)]
BASE = {"wgd": (2, 2), "triploid": (2, 1), "diploid": (1, 1)}
FLAG = {"wgd": "--WGD", "triploid": "--triploid", "diploid": ""}
COLORS = {"truth": "#1f77b4", "default": "#d62728", "flag": "#2ca02c"}


def tumor_type(s):
    return "wgd" if s.get("wgd") == "1" else ("triploid" if s.get("triploid") == "1" else "diploid")


def per_target(bed, calls, key, default):
    out = np.full(len(bed[0]), default, float)
    for c in calls:
        out[cs.targets_in(bed, c["chr"], int(c["start"]), int(c["end"]))] = cs.fnum(c.get(key), default)
    return out


def truth_targets(bed, truth, purity, kind):
    """absolute total and minor CN of the main tumor cells, cell fraction, average CN over all cells"""
    a0, b0 = BASE[kind]
    n = len(bed[0])
    total, minor = np.full(n, float(a0 + b0)), np.full(n, float(min(a0, b0)))
    frac = np.full(n, purity)
    avg = np.full(n, (1 - purity) * 2 + purity * (a0 + b0))
    for t in truth:
        idx = cs.targets_in(bed, t["chr"], int(t["start"]), int(t["end"]))
        f, cn = float(t["cell_fraction"]), int(t["total_cn"])
        total[idx], minor[idx], frac[idx] = cn, int(t["minor_cn"]), f
        avg[idx] = (1 - purity) * 2 + (purity - f) * (a0 + b0) + f * cn
    return total, minor, frac, avg


def baseline_line(header):
    line = next((l for l in header if l.startswith("##Baseline likelihoods")), "")
    vals = {h: float(v) for h, v in re.findall(r"(1/1|2/1|2/2): ([0-9.]+) \(P", line)}
    best = re.search(r"best: ([0-9/]+)", line)
    snv = re.search(r"SNV part: ([^)]*)\)", line)
    return vals, best.group(1) if best else "NA", snv.group(1) if snv else "", line


def load_cohort(sim, res_def, res_flag):
    bed = cs.read_bed(os.path.join(sim, "bed.bed"))
    folder = os.path.join(sim, "tumor_normal")
    samples = [s for s in cs.read_tsv(os.path.join(folder, "truth_samples.tsv")) if s["paired_normal"]]
    truth = {}
    for r in cs.read_tsv(os.path.join(folder, "truth_cnvs.tsv")):
        if r["origin"] == "somatic":
            truth.setdefault(r["sample"], []).append(r)
    auto = np.isin(bed[0], AUTOSOMES)
    rows = []
    for s in samples:
        name, pair, kind = s["sample"], s["paired_normal"], tumor_type(s)
        p = float(s["purity"])
        total, minor, frac, avg = truth_targets(bed, truth.get(name, []), p, kind)
        clonal = auto & (frac >= p - 1e-6)
        r = {"name": name, "pair": pair, "kind": kind, "purity": p, "sim": sim, "truth": truth.get(name, []),
             "fractions": s["cell_fractions"], "t_total": total, "t_minor": minor, "t_avg": avg,
             "t_ploidy": float(np.mean(total[clonal]))}
        for tag, res in (("default", res_def), ("flag", res_flag)):
            path = cs.result_file(res, "tumor_normal", name, pair)
            if not os.path.exists(path) or (tag == "flag" and kind == "diploid"):
                continue
            header, calls = cs.read_calls(path)
            base = (1, 1) if tag == "default" else BASE[kind]
            c_total = per_target(bed, calls, "tumor_CN_change", sum(base))
            r[tag] = {"calls": calls, "header": header,
                      "cn_ok": float(np.mean(c_total[clonal] == total[clonal])),
                      "ploidy": float(np.mean(c_total[clonal])),
                      "clones": next((l.split(":", 1)[1].strip() for l in header if l.startswith("##clonality")), "")}
            if tag == "default":
                r["bl"] = baseline_line(header)
            else:
                r["flag_purity"] = next((float(x) for x in re.findall(r"purity of the 2/1 cells used: ([0-9.]+)",
                                                                       " ".join(header))), None)
        rows.append(r)
    return bed, rows


def plot_genome(bed, genome, cov, r, path):
    names_n, ncov, names_t, tcov, _ = cov
    chroms, starts, _ = bed
    auto = np.isin(chroms, AUTOSOMES)
    t = tcov[:, names_t.index(r["name"])]
    nrm = ncov[:, names_n.index(r["pair"])]
    ratio = np.log2((t / np.median(t[auto]) + 1e-3) / (nrm / np.median(nrm[auto]) + 1e-3))
    x = np.array([genome.pos(c, s) for c, s in zip(chroms, starts)])
    kind, p = r["kind"], r["purity"]
    a0, b0 = BASE[kind]
    bc, bp, bf = br.read_baf(os.path.join(r["sim"], "tumor_normal", "bafs", r["name"] + ".tsv"))
    nbc, nbp, nbf = br.read_baf(os.path.join(r["sim"], "tumor_normal", "bafs", r["pair"] + ".tsv"))
    het = (nbf > 0.3) & (nbf < 0.7)
    bx = np.array([genome.pos(c, q) for c, q in zip(bc[het], bp[het])])
    flag = FLAG[kind]
    fig, axes = plt.subplots(4, 1, figsize=(15, 9), sharex=True, gridspec_kw={"height_ratios": [3, 2, 2.2, 2.2]})
    ax = axes[0]
    ax.scatter(x[auto], ratio[auto], s=0.4, color="#888", alpha=0.5, rasterized=True)
    base_avg = (1 - p) * 2 + p * (a0 + b0)
    ax.plot(x[auto], np.log2(r["t_avg"][auto] / base_avg), color=COLORS["truth"], lw=2.5, label="truth")
    ax.plot(x[auto], np.log2(per_target(bed, r["default"]["calls"], "CN_change", 2) / 2)[auto], color=COLORS["default"],
            lw=1.0, label="ClinCNV default")
    if "flag" in r:
        fp = r.get("flag_purity") or p
        level = 2 + fp if kind == "triploid" else 2 + 2 * fp
        if kind == "wgd":
            clones = [float(c) for c in re.findall(r"[0-9.]+", r["flag"]["clones"])]
            level = 2 + 2 * (max(clones) if clones else p)
        ax.plot(x[auto], np.log2(per_target(bed, r["flag"]["calls"], "CN_change", level) / level)[auto],
                color=COLORS["flag"], lw=1.0, ls="--", label="ClinCNV " + flag)
    ax.set_ylim(-1.6, 1.6)
    ax.set_ylabel("log2 tumor / normal\n(median = 0)")
    ax.legend(loc="upper right", fontsize=8, ncol=3)
    axes[1].scatter(bx, bf[het], s=0.4, color="#555", alpha=0.5, rasterized=True)
    axes[1].set_ylim(0, 1)
    axes[1].set_ylabel("tumor BAF\n(het in normal)")
    ax = axes[2]
    ax.plot(x, np.minimum(r["t_total"], 8), color=COLORS["truth"], lw=2.5, label="truth (%d/%d default)" % (a0, b0))
    ax.plot(x, np.minimum(per_target(bed, r["default"]["calls"], "tumor_CN_change", 2), 8), color=COLORS["default"],
            lw=1.0, label="default (1/1)")
    if "flag" in r:
        ax.plot(x, np.minimum(per_target(bed, r["flag"]["calls"], "tumor_CN_change", a0 + b0), 8), color=COLORS["flag"],
                lw=1.0, ls="--", label="%s (%d/%d)" % (flag, a0, b0))
    ax.set_ylim(-0.3, 8.5)
    ax.set_yticks(range(0, 9, 2))
    ax.set_ylabel("tumor copy number\n(capped at 8)")
    ax.legend(loc="upper right", fontsize=8, ncol=3)
    ax = axes[3]
    ax.plot(x, r["t_minor"], color=COLORS["truth"], lw=2.5, label="truth")
    ax.plot(x, per_target(bed, r["default"]["calls"], "minor_CN_allele", 1), color=COLORS["default"], lw=1.0, label="default")
    if "flag" in r:
        ax.plot(x, per_target(bed, r["flag"]["calls"], "minor_CN_allele", min(a0, b0)), color=COLORS["flag"], lw=1.0,
                ls="--", label=flag)
    ax.set_ylim(-0.3, 3.5)
    ax.set_ylabel("minor allele\ncopy number")
    for a in axes:
        for c in genome.offset:
            a.axvline(genome.offset[c], color="#ccc", lw=0.5)
    axes[3].set_xticks([q for q, _ in genome.ticks])
    axes[3].set_xticklabels([l for _, l in genome.ticks], fontsize=7)
    axes[3].set_xlim(0, genome.total)
    fig.suptitle("%s: %s, purity %.3f, cell fractions %s" % (r["name"], {"wgd": "tetraploid (WGD)", "triploid": "near-triploid",
                 "diploid": "diploid"}[kind], p, r["fractions"]), fontsize=10)
    fig.tight_layout()
    fig.savefig(path, dpi=90)
    plt.close(fig)


def plot_vaf(rows, path):
    """somatic SNV VAFs outside the calls of the right baseline run, with the clonal peaks each reading expects"""
    fig, axes = plt.subplots(1, len(rows), figsize=(4.8 * len(rows), 3.4), squeeze=False)
    for ax, r in zip(axes[0], rows):
        calls = r["flag"]["calls"] if r["kind"] != "diploid" and r.get("flag") else r["default"]["calls"]
        v = []
        for l in open(os.path.join(r["sim"], "tumor_normal", "bafs", r["name"] + "_somatic.tsv")):
            f = l.rstrip("\n").split("\t")
            if f[0] in AUTOSOMES and int(f[5]) >= 20 and not any(
                    c["chr"] == f[0] and int(c["start"]) <= int(f[1]) <= int(c["end"]) for c in calls):
                v.append(float(f[4]))
        ax.hist(v, bins=np.arange(0, 0.8, 0.0125), color="#999")
        p = r["purity"]
        a0, b0 = BASE[r["kind"]]
        C = (a0 + b0) * p + 2 * (1 - p)
        for m in range(1, max(a0, b0) + 1):
            ax.axvline(m * p / C, color=COLORS["truth"], lw=1.5, ls="-" if m == 1 else "--",
                       label="truth: clonal SNV on %d of %d copies" % (m, a0 + b0))
        ax.set_title("%s (%s), purity %.2f, %d SNVs" % (r["name"], r["kind"], p, len(v)), fontsize=9)
        ax.set_xlabel("VAF of somatic SNVs outside calls")
        ax.legend(fontsize=6, loc="upper right")
    fig.tight_layout()
    fig.savefig(path, dpi=100)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--cohort", action="append", required=True, help="SIM:RES_DEFAULT:RES_FLAG")
    ap.add_argument("--plot-cohort", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    cohorts = []
    for spec in args.cohort:
        sim, rd, rf = spec.split(":")
        bed, rows = load_cohort(sim, rd, rf)
        cohorts.append((sim, bed, rows))

    L = ["# Working with non-diploid tumors", "",
         "Generated by `helper_scripts/nondiploid_report.py`. ClinCNV calls copy numbers relative to a baseline: "
         "by default the tumor's most common allele-balanced level is taken as 1/1 (diploid). In a tumor without "
         "any 1/1 region that level is something else, and then every copy number is off: in a whole-genome-doubled "
         "(WGD) tumor it is 2/2, in a near-triploid tumor often 2/1. Coverage and BAF still fit, but the reading is "
         "wrong. This report shows how to recognise such tumors from ClinCNV's output and how to call them with "
         "`--WGD` (2/2 baseline) or `--triploid` (2/1 baseline). Flags and header lines are described in "
         "[somatic_CNA_analysis.md](../somatic_CNA_analysis.md#whole-genome-duplication).", "",
         "## Data", "",
         "Simulated tumor-normal exomes (`helper_scripts/simulate_cohorts.py`, see "
         "[simulation_testing.md](../simulation_testing.md#near-triploid-tumors-and-the-baseline-test)), 300 somatic "
         "SNVs per tumor:", "",
         "```",
         "python3 helper_scripts/simulate_cohorts.py --out tsim  --n 10 --seed 5 --cohorts tumor_normal,tumor_only \\",
         "    --wgd-tumors 3 --triploid-tumors 4 --somatic-snvs 300",
         "python3 helper_scripts/simulate_cohorts.py --out tsim2 --n 16 --seed 6 --cohorts tumor_normal \\",
         "    --wgd-tumors 6 --triploid-tumors 4 --somatic-snvs 300",
         "# every pair: Rscript clinCNV.R --normal ... --tumor ... --pair <all pairs> --bafFolder ... --bed ... \\",
         "#     --normalSample TNxx_N --tumorSample TNxx_T [--WGD | --triploid] --noPlot",
         "```", "",
         "In WGD tumors every tumor cell is 2/2 outside CNAs; 30% of the CNAs happened before the doubling (2/0, 4/0, 4/2). "
         "In near-triploid tumors every tumor cell is 2/1 outside CNAs; CNAs change one haplotype (1/1, 2/0, 3/1, 2/2, 4/2) "
         "or both (1/0, 3/2). Both kinds can have a subclone. Diploid tumors are the controls.", ""]

    # 1. recognise
    allrows = [r for _, _, rows in cohorts for r in rows]
    L += ["## 1. Is my tumor diploid? The `##Baseline likelihoods` line", "",
          "After calling, ClinCNV reads the run's baseline level three ways (1/1, 2/1, 2/2), fits every segment "
          "with its best allele-specific state and compares the totals, using coverage, BAF, ClinCNV's priors and the "
          "somatic SNVs. The table gives the best reading and how much worse (-2 log-likelihood) the other two are. "
          "Large numbers mean a clear decision.", "",
          "| cohort | tumor | truth | purity | best | 1/1 | 2/1 | 2/2 |", "|---|---|---|---|---|---|---|---|"]
    ok = {"wgd": [0, 0], "triploid": [0, 0], "diploid": [0, 0]}
    for r in allrows:
        vals, best, _, _ = r["bl"]
        want = "%d/%d" % BASE[r["kind"]]
        ok[r["kind"]][0] += best == want
        ok[r["kind"]][1] += 1
        cell = lambda h: ("**0**" if vals.get(h) == 0 else "{:,.0f}".format(vals[h])) if h in vals else "NA"
        L.append("| %s | %s | %s | %.2f | %s%s | %s | %s | %s |" % (
            os.path.basename(r["sim"]), r["name"][:4], want + {"wgd": " (WGD)", "triploid": " (triploid)", "diploid": ""}[r["kind"]],
            r["purity"], best, "" if best == want else " ✗", cell("1/1"), cell("2/1"), cell("2/2")))
    L += ["", "Right: %d of %d near-triploid, %d of %d diploid and %d of %d WGD tumors." % (
        ok["triploid"][0], ok["triploid"][1], ok["diploid"][0], ok["diploid"][1], ok["wgd"][0], ok["wgd"][1]), "",
          "**2/1 is clear-cut** (the other readings are thousands behind): a 2/1 level splits heterozygous SNPs to "
          "1/(2+P) and (1+P)/(2+P), which no 1/1 reading reproduces without many extra CNAs. **1/1 against 2/2 is "
          "close** (tens to a few hundred): a WGD tumor of purity p looks exactly like a diploid tumor whose main "
          "clone 2p/(1+p) split into two halves, in coverage, BAF and even SNV VAFs. What tips the balance are the "
          "priors (a diploid subclone at exactly half of the main clone is a coincidence, a WGD predicts it) and the "
          "somatic SNVs where the diploid reading has no such half clone. Without the SNVs, 4 of 9 WGD tumors are "
          "recognised. So the line suggests a `--triploid` rerun, but between 1/1 and 2/2 it only points to the "
          "`##WGD evidence` line.", ""]

    # 2. somatic SNVs
    sim0, bed0, rows0 = next(c for c in cohorts if c[0].rstrip("/").endswith(args.plot_cohort))
    pick = [next(r for r in rows0 if r["kind"] == k) for k in ("diploid", "triploid", "wgd")]
    plot_vaf(pick, os.path.join(args.out, "snv_vaf.png"))
    L += ["## 2. What the somatic SNVs show", "", "![SNV VAFs](snv_vaf.png)", "",
          "Somatic SNV VAFs in regions without a call, with the clonal peaks of the true baseline: one peak at P/2 in "
          "a diploid tumor; two in a near-triploid one (SNVs on 1 or on both copies of the duplicated haplotype, at "
          "P/(2+P) and 2P/(2+P)); two in a WGD tumor (after and before the doubling, P/(2+2P) and 2P/(2+2P)). The "
          "SNV part of `##Baseline likelihoods` checks which reading's peaks the SNVs fall on.", ""]

    # 3. fix
    L += ["## 3. Calling them right: `--WGD` and `--triploid`", "",
          "Share of clonal autosomal targets with the right total copy number, and the ploidy of the calls (clonal targets):", "",
          "| cohort | tumor | type | purity | default | with flag | ploidy truth / default / flag |", "|---|---|---|---|---|---|---|"]
    for r in allrows:
        if r["kind"] == "diploid" or "flag" not in r:
            continue
        L.append("| %s | %s | %s | %.2f | %.1f%% | %.1f%% (`%s`) | %.2f / %.2f / %.2f |" % (
            os.path.basename(r["sim"]), r["name"][:4], r["kind"], r["purity"], 100 * r["default"]["cn_ok"],
            100 * r["flag"]["cn_ok"], FLAG[r["kind"]], r["t_ploidy"], r["default"]["ploidy"], r["flag"]["ploidy"]))
    tri = [r for r in allrows if r["kind"] == "triploid" and r.get("flag_purity")]
    dip = [100 * r["default"]["cn_ok"] for r in allrows if r["kind"] == "diploid"]
    L += ["", ("Diploid tumors are right without a flag (%.1f-%.1f%% of clonal targets). " % (min(dip), max(dip))) + "`--triploid` estimates the purity of the 2/1 cells "
          "from the BAF of the arms at the median level: %s (truth %s), also at purity 0.4-0.5." % (
              ", ".join("%.3f" % r["flag_purity"] for r in tri), ", ".join("%.3f" % r["purity"] for r in tri)), ""]

    # 4. genome plots
    names_n, ncov = br.read_cov(os.path.join(sim0, "tumor_normal", "normal.cov"))
    names_t, tcov = br.read_cov(os.path.join(sim0, "tumor_normal", "tumor.cov"))
    cov = (names_n, ncov, names_t, tcov, None)
    genome = br.Genome(bed0)
    L += ["## 4. Whole-genome views", "",
          "From top to bottom: coverage ratio with the expected level (truth) and the levels of both runs; tumor BAF at "
          "the normal's heterozygous SNPs; absolute total copy number; minor allele copy number. Outside calls each run's "
          "default state is drawn. Deep drops without a truth line are germline deletions of the normal.", ""]
    for r in rows0:
        if r["kind"] == "diploid":
            continue
        png = "%s_genome.png" % r["name"]
        plot_genome(bed0, genome, cov, r, os.path.join(args.out, png))
        L += ["### %s (%s, purity %.2f)" % (r["name"], r["kind"], r["purity"]), "", "![%s](%s)" % (r["name"], png), "",
              "```", r["bl"][3]] + [l for l in r["default"]["header"] if l.startswith("##Triploid") or l.startswith("##WGD")] + ["```", ""]

    L += ["## 5. Real data", "",
          "On 100 CCLE cancer cell lines in tumor-only mode ([real-data tumor-only test](../benchmark/real_data_tumor_only_test.md)), "
          "the default baseline matched ABSOLUTE's clonal ploidy for 95% of near-diploid, 32% of near-triploid and none of "
          "the near-tetraploid lines. With `--triploid`, SF-295 and SNU-213 (ABSOLUTE ploidy 3.13 and 3.01) went from "
          "ploidy 2.00 to 3.05 and 3.00, and `##Baseline likelihoods` picked 2/1 for them and for RD-ES by more than 2,900.", "",
          "## How to work with a non-diploid tumor", "",
          "1. Run ClinCNV as usual and read the `##Baseline likelihoods`, `##Triploid evidence` and `##WGD evidence` lines.",
          "2. If 2/1 is best by a wide margin, or the triploid warning fires, rerun that tumor with `--triploid` "
          "(`--tumorSample`, plus `--normalSample` in tumor-normal mode).",
          "3. If 2/2 is ahead, or `##WGD evidence` suggests it (SNV score >= 20), rerun with `--WGD` and compare the two "
          "outputs: the copy numbers double, coverage and BAF fit equally well. Somatic SNVs (`<TumorID>_somatic.tsv`) "
          "are the best tie-breaker; without them, use other knowledge of the tumor (ploidy from another assay, "
          "histology).",
          "4. Look at the BAF plot: arms at the median level with BAF at 1/3 and 2/3 mean 2/1, at 1/2 mean 1/1 or 2/2.", ""]
    with open(os.path.join(args.out, "README.md"), "w") as fh:
        fh.write("\n".join(L) + "\n")


if __name__ == "__main__":
    main()
