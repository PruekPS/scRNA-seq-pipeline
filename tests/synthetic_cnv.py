#!/usr/bin/env python3
"""Checks of scripts/05e_infer_cnv.py with planted copy-number changes.

Genome: chromosomes 1-19 and X with 300 genes each, plus MT and an unplaced contig that must be
dropped. Three samples. Reference types (T cell, Endothelial, Macrophage) are normal. Fibroblast
(the control group) and Epithelial are normal but each has a strong expression programme of 300
genes scattered over the genome, plus mild regional expression domains (x1.2 over five 150-gene
blocks), as real lineages have (the usual false alarm). Tumour carries a whole-chromosome gain (chr3, x1.6), a whole-chromosome loss
(chr7, x0.5) and a gain of the second half of chr11, plus its own scattered programme.

Checks: Tumour is called CNV-like and Epithelial is "like control lineages"; the planted gain, loss and half-chromosome
gain are recovered and untouched chromosomes stay flat; MT and the unplaced contig are dropped and
X kept; most tumour cells are cnv_high and few fibroblasts are; a CSV position table gives the
same call; one sample only still works (random split); without control groups nothing is called
CNV-like and a note says why; clear errors for an unknown label and for
positions that do not match the genes.

Usage: python tests/synthetic_cnv.py OUT_DIR
"""
import pathlib
import subprocess
import sys

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

REPO = pathlib.Path(__file__).resolve().parent.parent
SCRIPT = REPO / "scripts" / "05e_infer_cnv.py"
CHROMS = [str(i) for i in range(1, 20)] + ["X"]
PER = 300
results = []


def check(name, ok, detail=""):
    results.append(bool(ok))
    print(f"{'PASS' if ok else 'FAIL'}  {name}: {detail}")


def main():
    out = pathlib.Path(sys.argv[1]).resolve()
    out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(5)

    chrom = np.repeat(CHROMS, PER).tolist() + ["MT"] * 13 + ["Un_contig1"] * 40
    start = [k * 10_000 + 1 for c in CHROMS for k in range(PER)] + list(range(1, 14)) + list(range(1, 41))
    n_genes = len(chrom)
    names = [f"G{i}" for i in range(n_genes)]
    ids = [f"ENSXX{i:08d}" for i in range(n_genes)]
    chrom = np.array(chrom)
    base = rng.lognormal(0, 1.2, n_genes)

    mult = {t: np.ones(n_genes) for t in ["T cell", "Endothelial", "Macrophage", "Fibroblast", "Epithelial", "Tumour"]}
    genome = np.arange(PER * len(CHROMS))
    for t, k in [("T cell", 0), ("Endothelial", 1), ("Macrophage", 2)]:
        mult[t][rng.choice(genome, 150, replace=False)] *= 4
    mult["Fibroblast"][rng.choice(genome, 300, replace=False)] *= 6
    mult["Epithelial"][rng.choice(genome, 300, replace=False)] *= 6
    for t in ["Fibroblast", "Epithelial"]:  # regional co-expression domains, not copy number
        for b0 in rng.choice(np.arange(0, PER * len(CHROMS) - 150, 150), 5, replace=False):
            mult[t][b0:b0 + 150] *= 1.2
    mult["Tumour"][rng.choice(genome, 300, replace=False)] *= 6
    mult["Tumour"][chrom == "3"] *= 1.6
    mult["Tumour"][chrom == "7"] *= 0.5
    i11 = np.where(chrom == "11")[0]
    mult["Tumour"][i11[PER // 2:]] *= 1.6

    sizes = {"T cell": 200, "Endothelial": 200, "Macrophage": 150, "Fibroblast": 150, "Epithelial": 150, "Tumour": 200}
    X, obs = [], []
    for s in ["S1", "S2", "S3"]:
        for t, n in sizes.items():
            rate = base * mult[t]
            rate = rate / rate.sum()
            depth = rng.lognormal(np.log(3000), 0.5, (n, 1))
            X.append(rng.poisson(rate * depth))
            obs += [(t, s)] * n
    X = sp.csr_matrix(np.vstack(X).astype(np.float32))
    obs = pd.DataFrame(obs, columns=["cell_type", "sample"], index=[f"c{i}" for i in range(X.shape[0])])
    a = ad.AnnData(X.copy(), obs=obs, var=pd.DataFrame({"gene_ids": ids}, index=names))
    a.layers["counts"] = X
    a.write_h5ad(out / "cnv_input.h5ad")
    a[a.obs["sample"] == "S1"].copy().write_h5ad(out / "cnv_one_sample.h5ad")

    with open(out / "genes.gtf", "w") as fh:
        for g, i, c, st in zip(names, ids, chrom, start):
            fh.write(f'{c}\tsrc\tgene\t{st}\t{st + 500}\t.\t+\t.\tgene_id "{i}"; gene_name "{g}";\n')
    pd.DataFrame({"gene": names, "chrom": chrom, "start": start}).to_csv(out / "positions.csv", index=False)
    pd.DataFrame({"gene": [f"Other{i}" for i in range(n_genes)], "chrom": chrom, "start": start}).to_csv(
        out / "positions_wrong.csv", index=False)

    def run(tag, inp="cnv_input.h5ad", pos="genes.gtf", *extra, controls=("--control-groups", "Fibroblast")):
        o = out / f"{tag}.h5ad"
        r = subprocess.run([sys.executable, str(SCRIPT), "--input", str(out / inp), "--output", str(o),
                            "--gene-positions", str(out / pos), "--groupby", "cell_type",
                            "--reference-groups", "T cell", "Endothelial", "Macrophage",
                            "--plot-dir", str(out / f"plots_{tag}"), "--n-null", "100", *controls, *extra],
                           capture_output=True, text=True, cwd=REPO / "scripts")
        summ = None
        if r.returncode == 0:
            summ = pd.read_csv(out / f"plots_{tag}" / "cnv_group_summary.csv").set_index("group")
        return r, summ

    r, summ = run("gtf")
    if summ is None:
        check("step runs", False, r.stderr[-800:])
        return
    calls = summ["call"].to_dict()
    check("Tumour called CNV-like; Epithelial (scattered programme) like the control lineage",
          calls.get("Tumour") == "CNV-like" and calls.get("Epithelial") == "like control lineages"
          and calls.get("Fibroblast") == "control", calls)
    cm = pd.read_csv(out / "plots_gtf" / "cnv_chromosome_medians.csv", dtype={"chrom": str}).set_index("chrom")["Tumour"]
    flat = cm.drop(["3", "7", "11"])
    check("chr3 gain and chr7 loss recovered, other chromosomes flat",
          cm["3"] > 0.4 and cm["7"] < -0.6 and flat.abs().max() < 0.15,
          f"chr3 {cm['3']:.2f}, chr7 {cm['7']:.2f}, largest other {flat.abs().max():.2f}")
    prof = pd.read_csv(out / "plots_gtf" / "cnv_group_profiles.csv", dtype={"chrom": str})
    c11 = prof[prof.chrom == "11"].sort_values("start")["Tumour"].to_numpy()
    half = len(c11) // 2
    check("half-chromosome gain on chr11 recovered", c11[half + 60:].mean() - c11[: half - 60].mean() > 0.3,
          f"second half minus first half {c11[half + 60:].mean() - c11[: half - 60].mean():.2f}")
    check("MT and unplaced contig dropped, X kept", set(prof.chrom) == set(CHROMS), sorted(set(prof.chrom)))
    cells = pd.read_csv(out / "plots_gtf" / "cnv_cell_scores_by_group.csv").set_index("group")["share_high"]
    check("most tumour cells cnv_high, few fibroblasts or epithelial cells, held-out about 5%",
          cells["Tumour"] > 0.9 and cells["Fibroblast"] < 0.15 and cells["Epithelial"] < 0.15 and cells["Held-out reference"] < 0.1, cells.round(2).to_dict())
    o = ad.read_h5ad(out / "gtf.h5ad")
    check("obs cnv_score and cnv_high written; figure and tables written",
          {"cnv_score", "cnv_high"} <= set(o.obs.columns) and (out / "plots_gtf" / "Fig_cnv.pdf").exists()
          and (out / "plots_gtf" / "cnv_group_profiles.csv").exists())

    r, s2 = run("csv", "cnv_input.h5ad", "positions.csv")
    check("CSV position table gives the same calls", s2 is not None and s2["call"].to_dict() == calls,
          s2["call"].to_dict() if s2 is not None else r.stderr[-300:])
    r, s3 = run("one", "cnv_one_sample.h5ad")
    check("one sample: random split note, Tumour still CNV-like",
          s3 is not None and "random two-way split" in r.stdout and s3.loc["Tumour", "call"] == "CNV-like",
          s3["call"].to_dict() if s3 is not None else r.stderr[-300:])
    r, s4 = run("noctl", controls=())
    check("no control groups: nothing CNV-like, a note explains, cell scores skipped",
          s4 is not None and "CNV-like" not in set(s4["call"]) and s4.loc["Tumour", "call"] == "above noise (no control groups)"
          and "no --control-groups" in r.stdout and "cell scores skipped" in r.stdout,
          s4["call"].to_dict() if s4 is not None else r.stderr[-300:])
    r, _ = run("badlabel", "cnv_input.h5ad", "genes.gtf", "--test-groups", "Tumor")
    check("unknown label stops with the labels present", r.returncode != 0 and "Tumor" in r.stderr and "Tumour" in r.stderr)
    r, _ = run("wrongpos", "cnv_input.h5ad", "positions_wrong.csv")
    check("positions that match no genes stop with advice", r.returncode != 0 and "same" in r.stderr and "species" in r.stderr,
          r.stderr.strip()[-200:])


if __name__ == "__main__":
    main()
    print(f"\n{sum(results)}/{len(results)} checks passed")
    sys.exit(0 if results and all(results) else 1)
