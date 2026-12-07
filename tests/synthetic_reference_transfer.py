#!/usr/bin/env python3
"""Checks of scripts/04d_reference_label_transfer.py with a planted reference and query.

The reference has five cell types (A-E), each with 40 marker genes, human-style gene names.
The query has four of them (A-D) at a different sequencing depth and with a technology shift
(every query cell has 300 genes at 3x and 300 at 1/3 of the reference level), plus one type
(Novel) whose markers no reference type has. Query clusters are the true types.

Checks: with exact gene names, every known cluster gets its reference label and the novel
cluster is Unassigned (not forced onto the nearest type); the same with mouse-style query
names through a CSV ortholog table and through an MGI-format table; upper-case matching works;
a CELLxGENE-style reference (IDs as row names, symbols in feature_name, counts in .raw) works;
too few shared genes stops with advice; output columns and tables are written.

Usage: python tests/synthetic_reference_transfer.py OUT_DIR
"""
import pathlib
import subprocess
import sys

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

REPO = pathlib.Path(__file__).resolve().parent.parent
SCRIPT = REPO / "scripts" / "04d_reference_label_transfer.py"
N_GENES, N_MARK = 2000, 40
results = []


def check(name, ok, detail=""):
    results.append(bool(ok))
    print(f"{'PASS' if ok else 'FAIL'}  {name}: {detail}")


def simulate(types, n_per, depth, rng, base, programs, shift=None):
    X, lab = [], []
    for t in types:
        rate = np.tile(base if shift is None else base * shift, (n_per, 1))
        rate[:, programs[t]] *= 25
        rate /= rate.sum(1, keepdims=True)
        size = rng.lognormal(np.log(depth), 0.3, (n_per, 1))
        X.append(rng.poisson(rate * size))
        lab += [t] * n_per
    return sp.csr_matrix(np.vstack(X).astype(np.float32)), lab


def main():
    out = pathlib.Path(sys.argv[1]).resolve()
    out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(2)
    human = [f"GENE{i}" for i in range(N_GENES)]
    mouse = [f"Gene{i}" for i in range(N_GENES)]
    base = rng.lognormal(0, 1, N_GENES)
    programs = {t: np.arange(k * N_MARK, (k + 1) * N_MARK) for k, t in enumerate("ABCDE")}
    programs["Novel"] = np.arange(5 * N_MARK, 6 * N_MARK)

    rX, rlab = simulate("ABCDE", 300, 3000, rng, base, programs)
    ref = ad.AnnData(rX, obs=pd.DataFrame({"cell_type": rlab}, index=[f"r{i}" for i in range(len(rlab))]),
                     var=pd.DataFrame(index=human))
    ref.write_h5ad(out / "reference.h5ad")
    # CELLxGENE layout: Ensembl-like row names, symbols in var['feature_name'], counts in .raw,
    # normalised values in X
    cxg = ad.AnnData(rX.copy(), obs=ref.obs.copy(),
                     var=pd.DataFrame({"feature_name": human}, index=[f"ENSG{i:011d}" for i in range(N_GENES)]))
    cxg.raw = cxg.copy()
    cxg.X = sp.csr_matrix(np.log1p(cxg.X.toarray() / cxg.X.sum(1).A * 1e4).astype(np.float32))
    cxg.write_h5ad(out / "reference_cellxgene.h5ad")

    shift = np.ones(N_GENES)
    idx = rng.permutation(N_GENES)
    shift[idx[:300]], shift[idx[300:600]] = 3.0, 1 / 3      # a technology effect on every query cell
    qX, qlab = simulate(["A", "B", "C", "D", "Novel"], 200, 1500, rng, base, programs, shift)
    def query(genes, name):
        q = ad.AnnData(qX.copy(), obs=pd.DataFrame({"leiden_r0.6": pd.Categorical(qlab)},
                       index=[f"q{i}" for i in range(len(qlab))]), var=pd.DataFrame(index=genes))
        q.layers["counts"] = q.X.copy()
        q.obs["cell_type_v2"] = q.obs["leiden_r0.6"].astype(str)
        q.write_h5ad(out / name)
    query(human, "query_human.h5ad")
    query(mouse, "query_mouse.h5ad")
    pd.DataFrame({"query_gene": mouse, "reference_gene": human}).to_csv(out / "orthologs.csv", index=False)
    mgi = pd.DataFrame({"DB Class Key": np.repeat(np.arange(N_GENES), 2),
                        "Common Organism Name": ["mouse, laboratory", "human"] * N_GENES,
                        "Symbol": [g for pair in zip(mouse, human) for g in pair]})
    mgi.to_csv(out / "HOM_MouseHumanSequence.rpt", sep="\t", index=False)

    def run(tag, q, *extra, reference="reference.h5ad"):
        o = out / f"{tag}.h5ad"
        r = subprocess.run([sys.executable, str(SCRIPT), "--input", str(out / q), "--output", str(o),
                            "--reference", str(out / reference), "--label-col", "cell_type",
                            "--plot-dir", str(out / f"plots_{tag}"), "--min-shared-genes", "1000",
                            *extra], capture_output=True, text=True, cwd=REPO / "scripts")
        maj = None
        if r.returncode == 0:
            a = ad.read_h5ad(o)
            maj = a.obs.groupby("leiden_r0.6", observed=True)["ref_label"].first().astype(str).to_dict()
        return r, maj

    def correct(maj):
        return maj is not None and all(maj[t] == t for t in "ABCD") and maj["Novel"] == "Unassigned"

    r, maj = run("exact", "query_human.h5ad")
    check("exact names: known types labelled, novel type Unassigned", correct(maj), maj or r.stderr[-400:])
    if maj is not None:
        a = ad.read_h5ad(out / "exact.h5ad")
        check("label and correlation written; tables and heatmap written",
              {"ref_label", "ref_corr"} <= set(a.obs.columns) and
              (out / "plots_exact" / "clusters_reference_labels.csv").exists() and
              (out / "plots_exact" / "cluster_label_correlation.csv").exists() and
              (out / "plots_exact" / "cluster_label_correlation.pdf").exists() and
              (out / "plots_exact" / "agreement_with_04b.csv").exists())
        tab = pd.read_csv(out / "plots_exact" / "clusters_reference_labels.csv", dtype={"cluster": str}).set_index("cluster")
        sup = tab["marker_support"]
        check("the novel cluster lacks its best label's markers; known clusters have theirs",
              sup["Novel"] < 0 and (sup[list("ABCD")] > 1).all(), sup.to_dict())

    r, maj = run("csv", "query_mouse.h5ad", "--orthologs", str(out / "orthologs.csv"))
    check("mouse-style names via a CSV ortholog table", correct(maj), maj or r.stderr[-300:])
    r, maj = run("mgi", "query_mouse.h5ad", "--orthologs", str(out / "HOM_MouseHumanSequence.rpt"))
    check("mouse-style names via an MGI-format table", correct(maj) and "your data looks mouse" in r.stdout,
          maj or r.stderr[-300:])
    r, maj = run("upper", "query_mouse.h5ad", "--gene-match", "upper")
    check("--gene-match upper", correct(maj), maj or r.stderr[-300:])
    r, maj = run("cxg", "query_human.h5ad", "--ref-gene-col", "feature_name", reference="reference_cellxgene.h5ad")
    check("CELLxGENE-style reference (IDs as row names, counts in .raw)", correct(maj), maj or r.stderr[-300:])
    r, _ = run("nomatch", "query_mouse.h5ad")
    check("too few shared genes stops with advice", r.returncode != 0 and "--orthologs" in r.stderr, r.stderr.strip()[-160:])
    r, _ = run("badcol", "query_human.h5ad", "--cluster-col", "leiden_r9")
    check("a missing cluster column stops with a clear message", r.returncode != 0 and "leiden_r9" in r.stderr)


if __name__ == "__main__":
    main()
    print(f"\n{sum(results)}/{len(results)} checks passed")
    sys.exit(0 if results and all(results) else 1)
