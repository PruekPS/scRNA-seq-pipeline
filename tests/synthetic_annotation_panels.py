#!/usr/bin/env python3
"""Checks of step 04b's tissue marker panels (--panel lung_tme, --marker-file, --min-score).

A mouse-like dataset with seven clusters: six planted lineages from the lung/TME panel (T cell,
alveolar macrophage, endothelial, AT2, fibroblast, osteoblastic) and one cluster that expresses
no panel markers at all. Most panel labels (mast cell, AT1, ciliated, ...) are absent, which is
the situation that makes cluster-to-cluster comparison alone unsafe.

Checks: every planted cluster gets its lineage; the marker-free cluster is "Ambiguous (no panel markers detected ...)"
and no cluster gets an absent label; panel CSVs for all three species load and name genes that
look like that species (mouse Title case, human and dog upper case); --marker-file works and a
bad file stops with a clear message; the default PBMC run is unchanged (no score gate).

Usage: python tests/synthetic_annotation_panels.py OUT_DIR
"""
import importlib.util
import pathlib
import subprocess
import sys

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc

REPO = pathlib.Path(__file__).resolve().parent.parent
SCRIPT = REPO / "scripts" / "04b_better_annotation.py"
spec = importlib.util.spec_from_file_location("ann04b", SCRIPT)
ann = importlib.util.module_from_spec(spec)
sys.path.insert(0, str(REPO / "scripts"))
spec.loader.exec_module(ann)

PLANTED = ["T cell", "Alveolar macrophage", "Endothelial", "AT2", "Fibroblast", "Osteoblastic"]
results = []


def check(name, ok, detail=""):
    results.append(bool(ok))
    print(f"{'PASS' if ok else 'FAIL'}  {name}: {detail}")


def make_data(out, rng):
    panel = ann.load_marker_file(ann.PANEL_DIR / "lung_tme_mouse.csv")
    panel_genes = list(dict.fromkeys(g for gs in panel.values() for g in gs))
    genes = panel_genes + [f"Bg{i}" for i in range(600)]
    n_per = 200
    groups = PLANTED + ["no markers"]
    base = rng.lognormal(-1.5, 1.0, len(genes))
    base[: len(panel_genes)] = 0.03                       # panel genes: near-silent by default
    X, cl = [], []
    for k, grp in enumerate(groups):
        rate = np.tile(base, (n_per, 1)) * rng.lognormal(0, 0.3, (n_per, 1))
        prog = rng.choice(np.arange(len(panel_genes), len(genes)), 30, replace=False)
        rate[:, prog] *= 6                                 # every cluster has its own background program
        if grp in panel:
            idx = [genes.index(g) for g in panel[grp]]
            rate[:, idx] = rng.uniform(1.5, 4, len(idx))
        X.append(rng.poisson(rate))
        cl += [str(k)] * n_per
    a = ad.AnnData(np.vstack(X).astype(np.float32), obs=pd.DataFrame({"leiden_r0.6": pd.Categorical(cl)},
                   index=[f"c{i}" for i in range(len(cl))]), var=pd.DataFrame(index=genes))
    sc.pp.normalize_total(a, target_sum=1e4)
    sc.pp.log1p(a)
    a.raw = a
    sc.pp.pca(a, n_comps=20, random_state=0)
    sc.pp.neighbors(a, random_state=0)
    sc.tl.umap(a, random_state=0)
    a.write_h5ad(out / "clustered.h5ad")
    return dict(enumerate(groups))


def run(out, tag, *extra):
    o = out / f"{tag}.h5ad"
    r = subprocess.run([sys.executable, str(SCRIPT), "--input", str(out / "clustered.h5ad"), "--output", str(o),
                        "--plot-dir", str(out / f"plots_{tag}"), *extra], capture_output=True, text=True,
                       cwd=REPO / "scripts")
    labels = None
    if r.returncode == 0:
        a = ad.read_h5ad(o)
        labels = a.obs.groupby("leiden_r0.6", observed=True)["cell_type_v2"].first().to_dict()
    return r, labels


def main():
    out = pathlib.Path(sys.argv[1]).resolve()
    out.mkdir(parents=True, exist_ok=True)
    truth = make_data(out, np.random.default_rng(5))

    r, lab = run(out, "tme", "--species", "mouse", "--panel", "lung_tme")
    check("--panel lung_tme runs", r.returncode == 0, r.stderr[-300:])
    if lab is None:
        print(r.stdout[-2000:])
        return
    planted_ok = {truth[int(k)]: v for k, v in lab.items() if truth[int(k)] in PLANTED}
    check("every planted lineage is labelled correctly", all(k == v for k, v in planted_ok.items()), planted_ok)
    blank = lab[str(len(PLANTED))]
    check("the marker-free cluster is Ambiguous, not forced", blank.startswith("Ambiguous (no panel markers detected"), blank)
    absent = set(ann.load_marker_file(ann.PANEL_DIR / "lung_tme_mouse.csv")) - set(PLANTED)
    check("no cluster gets a label that is absent from the data", not (set(lab.values()) & absent),
          sorted(set(lab.values())))
    check("dot plot and detection report written", (out / "plots_tme" / "marker_dotplot_fine.png").exists() and
          (out / "plots_tme" / "marker_detection.csv").exists())

    for sp in ("human", "mouse", "canine"):
        p = ann.load_marker_file(ann.PANEL_DIR / f"lung_tme_{sp}.csv")
        genes = [g for gs in p.values() for g in gs]
        style = all(g[0].isupper() and not g[1:].isupper() for g in genes if g[1:].isalpha()) if sp == "mouse" \
            else all(g == g.upper() for g in genes)
        check(f"{sp} panel loads with species-style gene names", len(p) == 24 and style,
              f"{len(p)} labels, {len(genes)} genes")

    custom = out / "custom.csv"
    pd.DataFrame({"label": ["Lining"] * 3 + ["Fibro"] * 3,
                  "gene": ["Sftpc", "Sftpb", "Lamp3", "Col1a1", "Col1a2", "Dcn"]}).to_csv(custom, index=False)
    r, lab = run(out, "custom", "--marker-file", str(custom))
    vals = set(lab.values()) if lab else set()
    check("--marker-file labels with the file's own names", r.returncode == 0 and {"Lining", "Fibro"} <= vals,
          sorted(vals))
    bad = out / "bad.csv"
    pd.DataFrame({"celltype": ["A"], "marker": ["Sftpc"]}).to_csv(bad, index=False)
    r, _ = run(out, "bad", "--marker-file", str(bad))
    check("a marker file without label,gene columns stops with a clear message",
          r.returncode != 0 and "needs columns 'label' and 'gene'" in r.stderr, r.stderr.strip()[-120:])

    r, lab = run(out, "pbmc", "--species", "mouse")
    check("default PBMC panel runs without the score gate", r.returncode == 0 and
          "built-in PBMC markers" in r.stdout and not any(v.startswith("Ambiguous (weak") for v in (lab or {}).values()),
          sorted(set((lab or {}).values()))[:4])


if __name__ == "__main__":
    main()
    print(f"\n{sum(results)}/{len(results)} checks passed")
    sys.exit(0 if results and all(results) else 1)
