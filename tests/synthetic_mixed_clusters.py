#!/usr/bin/env python3
"""Checks of optional step 04e (scripts/04e_flag_mixed_clusters.py): flag a cluster that hides a group of
another cell type.

A mouse-like dataset scored with 04b's lung_tme panel. Four clusters: a "T cell" cluster that also holds
a planted group of dendritic cells (15% of the cluster; weaker DC panel genes, no T-cell genes), and clean
fibroblast, alveolar macrophage and dendritic cell clusters. The planted DCs are merged into the T-cell
cluster on purpose, the way Leiden can merge a small group into a larger neighbour.

Checks: 04b labels the mixed cluster "T cell" (so the mix is hidden); 04e flags exactly one subcluster,
inside the T-cell cluster, made of the planted DCs and scoring best as Dendritic cell; the clean clusters
get no flag; the planted DCs (normal RNA) are not marked low RNA, and are when their counts are cut to a quarter; cell_type_v2 is unchanged; an overrides file relabels the flagged subcluster and a
subcluster row wins over its cluster's row; an unknown subcluster in the overrides file and an input
without 04b scores both stop with a clear message.

Usage: python tests/synthetic_mixed_clusters.py OUT_DIR
"""
import pathlib
import subprocess
import sys

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc

REPO = pathlib.Path(__file__).resolve().parent.parent
S04B = REPO / "scripts" / "04b_better_annotation.py"
S04E = REPO / "scripts" / "04e_flag_mixed_clusters.py"
results = []


def check(name, ok, detail=""):
    results.append(bool(ok))
    print(f"{'PASS' if ok else 'FAIL'}  {name}: {detail}")


def load_panel():
    p = pd.read_csv(REPO / "configs" / "marker_panels" / "lung_tme_mouse.csv")
    return p.groupby("label")["gene"].apply(list).to_dict()


def make_data(out, rng):
    panel = load_panel()
    panel_genes = list(dict.fromkeys(g for gs in panel.values() for g in gs))
    genes = panel_genes + [f"Bg{i}" for i in range(600)]
    groups = [("T cell", 340, "0"), ("Dendritic cell", 60, "0"), ("Fibroblast", 250, "1"),
              ("Alveolar macrophage", 250, "2"), ("Dendritic cell", 200, "3")]
    base = rng.lognormal(-1.5, 1.0, len(genes))
    base[: len(panel_genes)] = 0.03
    X, cl, truth = [], [], []
    for grp, n, cluster in groups:
        rate = np.tile(base, (n, 1)) * rng.lognormal(0, 0.3, (n, 1))
        prog = rng.choice(np.arange(len(panel_genes), len(genes)), 30, replace=False)
        rate[:, prog] *= 6
        idx = [genes.index(g) for g in panel[grp]]
        rate[:, idx] = rng.uniform(1.0, 2.0, len(idx)) if (grp, cluster) == ("Dendritic cell", "0") else rng.uniform(1.5, 4, len(idx))
        X.append(rng.poisson(rate))
        cl += [cluster] * n
        truth += [grp] * n
    a = ad.AnnData(np.vstack(X).astype(np.float32),
                   obs=pd.DataFrame({"leiden_r0.6": pd.Categorical(cl), "truth": truth},
                                    index=[f"c{i}" for i in range(len(cl))]), var=pd.DataFrame(index=genes))
    a.obs["total_counts"] = a.X.sum(1)
    sc.pp.normalize_total(a, target_sum=1e4)
    sc.pp.log1p(a)
    a.raw = a
    sc.pp.pca(a, n_comps=20, random_state=0)
    sc.pp.neighbors(a, random_state=0)
    sc.tl.umap(a, random_state=0)
    a.write_h5ad(out / "clustered.h5ad")


def run(script, *args):
    return subprocess.run([sys.executable, str(script), *map(str, args)], capture_output=True, text=True,
                          cwd=REPO / "scripts")


def main():
    out = pathlib.Path(sys.argv[1] if len(sys.argv) > 1 else "test_mixed_clusters")
    out.mkdir(parents=True, exist_ok=True)
    make_data(out, np.random.default_rng(0))

    r = run(S04B, "--input", out / "clustered.h5ad", "--output", out / "annotated.h5ad", "--plot-dir",
            out / "plots", "--panel", "lung_tme", "--species", "mouse")
    if r.returncode != 0:
        print(r.stdout[-2000:], r.stderr[-3000:])
        sys.exit("04b failed; cannot test 04e")
    a4b = ad.read_h5ad(out / "annotated.h5ad")
    lab = a4b.obs.groupby("leiden_r0.6", observed=True)["cell_type_v2"].first().to_dict()
    check("04b hides the planted DCs", lab["0"] == "T cell", f"cluster 0 labelled '{lab['0']}'")

    tabs = out / "check"
    r = run(S04E, "--input", out / "annotated.h5ad", "--output", out / "checked.h5ad", "--output-dir", tabs)
    if r.returncode != 0:
        print(r.stdout[-2000:], r.stderr[-3000:])
        sys.exit("04e failed")
    print(r.stdout)
    a = ad.read_h5ad(out / "checked.h5ad")
    fl = pd.read_csv(tabs / "mixed_subclusters.csv", dtype={"cluster": str, "subcluster": str})
    allsub = pd.read_csv(tabs / "subcluster_scores.csv", dtype={"cluster": str, "subcluster": str})
    notes = pd.read_csv(tabs / "mixed_clusters.csv", dtype={"cluster": str}).set_index("cluster")["mixed_note"]

    check("exactly one subcluster flagged, in the T-cell cluster",
          len(fl) == 1 and fl["cluster"].iat[0] == "0", f"{fl[['subcluster', 'best_label']].values.tolist()}")
    if len(fl) == 1:
        s = fl["subcluster"].iat[0]
        members = a.obs.loc[a.obs["subcluster"].astype(str) == s, "truth"]
        dc_share = (members == "Dendritic cell").mean()
        dc_recall = (a.obs.loc[(a.obs["truth"] == "Dendritic cell") & (a.obs["leiden_r0.6"].astype(str) == "0"), "subcluster"].astype(str) == s).mean()
        check("flagged subcluster is the planted DCs", dc_share > 0.95 and dc_recall > 0.9,
              f"{dc_share:.0%} of it are DCs; it holds {dc_recall:.0%} of the DCs")
        check("flagged subcluster scores best as Dendritic cell", fl["best_label"].iat[0] == "Dendritic cell",
              f"best {fl['best_label'].iat[0]}, second {fl['second_label'].iat[0]}")
        check("obs mixed_subcluster marks the same cells",
              a.obs["mixed_subcluster"].sum() == len(members), f"{int(a.obs['mixed_subcluster'].sum())} cells")
        check("cluster note names the subcluster", s in notes["0"], notes["0"])
        check("planted DCs (normal RNA) not marked low RNA", not fl["low_rna"].iat[0] and "low RNA" not in notes["0"],
              f"median {fl['median_counts'].iat[0]:.0f} vs rest {fl['median_counts_rest'].iat[0]:.0f}")
    clean = allsub[allsub["cluster"].isin(["1", "2", "3"])]
    check("clean clusters checked and not flagged", len(clean) > 0 and not clean["flagged"].any(),
          f"{len(clean)} subclusters checked in clusters 1-3")
    check("cell_type_v2 unchanged", (a.obs["cell_type_v2"].astype(str) == a4b.obs["cell_type_v2"].astype(str)).all())
    check("no review column without --overrides", "cell_type_reviewed" not in a.obs)

    if len(fl) == 1:
        s = fl["subcluster"].iat[0]
        pd.DataFrame({"cluster": ["0", s], "label": ["T cell (reviewed)", "Dendritic cell"]}).to_csv(
            out / "overrides.csv", index=False)
        r = run(S04E, "--input", out / "annotated.h5ad", "--output", out / "reviewed.h5ad", "--output-dir",
                out / "check_ov", "--overrides", out / "overrides.csv")
        ok = r.returncode == 0
        if ok:
            b = ad.read_h5ad(out / "reviewed.h5ad")
            rv = b.obs["cell_type_reviewed"].astype(str)
            in_s = b.obs["subcluster"].astype(str) == s
            in0 = b.obs["leiden_r0.6"].astype(str) == "0"
            ok = (rv[in_s] == "Dendritic cell").all() and (rv[in0 & ~in_s] == "T cell (reviewed)").all() \
                and (rv[~in0] == b.obs.loc[~in0, "cell_type_v2"].astype(str)).all()
        check("subcluster override wins over its cluster's row", ok, r.stdout.strip().splitlines()[0] if r.stdout else r.stderr[-300:])

    # planted low-RNA case: the same DCs, with a quarter of their transcripts, must get the low-RNA note
    low = a4b.copy()
    dc0 = (low.obs["truth"] == "Dendritic cell") & (low.obs["leiden_r0.6"].astype(str) == "0")
    low.obs.loc[dc0, "total_counts"] = low.obs.loc[dc0, "total_counts"] / 4
    low.write_h5ad(out / "annotated_lowrna.h5ad")
    r = run(S04E, "--input", out / "annotated_lowrna.h5ad", "--output", out / "lowrna.h5ad", "--output-dir",
            out / "check_lowrna")
    ok = r.returncode == 0
    if ok:
        fl2 = pd.read_csv(out / "check_lowrna" / "mixed_subclusters.csv", dtype={"cluster": str})
        n2 = pd.read_csv(out / "check_lowrna" / "mixed_clusters.csv", dtype={"cluster": str}).set_index("cluster")["mixed_note"]
        ok = len(fl2) == 1 and bool(fl2["low_rna"].iat[0]) and "low RNA: may be ambient signal" in n2["0"]
    check("low-RNA subcluster gets the ambient caution", ok, n2["0"] if r.returncode == 0 else r.stderr[-300:])

    pd.DataFrame({"cluster": ["0.99"], "label": ["X"]}).to_csv(out / "bad_overrides.csv", index=False)
    r = run(S04E, "--input", out / "annotated.h5ad", "--output", out / "bad.h5ad", "--output-dir", out / "bad",
            "--overrides", out / "bad_overrides.csv")
    check("unknown subcluster in overrides stops clearly", r.returncode != 0 and "0.99" in r.stderr,
          r.stderr.strip().splitlines()[-1] if r.stderr.strip() else "")
    r = run(S04E, "--input", out / "clustered.h5ad", "--output", out / "bad2.h5ad", "--output-dir", out / "bad2")
    check("input without 04b scores stops clearly", r.returncode != 0 and "04b" in r.stderr,
          r.stderr.strip().splitlines()[-1] if r.stderr.strip() else "")

    print(f"\n{sum(results)}/{len(results)} checks passed")
    sys.exit(0 if all(results) else 1)


if __name__ == "__main__":
    main()
