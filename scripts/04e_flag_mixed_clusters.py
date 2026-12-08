#!/usr/bin/env python3
"""Step 4e (optional): flag clusters that hide a group of another cell type.

04b labels whole clusters. When two cell types sit close in expression space, Leiden can merge a
small group of one type into a cluster of another, and the cluster label hides it. On a real dog
FFPE nuclei run, a group with no T-cell genes (no CD3E) made up 27% of a cluster labelled "T cell":
about half mature dendritic cells (FLT3, LAMP3, CCR7), half nuclei carrying B-cell genes (PAX5, BLK,
POU2AF1). A cross-lineage check then reported the group as T-myeloid doublets. Nothing in 04b's
output pointed at the mix.

What it does, on 04b's output (it needs 04b's per-cell panel scores, the score_* columns, and the
neighbour graph from step 03):
  1. Every cluster with --min-cluster cells or more is split into subclusters (Leiden at
     --sub-resolution on the existing neighbour graph, restricted to that cluster). Subcluster IDs are
     '<cluster>.<n>', e.g. '9.1', in obs column 'subcluster'.
  2. Each subcluster with at least --min-sub cells and --min-share of its cluster is scored by its MEAN
     panel score per label. A subcluster mean is far steadier than per-cell scores, which are mostly
     noise in nuclei and FFPE data.
  3. Each label belongs to a lineage (built-in table for the pbmc and lung_tme panels, or
     --lineage-map). A subcluster is flagged when its best label belongs to another lineage and beats
     the best own-lineage label by at least --margin. The second-best label may be the cluster's own
     lineage: in the dog data a group of B cells sat with dendritic cells inside a macrophage cluster,
     so the group scored "B cell / Dendritic cell". --strict-second restores the first, stricter rule
     (second-best label also outside the lineage), which missed that group. --ignore-labels (default
     Cycling) never count, because any lineage can cycle. Lineages that may share a cluster without a
     flag are set with --compatible (default: a tumour-like cluster may contain stromal and unresolved
     cells).
  4. A flagged subcluster of --resplit-min cells or more (default 20) is split once more, the same way,
     into pieces such as '9.1.0' (obs column 'piece'), because a flagged group can itself hold two cell
     types. Pieces are scored like subclusters (mixed_pieces.csv); a piece's RNA is compared with the
     cluster outside its parent subcluster, so a low-RNA piece is not hidden by low-RNA siblings.
  5. Optional --overrides CSV (cluster,label): rows may name a cluster ('9'), a subcluster ('9.1') or a
     piece ('9.1.0'); the most specific row wins. The result goes to obs 'cell_type_reviewed';
     cell_type_v2 itself is never changed.

A flag is a prompt to look, not a verdict. Check the flagged subcluster's own markers (and doublet
scores) before relabelling: a flag can also mark an ambient-heavy low-RNA group whose scores come
from a few soup transcripts. A flagged subcluster whose median total_counts is under half that of
the rest of its cluster is marked 'low RNA: may be ambient signal' (low_rna column). This uses
counts, not per-cell ambient estimates such as decontX: decontX compares each cell with its own
cluster, so a real minority cell type inside a cluster also looks ambient-heavy.

The defaults were tuned on one dog's FFPE nuclei (2,470 nuclei; synthetic 4-dog test). Scores are
04b's raw score_genes values, so --margin depends on the panel and data: check
subcluster_scores.csv before trusting a flag or its absence. In that data the panel's 'B cell'
label scored partly through BANK1, which macrophages and dendritic cells also express, so a 'B cell'
best label is a pointer only: read the subcluster's own markers.

Outputs (--output-dir): mixed_subclusters.csv (flagged subclusters), subcluster_scores.csv (every
subcluster checked, with its best, second and best own-lineage label), mixed_clusters.csv (one row
per cluster with a note), mixed_pieces.csv (pieces of flagged subclusters). The --output h5ad gains
obs 'subcluster', 'piece', 'mixed_subcluster' and, with --overrides, 'cell_type_reviewed'.

Usage:
    python scripts/04e_flag_mixed_clusters.py --input 04b_annotated.h5ad --output 04e_checked.h5ad \
        --output-dir mixed_check [--resolution 0.6] [--lineage-map my_lineages.csv] [--overrides overrides.csv]
"""
import argparse
import pathlib
import sys

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc

# label -> lineage for the built-in panels. Labels not listed are their own lineage.
LINEAGE = {
    # lung_tme panel (configs/marker_panels/lung_tme_<species>.csv)
    "T cell": "T/NK", "NK cell": "T/NK", "B cell": "B", "Plasma cell": "B", "Mast cell": "Mast",
    "Alveolar macrophage": "Myeloid", "Interstitial macrophage": "Myeloid", "Monocyte": "Myeloid",
    "Dendritic cell": "Myeloid", "pDC": "Myeloid", "Neutrophil": "Myeloid", "Osteoclast": "Myeloid",
    "Endothelial": "Endothelial", "Lymphatic endothelial": "Endothelial",
    "Fibroblast": "Stromal", "Smooth muscle or pericyte": "Stromal", "Mesothelial": "Stromal",
    "AT1": "Lung epithelial", "AT2": "Lung epithelial", "Basal": "Lung epithelial",
    "Ciliated": "Lung epithelial", "Club or secretory": "Lung epithelial",
    "Osteoblastic": "Tumor-like", "Cycling": "Unresolved",
    # pbmc panel (04b built-in)
    "CD4 T cell": "T/NK", "CD8 T cell": "T/NK", "Treg": "T/NK",
    "CD14+ Monocyte": "Myeloid", "CD16+ Monocyte": "Myeloid", "cDC": "Myeloid",
    "Platelet": "Platelet", "HSPC": "HSPC",
}
COMPATIBLE = {"Tumor-like": {"Stromal", "Unresolved"}, "Unresolved": {"Tumor-like", "Stromal"}}
FLAG_COLS = ["cluster", "subcluster", "cells", "pct_of_cluster", "cluster_label", "cluster_lineage", "best_label",
             "best_score", "second_label", "second_score", "best_own_lineage_label", "best_own_lineage_score",
             "median_counts", "median_counts_rest", "low_rna", "flagged"]
PIECE_COLS = ["cluster", "subcluster", "piece", "cells", "pct_of_subcluster", "cluster_label", "cluster_lineage",
              "best_label", "best_score", "second_label", "second_score", "best_own_lineage_label",
              "best_own_lineage_score", "median_counts", "median_counts_rest", "low_rna", "flagged"]


def cluster_labels(label):
    """The panel labels a 04b cluster label names: 'X' -> [X]; 'Ambiguous (X / Y)' -> [X, Y];
    'Ambiguous (weak: X)' -> [X]; 'Ambiguous (no panel markers ...)' -> [] (lineage unknown)."""
    label = str(label)
    if not label.startswith("Ambiguous"):
        return [label]
    inner = label[label.find("(") + 1:label.rfind(")")]
    if inner.startswith("weak:"):
        return [inner[len("weak:"):].strip()]
    if inner.startswith("no panel markers"):
        return []
    return [x.strip() for x in inner.split(" / ")]


def parse_compatible(items):
    out = {k: set(v) for k, v in COMPATIBLE.items()}
    for it in items or []:
        if "=" not in it:
            sys.exit(f"--compatible '{it}': use LINEAGE=OTHER[,OTHER...]")
        k, v = it.split("=", 1)
        out.setdefault(k.strip(), set()).update(x.strip() for x in v.split(",") if x.strip())
    return out


def check_clusters(A, groupby, lineage, compatible, ignore, min_cluster, min_sub, min_share, margin, resolution, seed,
                   strict_second=False, resplit_min=20):
    """Subcluster every large cluster and score subclusters; split each flagged subcluster of resplit_min
    cells or more once more into pieces. Returns (subcluster per cell, piece per cell, table of all
    subclusters checked, table of pieces, notes per cluster)."""
    score_cols = [c for c in A.obs.columns if c.startswith("score_")]
    label_of = {c: c[len("score_"):] for c in score_cols}
    lin = lambda lab: lineage.get(lab, lineage.get(lab.replace("-", "/"), lab))  # noqa: E731

    def score(d, cell_mask, ok_lin):
        """Mean panel scores of the cells d, against the rest of the cluster (cell_mask)."""
        mu = d[score_cols].astype(float).mean()
        mu.index = [label_of[i] for i in mu.index]
        mu = mu.drop([x for x in mu.index if x in ignore or x.replace("-", "/") in ignore]).sort_values(ascending=False)
        if len(mu) < 2:
            return None
        own = mu[[x for x in mu.index if lin(x) in ok_lin]]
        own_best = float(own.iat[0]) if len(own) else np.nan
        l1, l2 = lin(mu.index[0]), lin(mu.index[1])
        gap = mu.iat[0] - (own_best if np.isfinite(own_best) else 0.0)
        flagged = l1 not in ok_lin and gap >= margin and (l2 not in ok_lin or not strict_second)
        rest = A.obs[cell_mask].loc[~A.obs[cell_mask].index.isin(d.index)]
        med = float(np.median(d["total_counts"])) if "total_counts" in d else np.nan
        med_rest = float(np.median(rest["total_counts"])) if "total_counts" in rest and len(rest) else np.nan
        return {"cells": len(d), "best_label": mu.index[0], "best_score": round(float(mu.iat[0]), 3),
                "second_label": mu.index[1], "second_score": round(float(mu.iat[1]), 3),
                "best_own_lineage_label": own.index[0] if len(own) else "",
                "best_own_lineage_score": round(own_best, 3) if np.isfinite(own_best) else np.nan,
                "median_counts": med, "median_counts_rest": med_rest,
                "low_rna": bool(np.isfinite(med) and np.isfinite(med_rest) and med < 0.5 * med_rest),
                "flagged": bool(flagged)}

    def leiden_within(key, group):
        A.obs["_key"] = pd.Categorical(key)
        sc.tl.leiden(A, resolution=resolution, restrict_to=("_key", [group]), key_added="_split", flavor="igraph",
                     n_iterations=2, directed=False, random_state=seed)
        out = A.obs["_split"].astype(str).str.split(",").str[-1]
        del A.obs["_split"], A.obs["_key"]
        return out

    cl = A.obs[groupby].astype(str)
    sub = cl.copy()
    rows, prows, notes, split_ids = [], [], {}, []
    clusters = sorted(cl.unique(), key=lambda x: (len(x), x))
    for c in clusters:
        m = (cl == c).to_numpy()
        clabel = A.obs.loc[m, "cell_type_v2"].astype(str).mode().iat[0]
        if m.sum() < min_cluster:
            notes[c] = f"not checked: {m.sum()} cells (< {min_cluster})"
            continue
        own_labels = cluster_labels(clabel)
        if not own_labels:
            notes[c] = "not checked: cluster has no panel label"
            continue
        own_lin = {lin(x) for x in own_labels}
        ok_lin = set(own_lin)
        for L in own_lin:
            ok_lin |= compatible.get(L, set())
        s_ = leiden_within(cl, c)
        sub[m] = c + "." + s_[m]
        base = {"cluster": c, "cluster_label": clabel, "cluster_lineage": " / ".join(sorted(own_lin))}
        for s, d in A.obs[m].groupby(sub[m], observed=True):
            if len(d) < max(min_sub, min_share * m.sum()):
                continue
            r = score(d, m, ok_lin)
            if r is None:
                continue
            rows.append({**base, "subcluster": s, "pct_of_cluster": round(100 * len(d) / m.sum(), 1), **r, "pieces": ""})
        texts = []
        for r in [r for r in rows if r["cluster"] == c and r["flagged"]]:
            t = (f"subcluster {r['subcluster']} ({r['cells']} cells, {r['pct_of_cluster']:.0f}%) scores as "
                 f"{r['best_label']} / {r['second_label']}" + ("; low RNA: may be ambient signal" if r["low_rna"] else ""))
            if r["cells"] >= resplit_min:
                sm = (sub == r["subcluster"]).to_numpy()
                ps = r["subcluster"] + "." + leiden_within(sub, r["subcluster"])[sm]
                if ps.nunique() > 1:
                    split_ids.append(ps)
                    parts = []
                    for pid, d in A.obs[sm].groupby(ps, observed=True):
                        pr = score(d, m & ~sm, ok_lin)  # RNA reference: the cluster outside the parent subcluster
                        if pr is None:
                            continue
                        prows.append({**base, "subcluster": r["subcluster"], "piece": pid,
                                      "pct_of_subcluster": round(100 * len(d) / sm.sum(), 1), **pr})
                        parts.append(f"{pid} ({len(d)}, {pr['best_label']}" + ("; low RNA" if pr["low_rna"] else "") + ")")
                    r["pieces"] = "; ".join(parts)
                    t += "; split: " + ", ".join(parts)
            texts.append(t)
        notes[c] = "; ".join(texts) if texts else "checked: no subcluster flagged"
    piece = sub.copy()
    for ps in split_ids:
        piece.loc[ps.index] = ps
    return (sub, piece, pd.DataFrame(rows, columns=FLAG_COLS + ["pieces"]),
            pd.DataFrame(prows, columns=PIECE_COLS), notes)


def apply_overrides(A, path):
    ov = pd.read_csv(path, dtype=str).dropna(how="all")
    ov.columns = [c.strip().lower() for c in ov.columns]
    if not {"cluster", "label"} <= set(ov.columns):
        sys.exit(f"{path}: needs columns 'cluster' and 'label' (cluster may be a subcluster such as 9.1 "
                 "or a piece such as 9.1.0)")
    ov["cluster"] = ov["cluster"].str.strip()
    out = A.obs["cell_type_v2"].astype(str).copy()
    changed = pd.Series(False, index=out.index)
    dots = ov["cluster"].str.count(r"\.")
    for col, part, what in (("_cluster", ov[dots == 0], "clusters"), ("subcluster", ov[dots == 1], "subclusters"),
                            ("piece", ov[dots == 2], "pieces")):   # most specific last, so it wins
        if part.empty:
            continue
        key = A.obs[col].astype(str)
        unknown = sorted(set(part["cluster"]) - set(key))
        if unknown:
            sys.exit(f"{path}: {what} not in this object: {unknown}")
        mp = part.set_index("cluster")["label"]
        hit = key.isin(mp.index)
        out[hit] = key[hit].map(mp)
        changed |= hit
    print(f"Overrides from {path}: {len(ov)} rows, {int(changed.sum())} cells relabelled (cell_type_reviewed)")
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--input", required=True, help="04b output (.h5ad with score_* columns and a neighbour graph)")
    p.add_argument("--output", required=True, help="Path to write the checked .h5ad")
    p.add_argument("--output-dir", required=True, help="Folder for the tables")
    p.add_argument("--resolution", default="0.6", help="Which leiden_r<resolution> column 04b labelled (default 0.6)")
    p.add_argument("--sub-resolution", type=float, default=0.5, help="Leiden resolution inside each cluster (default 0.5)")
    p.add_argument("--min-cluster", type=int, default=40, help="Only clusters with at least this many cells (default 40)")
    p.add_argument("--min-sub", type=int, default=10, help="Only subclusters with at least this many cells (default 10)")
    p.add_argument("--min-share", type=float, default=0.05, help="... and at least this share of their cluster (default 0.05)")
    p.add_argument("--margin", type=float, default=0.15,
                   help="Best label must beat the best own-lineage label by this much (raw score units; default 0.15)")
    p.add_argument("--ignore-labels", nargs="*", default=["Cycling"], help="Labels never used (default: Cycling)")
    p.add_argument("--lineage-map", default=None, help="CSV label,lineage; adds to or replaces the built-in table")
    p.add_argument("--compatible", nargs="*", default=None,
                   help="LINEAGE=OTHER[,OTHER]: lineages a cluster may contain without a flag "
                        "(built in: Tumor-like=Stromal,Unresolved and Unresolved=Tumor-like,Stromal)")
    p.add_argument("--strict-second", action="store_true",
                   help="Flag only when the second-best label is also outside the cluster's lineage (the first "
                        "version of this rule; it misses a group whose second-best label is the cluster's own lineage)")
    p.add_argument("--resplit-min", type=int, default=20,
                   help="Split each flagged subcluster of at least this many cells once more (default 20; 0 = never)")
    p.add_argument("--overrides", default=None,
                   help="CSV cluster,label (a cluster, a subcluster such as 9.1, or a piece such as 9.1.0)")
    p.add_argument("--seed", type=int, default=0)
    a = p.parse_args()

    A = ad.read_h5ad(a.input)
    groupby = f"leiden_r{float(a.resolution)}"
    if groupby not in A.obs:
        sys.exit(f"{groupby} not found; available: {[c for c in A.obs if c.startswith('leiden_r')]}")
    if "cell_type_v2" not in A.obs or not any(c.startswith("score_") for c in A.obs):
        sys.exit("No cell_type_v2 or score_* columns: run 04b_better_annotation.py first and give its output")
    if "connectivities" not in A.obsp:
        sys.exit("No neighbour graph (obsp['connectivities']): give an object from step 03 / 04b")
    lineage = dict(LINEAGE)
    if a.lineage_map:
        lm = pd.read_csv(a.lineage_map, dtype=str).dropna(how="all")
        lm.columns = [c.strip().lower() for c in lm.columns]
        if not {"label", "lineage"} <= set(lm.columns):
            sys.exit(f"{a.lineage_map}: needs columns 'label' and 'lineage'")
        lineage.update(dict(zip(lm["label"].str.strip(), lm["lineage"].str.strip())))
    compatible = parse_compatible(a.compatible)
    ignore = set(a.ignore_labels or [])

    resplit = a.resplit_min if a.resplit_min > 0 else 10 ** 9
    sub, piece, table, ptable, notes = check_clusters(A, groupby, lineage, compatible, ignore, a.min_cluster,
                                                      a.min_sub, a.min_share, a.margin, a.sub_resolution, a.seed,
                                                      a.strict_second, resplit)
    A.obs["subcluster"] = pd.Categorical(sub)
    A.obs["piece"] = pd.Categorical(piece)
    flagged = table[table["flagged"]] if len(table) else table
    A.obs["mixed_subcluster"] = A.obs["subcluster"].astype(str).isin(set(flagged["subcluster"]))
    A.obs["_cluster"] = A.obs[groupby].astype(str)
    if a.overrides:
        A.obs["cell_type_reviewed"] = pd.Categorical(apply_overrides(A, a.overrides))
    del A.obs["_cluster"]

    out = pathlib.Path(a.output_dir)
    out.mkdir(parents=True, exist_ok=True)
    table.to_csv(out / "subcluster_scores.csv", index=False)
    flagged.to_csv(out / "mixed_subclusters.csv", index=False)
    ptable.to_csv(out / "mixed_pieces.csv", index=False)
    g = A.obs.groupby(groupby, observed=True)
    summ = pd.DataFrame({"cells": g.size(), "cell_type_v2": g["cell_type_v2"].agg(lambda s: s.astype(str).mode().iat[0])})
    summ.index = summ.index.astype(str)
    summ["mixed_note"] = pd.Series(notes).reindex(summ.index).fillna("")
    summ.index.name = "cluster"
    summ.to_csv(out / "mixed_clusters.csv")
    pathlib.Path(a.output).parent.mkdir(parents=True, exist_ok=True)
    A.write_h5ad(a.output)

    pd.set_option("display.width", 220, "display.max_columns", 20)
    print(f"Checked {len(table)} subclusters in {summ['mixed_note'].str.startswith(('checked', 'subcluster')).sum()} clusters; "
          f"{len(flagged)} flagged.")
    if len(flagged):
        print(flagged[["cluster", "subcluster", "cells", "pct_of_cluster", "cluster_label", "best_label",
                       "second_label", "best_own_lineage_label"]].to_string(index=False))
        if len(ptable):
            print("Flagged subclusters split once more:")
            print(ptable[["subcluster", "piece", "cells", "best_label", "second_label", "flagged"]].to_string(index=False))
        print("Look at these groups' own markers before relabelling; relabel with --overrides "
              "(e.g. a row '9.1,Dendritic cell' or '9.1.0,B cell').")
    print(f"Tables in {out}; object written to {a.output}")


if __name__ == "__main__":
    main()
