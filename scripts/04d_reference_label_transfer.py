"""Step 4d (optional): label clusters from a labelled reference dataset (label transfer).

04b labels clusters from short marker lists, and 04c applies CellTypist's ready-made models,
which are mostly human immune. Neither covers every tissue or species. This step compares each
of your clusters with every cell type of a labelled reference you choose (for example a lung
atlas of the same species) and gives the cluster the most similar label.

How. For each reference label, the average expression of its cells; for each of your clusters,
the average of its cells. Only marker genes are used: the --markers-per-label genes most above
average in each reference label. Each gene is then centred within each dataset (reference labels
around their mean, your clusters around theirs), so differences between technologies (10x vs
Parse, cells vs nuclei) that move a gene in every cell cancel out. A cluster gets the label whose
profile it correlates with best (Spearman), as in clustifyr (Fu et al., F1000Research 2020,
doi:10.12688/f1000research.22969.2) and the cluster mode of SingleR (Aran et al., Nat Immunol 2019,
doi:10.1038/s41590-018-0276-y).

We tried training a per-cell classifier (CellTypist) on 10x atlases first: it labelled the
atlas's own held-out cells well (94%) but almost nothing in Parse data, because the shift between
technologies moves every cell. Cluster-level correlation labelled 14 of 16 mouse lung clusters
correctly with the same atlas (docs/05-core-pipeline.md).

Calls:
  Unassigned  the best correlation is below --min-relative times the median best correlation over
              all clusters (or below --min-corr): nothing in the reference resembles the cluster,
              for example a tumour against a healthy-tissue atlas. Also Unassigned when the best
              label's 30 strongest markers are not high in the cluster (marker_support below
              --min-support: their mean z-score across your clusters). Centring makes a cluster
              that lacks every marker look like a reference type that is missing from your data;
              this check stops that.
  Ambiguous   the two best labels are closer than --min-margin times the median best correlation
              (correlations are lower across species, so the margin scales with them): both are
              reported.

Species: if the reference is another species, give an ortholog table (--orthologs). MGI's
HOM_MouseHumanSequence.rpt works as is (mouse <-> human); any CSV with columns
query_gene,reference_gene works for other pairs. Matching names by upper-casing them
(--gene-match upper) is possible but crude: for mouse and human it maps about 6% of
one-to-one genes wrongly (see 14a_fetch_collectri.py), and it is unchecked for dog. Across
species all correlations are lower, and a cell type missing from the reference may not stand out.

Inputs need raw counts: your data in layers['counts'] (as written by step 01 onward) or in X;
the reference in a 'counts' layer, in .raw, or in X. Both are normalised here (counts per 10,000,
then log1p). CELLxGENE downloads work as they are: give --ref-gene-col feature_name (their row
names are Ensembl IDs) and --label-col cell_type.

Outputs, in obs (prefix --prefix, default ref): ref_label and ref_corr (per cluster, copied to
its cells). In --plot-dir: clusters_reference_labels.csv (label, correlation, runner-up, margin),
marker_support, cluster_label_correlation.csv (every cluster against every label), agreement with 04b's
cell_type_v2 when present, a heatmap and a UMAP.

Usage:
    python 04d_reference_label_transfer.py --input 03_clustered.h5ad --output 04d_ref.h5ad \\
        --reference lung_atlas.h5ad --label-col cell_type --ref-gene-col feature_name --plot-dir ref_labels/
    # mouse data, human reference
    python 04d_reference_label_transfer.py --input 03_clustered.h5ad --output 04d_ref.h5ad \\
        --reference human_lung.h5ad --label-col cell_type --orthologs HOM_MouseHumanSequence.rpt
"""
import argparse
import pathlib
import sys

import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp

import figstyle


def raw_counts(adata, layer, what):
    """Raw counts from a layer, from .raw (CELLxGENE files keep them there), or from X if it holds
    whole numbers."""
    if layer and layer in adata.layers:
        X = adata.layers[layer]
    elif adata.raw is not None and adata.raw.n_vars == adata.n_vars:
        X = adata.raw.X
    else:
        X = adata.X
        sample = X[:2000].toarray() if sp.issparse(X) else np.asarray(X[:2000])
        if not np.allclose(sample, np.round(sample)) or sample.min() < 0:
            sys.exit(f"{what}: no '{layer}' layer and X is not raw counts. Give an object with raw counts "
                     f"(in X or a counts layer).")
    return sp.csr_matrix(X, dtype=np.float32)


def read_orthologs(path, query_genes, ref_genes):
    """query gene -> reference gene, one-to-one only."""
    head = pathlib.Path(path).open().readline()
    if "DB Class Key" in head:   # MGI HOM_MouseHumanSequence.rpt
        hom = pd.read_csv(path, sep="\t", dtype=str).rename(
            columns={"DB Class Key": "cls", "Common Organism Name": "org", "Symbol": "sym"})
        hs = hom[hom["org"] == "human"][["cls", "sym"]]
        mm = hom[hom["org"].str.startswith("mouse")][["cls", "sym"]]
        pairs = hs.merge(mm, on="cls", suffixes=("_h", "_m"))
        pairs = pairs.groupby("cls").filter(lambda d: len(d) == 1)
        hit_m = pairs["sym_m"].isin(query_genes).sum()
        hit_h = pairs["sym_h"].isin(query_genes).sum()
        q, r = ("sym_m", "sym_h") if hit_m >= hit_h else ("sym_h", "sym_m")
        print(f"MGI table: your data looks {'mouse' if q == 'sym_m' else 'human'} "
              f"({max(hit_m, hit_h):,} genes found), reference {'human' if r == 'sym_h' else 'mouse'}")
        table = pairs.rename(columns={q: "query_gene", r: "reference_gene"})[["query_gene", "reference_gene"]]
    else:
        table = pd.read_csv(path, dtype=str)
        table.columns = [c.strip().lower() for c in table.columns]
        if not {"query_gene", "reference_gene"} <= set(table.columns):
            sys.exit(f"{path}: needs columns query_gene,reference_gene (or be MGI's HOM_MouseHumanSequence.rpt)")
    table = table.dropna()
    table = table[~table["query_gene"].duplicated(keep=False) & ~table["reference_gene"].duplicated(keep=False)]
    table = table[table["query_gene"].isin(query_genes) & table["reference_gene"].isin(ref_genes)]
    return dict(zip(table["query_gene"], table["reference_gene"]))


def match_genes(query_genes, ref_genes, how, orthologs):
    """query gene -> reference gene for genes both data sets have."""
    ref_set = set(ref_genes)
    if orthologs:
        return read_orthologs(orthologs, set(query_genes), ref_set)
    if how == "upper":
        ref_up = pd.Series(list(ref_set))
        ref_up = ref_up[~ref_up.str.upper().duplicated(keep=False)]
        up = dict(zip(ref_up.str.upper(), ref_up))
        q = pd.Series(list(query_genes))
        q = q[~q.str.upper().duplicated(keep=False)]
        return {g: up[g.upper()] for g in q if g.upper() in up}
    return {g: g for g in query_genes if g in ref_set}


def log_norm(X):
    """Counts per 10,000, then log1p (sparse)."""
    X = sp.csr_matrix(X, dtype=np.float32)
    size = np.asarray(X.sum(axis=1)).ravel()
    size[size == 0] = 1
    X = (sp.diags(1e4 / size) @ X).tocsr()
    X.data = np.log1p(X.data)
    return X


def group_means(X, groups, names):
    return np.vstack([np.asarray(X[groups == g].mean(axis=0)).ravel() for g in names])


def spearman_rows(A, B):
    """Spearman correlation of every row of A with every row of B."""
    def ranks(M):
        R = np.argsort(np.argsort(M, axis=1), axis=1).astype(float)
        R -= R.mean(axis=1, keepdims=True)
        return R / np.linalg.norm(R, axis=1, keepdims=True)
    return ranks(A) @ ranks(B).T


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--input", required=True, help="Your clustered .h5ad (03 or 04b output)")
    p.add_argument("--output", required=True, help="Annotated .h5ad to write")
    p.add_argument("--reference", required=True, help="Labelled reference .h5ad with raw counts")
    p.add_argument("--label-col", required=True, help="Reference obs column with the cell-type labels")
    p.add_argument("--ref-gene-col", default=None,
                   help="Reference var column with gene symbols, if its row names are IDs "
                        "(CELLxGENE files: feature_name)")
    p.add_argument("--cluster-col", "--over-clustering", dest="cluster_col", default="leiden_r0.6",
                   help="Your obs column with clusters (default leiden_r0.6)")
    p.add_argument("--counts-layer", default="counts", help="Layer with raw counts, both data sets (default counts)")
    p.add_argument("--orthologs", default=None,
                   help="Ortholog table when species differ: MGI HOM_MouseHumanSequence.rpt, or a CSV with "
                        "columns query_gene,reference_gene. One-to-one pairs only are used")
    p.add_argument("--gene-match", choices=["exact", "upper"], default="exact",
                   help="Without --orthologs: exact names (default), or upper-cased names (crude; see above)")
    p.add_argument("--min-shared-genes", type=int, default=5000,
                   help="Stop if fewer genes are shared (default 5000)")
    p.add_argument("--markers-per-label", type=int, default=150,
                   help="Genes most above average per reference label, used for the comparison (default 150)")
    p.add_argument("--max-cells-per-label", type=int, default=2000,
                   help="Reference cells used per label for its average (default 2000; random, fixed seed)")
    p.add_argument("--min-cells-per-label", type=int, default=20,
                   help="Reference labels with fewer cells are left out (default 20)")
    p.add_argument("--min-relative", type=float, default=0.5,
                   help="Unassigned if the best correlation is below this times the median best correlation "
                        "over all clusters (default 0.5)")
    p.add_argument("--min-corr", type=float, default=0.1, help="Unassigned below this correlation (default 0.1)")
    p.add_argument("--min-support", type=float, default=0.5,
                   help="Unassigned if the best label's own markers average below this z-score across your "
                        "clusters (default 0.5)")
    p.add_argument("--min-margin", type=float, default=0.03,
                   help="Ambiguous if the two best labels are closer than this times the median best "
                        "correlation (default 0.03)")
    p.add_argument("--prefix", default="ref", help="Prefix of the obs columns written (default ref)")
    p.add_argument("--plot-dir", default="ref_labels")
    args = p.parse_args()

    adata = sc.read_h5ad(args.input)
    if args.cluster_col not in adata.obs:
        sys.exit(f"--cluster-col '{args.cluster_col}' not in {args.input}: "
                 f"{[c for c in adata.obs if c.startswith('leiden')]}")
    ref = sc.read_h5ad(args.reference)
    if args.label_col not in ref.obs:
        sys.exit(f"--label-col '{args.label_col}' not in the reference; columns: {list(ref.obs.columns)[:30]}")
    # counts first, aligned with the reference's own gene order; names may come from a var column
    ref_counts = raw_counts(ref, args.counts_layer, "reference")
    if args.ref_gene_col:
        if args.ref_gene_col not in ref.var:
            sys.exit(f"--ref-gene-col '{args.ref_gene_col}' not in the reference var: {list(ref.var.columns)}")
        names = ref.var[args.ref_gene_col].astype(str)
    else:
        names = pd.Series(ref.var_names, index=ref.var_names)
    unique = ~names.duplicated(keep=False).to_numpy()      # drop symbols shared by several IDs
    ref_pos = dict(zip(names.to_numpy()[unique], np.flatnonzero(unique)))

    gmap = match_genes(adata.var_names, list(ref_pos), args.gene_match, args.orthologs)
    print(f"Genes shared with the reference: {len(gmap):,} (your data {adata.n_vars:,}, reference {ref.n_vars:,})")
    if len(gmap) < args.min_shared_genes:
        sys.exit(f"Only {len(gmap):,} genes shared (< --min-shared-genes {args.min_shared_genes}). Different "
                 "species or gene naming? Give --orthologs (or --gene-match upper), or check the reference.")
    qgenes = list(gmap)
    rgenes = [gmap[g] for g in qgenes]

    # reference: drop small labels, cap cells per label, average per label
    labels = ref.obs[args.label_col].astype(str).to_numpy()
    counts = pd.Series(labels).value_counts()
    small = counts[counts < args.min_cells_per_label]
    if len(small):
        print(f"Left out {len(small)} reference labels with < {args.min_cells_per_label} cells: {', '.join(small.index)}")
    rng = np.random.default_rng(0)
    labs = sorted(counts.index.difference(small.index))
    keep = np.sort(np.concatenate([rng.choice(np.flatnonzero(labels == lab),
                                              min(int(counts[lab]), args.max_cells_per_label), replace=False)
                                   for lab in labs]))
    rX = log_norm(ref_counts[keep][:, [ref_pos[g] for g in rgenes]])
    ref_mean = group_means(rX, labels[keep], labs)
    above = ref_mean - ref_mean.mean(axis=0)
    own = [np.argsort(-above[k])[: args.markers_per_label] for k in range(len(labs))]
    sel = np.unique(np.concatenate(own))
    print(f"Reference: {len(labs)} labels from {len(keep):,} cells; {len(sel):,} marker genes used")

    # your data: same genes, cluster averages
    qX = log_norm(raw_counts(adata, args.counts_layer, "your data")[:, adata.var_names.get_indexer(qgenes)])
    cl = adata.obs[args.cluster_col].astype(str).to_numpy()
    clusters = sorted(pd.unique(cl), key=lambda c: (pd.to_numeric(c, errors="coerce"), c))
    if len(clusters) < 4:
        print(f"WARNING: only {len(clusters)} clusters. Centring genes across so few clusters is unreliable.")
    q_mean = group_means(qX, cl, clusters)[:, sel]
    r_mean = ref_mean[:, sel]
    corr = spearman_rows(q_mean - q_mean.mean(axis=0), r_mean - r_mean.mean(axis=0))
    # z-score of every marker across your clusters, to check a label's own markers are high
    q_all = group_means(qX, cl, clusters)
    q_sd = q_all.std(axis=0)
    z_all = (q_all - q_all.mean(axis=0)) / np.where(q_sd > 0, q_sd, np.inf)

    order = np.argsort(-corr, axis=1)
    best = corr[np.arange(len(clusters)), order[:, 0]]
    second = corr[np.arange(len(clusters)), order[:, 1]]
    floor = max(args.min_corr, args.min_relative * float(np.median(best)))
    margin_cut = args.min_margin * float(np.median(best))
    rows, cluster_label = [], {}
    for i, c in enumerate(clusters):
        b, r2 = labs[order[i, 0]], labs[order[i, 1]]
        support = float(z_all[i, own[order[i, 0]][:30]].mean())
        if best[i] < floor or support < args.min_support:
            label = "Unassigned"
        elif best[i] - second[i] < margin_cut:
            label = f"Ambiguous ({b} / {r2})"
        else:
            label = b
        cluster_label[c] = label
        rows.append({"cluster": c, "cells": int((cl == c).sum()), "label": label, "best_label": b,
                     "corr": round(float(best[i]), 3), "runner_up": r2, "runner_up_corr": round(float(second[i]), 3),
                     "margin": round(float(best[i] - second[i]), 3), "marker_support": round(support, 2)})
    table = pd.DataFrame(rows)
    pre = args.prefix
    adata.obs[f"{pre}_label"] = pd.Categorical([cluster_label[c] for c in cl])
    adata.obs[f"{pre}_corr"] = pd.Series(dict(zip(clusters, best))).reindex(cl).to_numpy()

    plot_dir = pathlib.Path(args.plot_dir)
    plot_dir.mkdir(parents=True, exist_ok=True)
    table.to_csv(plot_dir / "clusters_reference_labels.csv", index=False)
    cm = pd.DataFrame(corr, index=clusters, columns=labs).round(3)
    cm.index.name = "cluster"
    cm.to_csv(plot_dir / "cluster_label_correlation.csv")
    with pd.option_context("display.width", 220, "display.max_colwidth", 45):
        print(table.to_string(index=False))
    if "cell_type_v2" in adata.obs:
        ct = pd.crosstab(adata.obs["cell_type_v2"].astype(str), adata.obs[f"{pre}_label"].astype(str))
        ct.to_csv(plot_dir / "agreement_with_04b.csv")
        print("Cross-table with 04b's cell_type_v2 written to agreement_with_04b.csv")
    n_un = int((table["label"] == "Unassigned").sum())
    n_amb = int(table["label"].str.startswith("Ambiguous").sum())
    print(f"{len(table) - n_un - n_amb}/{len(table)} clusters labelled, {n_amb} ambiguous, {n_un} Unassigned "
          f"(best correlation below {floor:.2f}, or marker support below {args.min_support}); ambiguous "
          f"when the two best are within {margin_cut:.3f}. Median best correlation {np.median(best):.2f}.")

    figstyle.apply_style()
    shown = [labs[k] for k in pd.unique(order[:, 0])]
    H = cm[shown]
    fig, axes = figstyle.subplots(1, 1, w_mm=figstyle.DOUBLE, h_mm=40 + 3.2 * len(clusters))
    ax = axes[0, 0]
    im = ax.imshow(H.to_numpy(), aspect="auto", cmap="viridis", interpolation="nearest")
    ax.set_yticks(range(len(clusters)), [f"{c}  {cluster_label[c]}"[:60] for c in clusters], fontsize=5)
    ax.set_xticks(range(len(shown)), [x[:40] for x in shown], rotation=60, ha="right", fontsize=5)
    cb = fig.colorbar(im, ax=ax, fraction=0.02, pad=0.01)
    cb.set_label("Spearman correlation")
    cb.outline.set_linewidth(0.4)
    fig.tight_layout()
    figstyle.save_figure(fig, plot_dir / "cluster_label_correlation", check=False, source_data=H,
                         legend="Correlation of each cluster's average expression with each reference label's, on "
                                "reference marker genes centred within each dataset. Columns: labels that are the "
                                "best match for at least one cluster.")
    if "X_umap" in adata.obsm:
        fig, axes = figstyle.subplots(1, 1, w_mm=figstyle.ONE_AND_HALF, h_mm=80)
        figstyle.umap(adata, f"{pre}_label", axes[0, 0], legend_loc="on data", legend_fontoutline=1)
        figstyle.save_figure(fig, plot_dir / f"umap_{pre}_label", check=False,
                             legend="UMAP coloured by the label transferred from the reference (per cluster).")

    pathlib.Path(args.output).parent.mkdir(parents=True, exist_ok=True)
    adata.write_h5ad(args.output)
    print(f"Wrote {args.output}")


if __name__ == "__main__":
    main()
