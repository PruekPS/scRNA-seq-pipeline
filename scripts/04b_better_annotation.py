"""Step 4b (replaces 04's demo annotation): finer marker set + confidence-gated
scoring to address the scale-breakdown documented in
docs/reference/annotation.md and docs/reference/real-data-validation.md.

Two concrete, documented failures in the original 6-category
scripts/04_markers_annotation.py demo dictionary, both from the real 50k-cell
Parse subset run at 20 real clusters (resolution 0.6):
  1. "Least-negative-wins" artifact: argmax over raw mean marker scores always
     picks a label even when every score is weak/negative -- several clusters
     got confidently labeled despite no real marker signal.
  2. Too coarse: 6 categories can't cover real PBMC heterogeneity at ~20
     clusters -- e.g. several genuinely distinct T-cell states all collapsed
     into "T cell", and some got mislabeled "Platelet" off weak PPBP/PF4
     ambient signal.

This script does NOT change scripts/04_markers_annotation.py -- that stays as
the original, already-validated PBMC3k smoke-test demo. This is a separate,
additive step for real-scale data:
  - A finer-grained marker dictionary (T-cell subsets, monocyte subsets,
    pDC vs cDC, plasma cells, HSPCs) instead of 6 broad buckets.
  - Cluster scores are z-scored ACROSS CLUSTERS per label before comparison,
    so labels with naturally higher/lower raw score ranges don't dominate.
  - A cluster is only assigned a label if (a) the top z-score is positive AND
    (b) it beats the runner-up by --margin (default 0.5 SD). Otherwise it's
    marked "Ambiguous (top1 / top2)" for manual review instead of forced.

This is still a marker-dictionary heuristic, not a reference-based classifier
(e.g. CellTypist, Azimuth) -- see docs/reference/design-decisions.md roadmap for
that flagged-but-not-yet-adopted alternative.

Multi-species: --species selects one of three PBMC/blood-immune marker
dictionaries (human, mouse, canine). Human and mouse marker choices follow
standard immunology nomenclature/case convention for each species (MGI
lowercase-after-first-letter for mouse gene symbols, e.g. Cd3d not CD3D) and
are broadly consistent with large reference atlases (Tabula Sapiens, Science
2022, for human; Tabula Muris Consortium, Nature 2018, and ImmGen, Heng et
al. Nat Immunol 2008, for mouse). Canine immune-marker orthology is
considerably less standardized -- there is no equivalent large public
reference atlas as canonical as the human/mouse ones -- so the canine
dictionary here is a starting point carried over from human nomenclature
(canine gene symbols largely follow human-style HGNC-like naming, unlike
mouse's distinct case convention) and should be manually validated against
your specific canine reference annotation and, ideally, known canine
PBMC marker literature before trusting its output.

Validated on the real 907,696-cell full-scale run (2026-08-02, species=human,
resolution=0.6): 12/16 clusters confidently assigned, 4 correctly flagged
Ambiguous (3 CD4/CD8 T-cell boundary clusters, 1 Platelet/HSPC boundary
cluster) rather than forced into a wrong label. Mouse/canine dictionaries
are not yet validated against real non-human data.

Input: the clustered .h5ad written by scripts/03_cluster.py (optionally after
02b_harmony_integration.py).

Usage:
    python 04b_better_annotation.py --input clustered.h5ad --output annotated_v2.h5ad \
        --resolution 0.6 --plot-dir marker_plots_v2/ --margin 0.5
    python 04b_better_annotation.py --input clustered.h5ad --output annotated_v2.h5ad \
        --species mouse
    python 04b_better_annotation.py --input clustered.h5ad --output annotated_v2.h5ad \
        --species canine

Tissue (non-blood) samples: --panel lung_tme uses configs/marker_panels/lung_tme_<species>.csv
(24 lung and tumour-microenvironment lineages: immune, myeloid incl. alveolar and interstitial
macrophages and osteoclasts, endothelial, stromal, lung epithelial, mesothelial, osteoblastic,
cycling). --marker-file uses your own CSV (columns label,gene). With either, a label can only win
a cluster where its markers are detected (--min-cluster-detect, default 10% of the cluster's cells)
and score above background (--min-score, default 0): a tissue panel has labels absent from a
sample, and comparing clusters alone can crown one of those.
    python 04b_better_annotation.py --input clustered.h5ad --output annotated_v2.h5ad \
        --species mouse --panel lung_tme
"""
import argparse
import pathlib

import numpy as np
import pandas as pd
import scanpy as sc

import figstyle

# Finer-grained than scripts/04_markers_annotation.py's PBMC_MARKERS -- more
# categories so real clusters have somewhere specific to land instead of
# collapsing into one of 6 broad buckets. See module docstring for the
# per-species caveats (especially canine).
FINE_PBMC_MARKERS_HUMAN = {
    "CD4 T cell": ["IL7R", "CD3D", "CD3E", "CD4"],
    "CD8 T cell": ["CD8A", "CD8B", "CD3D", "CD3E"],
    "Treg": ["FOXP3", "IL2RA", "CTLA4"],
    "NK cell": ["NKG7", "GNLY", "KLRD1", "NCAM1"],
    "B cell": ["MS4A1", "CD79A", "CD79B", "CD19"],
    "Plasma cell": ["MZB1", "JCHAIN", "XBP1"],
    "CD14+ Monocyte": ["CD14", "LYZ", "S100A8", "S100A9"],
    "CD16+ Monocyte": ["FCGR3A", "MS4A7", "CDKN1C"],
    "cDC": ["FCER1A", "CLEC10A", "CD1C"],
    "pDC": ["LILRA4", "IL3RA", "GZMB"],
    "Platelet": ["PPBP", "PF4", "ITGA2B"],
    "HSPC": ["CD34", "SOX4", "SPINK2"],
}

# Mouse orthologs, MGI gene-symbol casing (first letter capital, rest
# lowercase). Some markers differ from the direct human ortholog because the
# more commonly used mouse marker for that population differs in practice
# (e.g. Lyz2 not Lyz1, Cd8b1 not Cd8b, Ncr1/Klrb1c for NK instead of KLRD1,
# Siglech for pDC -- these are the markers ImmGen/Tabula Muris-style mouse
# immunology papers actually use, not literal 1:1 symbol translations).
FINE_PBMC_MARKERS_MOUSE = {
    "CD4 T cell": ["Il7r", "Cd3d", "Cd3e", "Cd4"],
    "CD8 T cell": ["Cd8a", "Cd8b1", "Cd3d", "Cd3e"],
    "Treg": ["Foxp3", "Il2ra", "Ctla4"],
    "NK cell": ["Nkg7", "Ncr1", "Klrb1c"],
    "B cell": ["Ms4a1", "Cd79a", "Cd79b", "Cd19"],
    "Plasma cell": ["Sdc1", "Jchain", "Xbp1"],
    "CD14+ Monocyte": ["Cd14", "Lyz2", "S100a8", "S100a9"],
    "CD16+ Monocyte": ["Fcgr4", "Nr4a1", "Cx3cr1"],
    "cDC": ["Itgax", "Xcr1", "Clec9a", "Sirpa"],
    "pDC": ["Siglech", "Bst2", "Il3ra"],
    "Platelet": ["Pf4", "Itga2b", "Gp9"],
    "HSPC": ["Cd34", "Kit", "Flt3"],
}

# Canine -- see module docstring caveat. Carried over from the human
# dictionary (canine symbols generally mirror human HGNC-style naming) with
# a few entries dropped where the human gene has no well-annotated canine
# ortholog in common references (e.g. FCER1A, LILRA4). Validate against
# your actual canine GTF/annotation -- gene presence and naming vary more
# across canine reference builds than across human ones.
FINE_PBMC_MARKERS_CANINE = {
    "CD4 T cell": ["IL7R", "CD3D", "CD3E", "CD4"],
    "CD8 T cell": ["CD8A", "CD8B", "CD3D", "CD3E"],
    "Treg": ["FOXP3", "IL2RA", "CTLA4"],
    "NK cell": ["NKG7", "GNLY", "KLRD1", "NCAM1"],
    "B cell": ["MS4A1", "CD79A", "CD79B", "CD19"],
    "Plasma cell": ["MZB1", "JCHAIN", "XBP1"],
    "CD14+ Monocyte": ["CD14", "LYZ", "S100A8", "S100A9"],
    "CD16+ Monocyte": ["FCGR3A", "MS4A7"],
    "cDC": ["CLEC10A", "CD1C"],
    "pDC": ["IL3RA", "GZMB"],
    "Platelet": ["PPBP", "PF4", "ITGA2B"],
    "HSPC": ["CD34", "SPINK2"],
}

PANEL_DIR = pathlib.Path(__file__).resolve().parent.parent / "configs" / "marker_panels"

SPECIES_MARKERS = {
    "human": FINE_PBMC_MARKERS_HUMAN,
    "mouse": FINE_PBMC_MARKERS_MOUSE,
    "canine": FINE_PBMC_MARKERS_CANINE,
}


def load_marker_file(path):
    """label -> genes from a CSV with columns label,gene (one row per gene; '#' lines skipped)."""
    t = pd.read_csv(path, comment="#", dtype=str).dropna(how="all")
    t.columns = [c.strip().lower() for c in t.columns]
    if not {"label", "gene"} <= set(t.columns):
        raise SystemExit(f"{path}: needs columns 'label' and 'gene', found {list(t.columns)}")
    t = t.dropna(subset=["label", "gene"])
    t["label"], t["gene"] = t["label"].str.strip(), t["gene"].str.strip()
    panel = {lab: list(dict.fromkeys(g["gene"])) for lab, g in t.groupby("label", sort=False)}
    if len(panel) < 2:
        raise SystemExit(f"{path}: needs at least two labels to compare")
    return panel


def detect_markers(adata, groupby, n_genes=25):
    sc.tl.rank_genes_groups(adata, groupby=groupby, method="wilcoxon", use_raw=True)
    return sc.get.rank_genes_groups_df(adata, group=None).groupby("group").head(n_genes)


def cluster_detection(adata, groupby, present):
    """Per cluster and label: the share of the cluster's cells detecting each marker, averaged
    over the label's markers."""
    groups = adata.obs[groupby].astype(str)
    out = {}
    for label, genes in present.items():
        if not genes:
            continue
        x = adata.raw[:, genes].X
        hit = (x > 0).astype(np.float32)
        hit = hit.toarray() if hasattr(hit, "toarray") else np.asarray(hit)
        out[label] = pd.DataFrame(hit, index=adata.obs_names).groupby(groups.to_numpy()).mean().mean(axis=1)
    return pd.DataFrame(out)


def annotate_with_confidence(adata, groupby, marker_dict, margin=0.5, min_score=None, min_cluster_detect=None):
    """Label each cluster by z-scored marker-set scores.

    With min_score / min_cluster_detect (tissue panels), a label can only win a cluster where
    its markers are detected (on average in at least min_cluster_detect of the cluster's cells)
    and its score is above background. Without this, a label absent from the whole sample has a
    column of pure noise, which z-scoring stretches to the same scale as real labels, so it can
    win a cluster or make a real label look ambiguous."""
    present = {
        label: [g for g in genes if g in adata.raw.var_names]
        for label, genes in marker_dict.items()
    }
    missing = {label: genes for label, genes in marker_dict.items() if not present.get(label)}
    if missing:
        print(f"Warning: no marker genes found in var_names for: {list(missing)} -- skipping these labels")

    def col(label):   # h5ad cannot store '/' in a column name
        return "score_" + label.replace("/", "-")

    for label, genes in present.items():
        if genes:
            sc.tl.score_genes(adata, gene_list=genes, score_name=col(label), use_raw=True)

    labels = [label for label in present if present[label]]
    score_cols = [col(label) for label in labels]
    cluster_scores = adata.obs.groupby(groupby, observed=True)[score_cols].mean()
    cluster_scores.columns = labels

    # z-score each label's column across clusters -- puts every marker set on
    # a comparable scale before we compare them to each other within a row.
    std = cluster_scores.std(axis=0, ddof=0).replace(0, 1.0)
    z = (cluster_scores - cluster_scores.mean(axis=0)) / std

    gated = min_score is not None or min_cluster_detect is not None
    if gated:
        detect = cluster_detection(adata, groupby, present).reindex(index=z.index.astype(str), columns=labels)
        detect.index = z.index
        eligible = pd.DataFrame(True, index=z.index, columns=labels)
        if min_score is not None:
            eligible &= cluster_scores > min_score
        if min_cluster_detect is not None:
            eligible &= detect >= min_cluster_detect

    results = {}
    for cluster, row in z.iterrows():
        if gated:
            ok = row[eligible.loc[cluster]].sort_values(ascending=False)
            if ok.empty:
                results[cluster] = f"Ambiguous (no panel markers detected; nearest: {row.idxmax()})"
                continue
            if len(ok) == 1:
                results[cluster] = ok.index[0] if ok.iloc[0] > 0 else f"Ambiguous (weak: {ok.index[0]})"
                continue
            ranked = ok
        else:
            ranked = row.sort_values(ascending=False)
        top_label, top_score = ranked.index[0], ranked.iloc[0]
        second_label, second_score = ranked.index[1], ranked.iloc[1]
        confident = (top_score > 0) and (top_score - second_score >= margin)
        if confident:
            results[cluster] = top_label
        else:
            results[cluster] = f"Ambiguous ({top_label} / {second_label})"

    adata.obs["cell_type_v2"] = adata.obs[groupby].map(results).astype(str)
    return adata, cluster_scores, z, results


def marker_detection(adata, groupby, marker_dict, min_detect=0.02):
    """Per marker: the highest share of cells detecting it in any cluster.

    Single-nucleus and FFPE data lose many short or cytoplasmic transcripts (e.g. NKG7,
    PRF1, CD8B), so a label can be missing because its markers were never captured, not
    because the cells are absent. This reports it; it does not change any label.
    """
    rows = []
    groups = adata.obs[groupby].astype(str).to_numpy()
    for label, genes in marker_dict.items():
        for g in genes:
            if g not in adata.raw.var_names:
                rows.append({"label": label, "gene": g, "in_data": False, "max_cluster_detect": 0.0, "best_cluster": ""})
                continue
            x = adata.raw[:, g].X
            hit = (x.toarray() if hasattr(x, "toarray") else np.asarray(x)).ravel() > 0
            share = pd.Series(hit).groupby(groups).mean()
            rows.append({"label": label, "gene": g, "in_data": True, "max_cluster_detect": round(float(share.max()), 4),
                         "best_cluster": str(share.idxmax())})
    table = pd.DataFrame(rows)
    table["low_detection"] = table["max_cluster_detect"] < min_detect
    weak = table.groupby("label")["low_detection"].agg(["sum", "size"])
    weak = weak[weak["sum"] * 2 > weak["size"]]
    if len(weak):
        print(f"WARNING: most markers are detected in under {min_detect:.0%} of cells of every cluster for: "
              + ", ".join(f"{lab} ({int(r['sum'])}/{int(r['size'])})" for lab, r in weak.iterrows()))
        print("  These labels cannot be called reliably. In nuclei or FFPE data, short transcripts are often lost;"
              " check marker_detection.csv and use markers that are detected. See docs/05-core-pipeline.md.")
    return table


def save_marker_plots(adata, groupby, marker_dict, plot_dir):
    plot_dir = pathlib.Path(plot_dir)
    plot_dir.mkdir(parents=True, exist_ok=True)

    figstyle.marker_dotplot(adata, marker_dict, groupby, plot_dir / "marker_dotplot_fine",
                            "Dot size, fraction of cells expressing the gene; colour, mean expression. "
                            "Genes are grouped by the cell type they mark.")

    fig, axes = figstyle.subplots(1, 1, w_mm=100, h_mm=70)
    figstyle.umap(adata, "cell_type_v2", axes[0, 0])
    figstyle.save_figure(fig, plot_dir / "umap_annotated_v2", legend="UMAP coloured by confidence-gated cell-type label.")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--input", required=True, help="Path to clustered .h5ad from 03_cluster.py")
    parser.add_argument("--output", required=True, help="Path to write the annotated .h5ad")
    parser.add_argument("--plot-dir", default="marker_plots_v2", help="Directory for marker/annotation plots")
    parser.add_argument("--resolution", default="0.6", help="Which leiden_r<resolution> column to annotate")
    parser.add_argument("--species", default="human", choices=["human", "mouse", "canine"],
                         help="Selects the marker dictionary -- see module docstring for per-species caveats")
    parser.add_argument("--panel", default="pbmc", choices=["pbmc", "lung_tme"],
                         help="Marker panel: pbmc (default; blood immune cells) or lung_tme (lung and "
                              "tumour microenvironment, configs/marker_panels/lung_tme_<species>.csv)")
    parser.add_argument("--marker-file", default=None,
                         help="Your own panel: CSV with columns label,gene (overrides --panel)")
    parser.add_argument("--min-score", type=float, default=None,
                         help="A cluster's top label must score above this (gene-set score vs background "
                              "genes). Default: 0 with --panel lung_tme or --marker-file; off with pbmc")
    parser.add_argument("--min-cluster-detect", type=float, default=None,
                         help="A label can win a cluster only if its markers are detected, on average, in at "
                              "least this share of the cluster's cells. Default: 0.1 with --panel lung_tme or "
                              "--marker-file; off with pbmc. Lower it (e.g. 0.05) for nuclei or FFPE data")
    parser.add_argument("--margin", type=float, default=0.5,
                         help="Minimum z-score gap (in SDs) between top and runner-up label "
                              "to accept a confident assignment; below this, cluster is 'Ambiguous'")
    parser.add_argument("--min-detect", type=float, default=0.02,
                         help="Report markers detected in fewer than this share of cells in every cluster "
                              "(default 0.02). Report only; labels do not change.")
    parser.add_argument("--markers-csv", default=None, help="Optional path to write the top-markers-per-cluster table")
    args = parser.parse_args()

    if args.marker_file:
        marker_dict = load_marker_file(args.marker_file)
        source = args.marker_file
    elif args.panel == "pbmc":
        marker_dict = SPECIES_MARKERS[args.species]
        source = f"built-in PBMC markers ({args.species})"
    else:
        path = PANEL_DIR / f"{args.panel}_{args.species}.csv"
        if not path.exists():
            raise SystemExit(f"No {args.panel} panel for {args.species} ({path}); give --marker-file")
        marker_dict = load_marker_file(path)
        source = str(path)
    tissue = args.panel != "pbmc" or bool(args.marker_file)
    min_score = args.min_score if args.min_score is not None else (0.0 if tissue else None)
    min_cluster_detect = args.min_cluster_detect if args.min_cluster_detect is not None else (0.1 if tissue else None)
    print(f"Markers: {source}: {len(marker_dict)} labels"
          + (f"; a label must score above {min_score}" if min_score is not None else "")
          + (f" and be detected in {min_cluster_detect:.0%} of a cluster's cells" if min_cluster_detect is not None else ""))

    adata = sc.read_h5ad(args.input)
    groupby = f"leiden_r{float(args.resolution)}"  # '1' and '1.0' both mean the column leiden_r1.0
    if groupby not in adata.obs:
        raise SystemExit(f"{groupby} not found -- available: {[c for c in adata.obs if c.startswith('leiden_r')]}")

    markers_df = detect_markers(adata, groupby)
    print(markers_df.groupby("group").head(5).to_string(index=False))

    adata, cluster_scores, z, results = annotate_with_confidence(adata, groupby, marker_dict, margin=args.margin,
                                                                 min_score=min_score, min_cluster_detect=min_cluster_detect)
    print()
    print("Per-cluster z-scored marker-set scores:")
    print(z.round(2).to_string())
    print()
    n_ambiguous = sum(1 for v in results.values() if v.startswith("Ambiguous"))
    print(f"Assigned {len(results) - n_ambiguous}/{len(results)} clusters confidently "
          f"(margin >= {args.margin} SD); {n_ambiguous} flagged Ambiguous for manual review.")
    print(pd.Series(results).to_string())

    figstyle.apply_style()
    save_marker_plots(adata, groupby, marker_dict, args.plot_dir)
    detection = marker_detection(adata, groupby, marker_dict, args.min_detect)
    detection.to_csv(pathlib.Path(args.plot_dir) / "marker_detection.csv", index=False)

    if args.markers_csv:
        markers_df.to_csv(args.markers_csv, index=False)

    pathlib.Path(args.output).parent.mkdir(parents=True, exist_ok=True)
    adata.write_h5ad(args.output)


if __name__ == "__main__":
    main()
