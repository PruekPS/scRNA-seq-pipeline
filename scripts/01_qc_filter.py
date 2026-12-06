"""Step 1: QC filtering for a raw scRNA-seq count matrix.

Implements the QC stage documented in docs/reference/design-decisions.md (QC metrics table):
per-cell/per-gene metrics, adaptive median-absolute-deviation (MAD) outlier
detection (Amezquita et al., OSCA; Hong et al., Nat Commun 2022), and
doublet flagging via Scrublet.

Input is the raw-count .h5ad written by scripts/00_load_parse_output.py.

Usage:
    python 01_qc_filter.py --input raw.h5ad --output filtered.h5ad --plot-dir qc_plots/
    python 01_qc_filter.py --input raw.h5ad --output filtered.h5ad --mad 3 --species mouse
    python 01_qc_filter.py --input raw.h5ad --output filtered.h5ad --species canine --mt-prefix MT-
    python 01_qc_filter.py --input raw.h5ad --output filtered.h5ad --batch-key sample
    # Scrublet's automatic threshold failed (almost no doublets called): fall back per batch
    python 01_qc_filter.py --input raw.h5ad --output filtered.h5ad --doublet-rate-fallback 0.06
    # canine reference with dog mtDNA added; MT-III is a nuclear metallothionein gene, not mitochondrial
    python 01_qc_filter.py --input raw.h5ad --output filtered.h5ad --species canine --mt-exclude MT-III

Doublet options (default behaviour unchanged): Scrublet's automatic threshold can
fail and call almost nothing. --doublet-rate-fallback R flags, in each batch where
Scrublet called fewer than R/5 of cells, the R fraction of cells with the highest
doublet score instead. --doublet-threshold T replaces the automatic call with
doublet_score > T everywhere. qc_plots/doublet_scores.png shows the score
distribution per batch so a threshold can be chosen by eye; obs `doublet_call`
records which rule decided each cell (auto, fallback or manual).
"""
import argparse
import pathlib
import sys

import matplotlib.pyplot as plt
import numpy as np
import scanpy as sc

import figstyle

# Mitochondrial gene-symbol prefix by species convention. Human/canine
# reference annotations (Ensembl/NCBI) both typically use an "MT-" prefix
# (HGNC-style); mouse uses lowercase "mt-" (MGI convention). Canine
# annotation conventions vary more by genome build/GTF source than
# human/mouse do -- override with --mt-prefix if this guess is wrong for
# your specific reference.
SPECIES_MT_PREFIX = {"human": "MT-", "mouse": "mt-", "canine": "MT-"}


def is_outlier(adata, metric, n_mads, upper_only=False):
    values = adata.obs[metric].to_numpy()
    med = np.median(values)
    mad = np.median(np.abs(values - med))
    if mad == 0:
        return np.zeros(len(values), dtype=bool)
    high = values > med + n_mads * mad
    return high if upper_only else (values < med - n_mads * mad) | high


def compute_qc_metrics(adata, mt_prefix, mt_exclude=()):
    adata.var["mt"] = adata.var_names.str.startswith(mt_prefix)
    excluded = [g for g in mt_exclude if g in adata.var_names]
    if excluded:
        adata.var.loc[excluded, "mt"] = False
    unknown = sorted(set(mt_exclude) - set(excluded))
    if unknown:
        print(f"note: --mt-exclude genes not in this data: {unknown}")
    n_mt = int(adata.var["mt"].sum())
    names = sorted(adata.var_names[adata.var["mt"]])
    # A mitochondrial genome has ~13 protein-coding genes (37 with rRNA/tRNA). Listing the matches
    # catches nuclear genes that only share the prefix, e.g. dog MT-III (metallothionein).
    print(f"Mitochondrial genes (prefix '{mt_prefix}'): {n_mt}"
          + (f" -- {', '.join(names)}" if 0 < n_mt <= 60 else ""))
    if n_mt > 40:
        print(f"WARNING: {n_mt} genes match '{mt_prefix}', more than a mitochondrial genome holds. Some may be "
              "nuclear genes sharing the prefix; list them and pass --mt-exclude.")
    if n_mt == 0:
        print(f"WARNING: 0 genes matched mt-prefix '{mt_prefix}' -- pct_counts_mt will be 0 for "
              f"every cell and the mito QC filter will do nothing. Check --species/--mt-prefix "
              f"against the gene symbols actually in this reference (adata.var_names).")
    sc.pp.calculate_qc_metrics(
        adata, qc_vars=["mt"], percent_top=None, log1p=True, inplace=True
    )
    return adata


def flag_outliers(adata, n_mads, hard_mt_ceiling):
    adata.obs["outlier_counts"] = is_outlier(adata, "log1p_total_counts", n_mads)
    adata.obs["outlier_genes"] = is_outlier(adata, "log1p_n_genes_by_counts", n_mads)
    # Upper tail only: a low mitochondrial share is not a sign of a damaged cell.
    adata.obs["outlier_mt"] = is_outlier(adata, "pct_counts_mt", n_mads, upper_only=True) | (
        adata.obs["pct_counts_mt"] > hard_mt_ceiling
    )
    adata.obs["qc_outlier"] = (
        adata.obs["outlier_counts"] | adata.obs["outlier_genes"] | adata.obs["outlier_mt"]
    )
    return adata


def apply_doublet_rules(adata, batch_key=None, rate_fallback=None, manual_threshold=None):
    """Keep Scrublet's automatic call, or replace it per batch (fallback) or everywhere (manual)."""
    adata.obs["predicted_doublet"] = adata.obs["predicted_doublet"].astype(bool)
    adata.obs["doublet_call"] = "auto"
    use_batches = batch_key and batch_key in adata.obs and adata.obs[batch_key].nunique() > 1
    groups = adata.obs[batch_key].astype(str) if use_batches else np.repeat("all", adata.n_obs)
    groups = np.asarray(groups)
    scores = adata.obs["doublet_score"].to_numpy()

    if manual_threshold is not None:
        adata.obs["predicted_doublet"] = scores > manual_threshold
        adata.obs["doublet_call"] = "manual"
        print(f"Doublets: manual threshold doublet_score > {manual_threshold} "
              f"({int(adata.obs['predicted_doublet'].sum()):,} cells)")
    elif rate_fallback is not None:
        fell_back = []
        for g in np.unique(groups):
            m = groups == g
            auto_rate = float(adata.obs["predicted_doublet"].to_numpy()[m].mean())
            if auto_rate < rate_fallback / 5:
                cut = np.quantile(scores[m], 1 - rate_fallback)
                idx = np.where(m)[0]
                adata.obs.iloc[idx, adata.obs.columns.get_loc("predicted_doublet")] = scores[m] > cut
                adata.obs.iloc[idx, adata.obs.columns.get_loc("doublet_call")] = "fallback"
                fell_back.append(f"{g} (auto {auto_rate:.2%})")
        if fell_back:
            print(f"Doublets: automatic threshold replaced by the top {rate_fallback:.1%} of scores in "
                  f"{len(fell_back)} batch(es): {', '.join(fell_back)}")
        else:
            print(f"Doublets: automatic threshold kept in every batch (none below {rate_fallback / 5:.2%})")

    return adata


def flag_doublets(adata, batch_key=None, rate_fallback=None, manual_threshold=None):
    # Running Scrublet pooled across many donors/samples in one call both (a)
    # violates Scrublet's own methodology -- it simulates doublets from and
    # fits a kNN within the SAME library, so mixing 24 donors treats
    # cross-donor cell pairs as plausible same-library doublets, and its
    # per-library doublet-rate assumption breaks (Wolock, Lopez & Klein,
    # Cell Systems 2019 -- the Scrublet paper -- recommends running per
    # 10x lane/sample) -- and (b) is what OOM-killed the real full-scale
    # HPC run even at 400GB: Scrublet's internal simulated-doublet PCA/kNN
    # step holds effectively 2x the full 987,585-cell matrix in memory at
    # once. scanpy's batch_key loops Scrublet per batch internally, so peak
    # memory is bounded by the LARGEST single sample, not the whole dataset.
    if batch_key and batch_key in adata.obs and adata.obs[batch_key].nunique() > 1:
        print(f"Running Scrublet per-batch on '{batch_key}' ({adata.obs[batch_key].nunique()} batches)")
        sc.pp.scrublet(adata, batch_key=batch_key)
    else:
        sc.pp.scrublet(adata)
    apply_doublet_rules(adata, batch_key, rate_fallback, manual_threshold)

    # Scrublet's automatic threshold can fail silently: on a real 165k-cell run it called 2 doublets
    # while clusters of obvious multiplets remained. Say so rather than imply the doublets are gone.
    rate = float(adata.obs["predicted_doublet"].mean())
    if rate < 0.001 and adata.n_obs >= 5000:
        print(f"WARNING: Scrublet called only {rate:.2%} of cells doublets. Its automatic threshold may have "
              f"failed: do not treat doublets as removed. Look at qc_plots/doublet_scores.png, then rerun with "
              f"--doublet-rate-fallback (an expected rate, e.g. 0.06) or --doublet-threshold.")
    return adata


def save_doublet_plot(adata, plot_dir, batch_key):
    groups = (adata.obs[batch_key].astype(str) if batch_key and batch_key in adata.obs
              else np.repeat("all", adata.n_obs))
    groups = np.asarray(groups)
    names = list(np.unique(groups))[:40]
    ncol = min(4, len(names))
    nrow = int(np.ceil(len(names) / ncol))
    fig, axes = figstyle.subplots(nrow, ncol, w_mm=figstyle.DOUBLE, h_mm=28 * nrow)
    bins = np.linspace(0, max(float(adata.obs["doublet_score"].max()), 0.01), 60)
    for ax, g in zip(axes.flat, names):
        m = groups == g
        sc_ = adata.obs["doublet_score"].to_numpy()[m]
        called = adata.obs["predicted_doublet"].to_numpy()[m]
        ax.hist(sc_[~called], bins=bins, color=figstyle.PALETTE[0], linewidth=0)
        ax.hist(sc_[called], bins=bins, color=figstyle.PALETTE[1], linewidth=0)
        ax.set_yscale("log")
        ax.set_title(f"{g}", fontsize=6)
        ax.set_xlabel("Doublet score")
    for ax in list(axes.flat)[len(names):]:
        ax.axis("off")
    fig.tight_layout()
    figstyle.save_figure(fig, pathlib.Path(plot_dir) / "doublet_scores",
                         legend="Scrublet doublet score per batch (log count). Orange: cells called doublets "
                                "by the rule in obs doublet_call (auto, fallback or manual).")


def save_qc_plots(adata, plot_dir):
    plot_dir = pathlib.Path(plot_dir)
    plot_dir.mkdir(parents=True, exist_ok=True)

    # One violin per sample when there are several, so a bad sample is visible. Individual dots
    # are drawn only for small data: they add nothing but file size at 100k+ cells.
    labels = {"total_counts": "Transcripts per cell", "n_genes_by_counts": "Genes per cell",
              "pct_counts_mt": "Mitochondrial transcripts (%)"}
    by_sample = "sample" in adata.obs and 1 < adata.obs["sample"].nunique() <= 40
    fig, axes = figstyle.subplots(1, 3, w_mm=figstyle.DOUBLE, h_mm=50)
    for ax, (metric, label) in zip(axes[0], labels.items()):
        sc.pl.violin(adata, metric, groupby="sample" if by_sample else None, stripplot=adata.n_obs < 20000,
                     jitter=0.4, size=0.3, ax=ax, show=False, rotation=90 if by_sample else None, linewidth=0.3)
        ax.set_ylabel(label)
        ax.set_xlabel("")
        if not by_sample:
            ax.set_xticks([])
        figstyle.rasterize_points(ax)
    fig.tight_layout()
    figstyle.save_figure(fig, plot_dir / "qc_violin",
                         legend="Quality metrics after the hard floors, before outlier and doublet removal.")

    fig, ax = plt.subplots(figsize=(figstyle.SINGLE * figstyle.MM * 0.7, figstyle.SINGLE * figstyle.MM * 0.6))
    order = np.argsort(adata.obs["pct_counts_mt"].to_numpy())
    pts = ax.scatter(adata.obs["total_counts"].to_numpy()[order], adata.obs["n_genes_by_counts"].to_numpy()[order],
                     c=adata.obs["pct_counts_mt"].to_numpy()[order], s=figstyle.point_size(adata.n_obs), linewidths=0,
                     cmap=figstyle.SEQUENTIAL, rasterized=True)
    ax.set_xlabel("Transcripts per cell")
    ax.set_ylabel("Genes per cell")
    fig.colorbar(pts, ax=ax, shrink=0.6, label="Mitochondrial (%)").outline.set_linewidth(0.4)
    figstyle.save_figure(fig, plot_dir / "qc_scatter_counts_vs_genes",
                         legend="Each dot is one cell, before outlier and doublet removal.")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--input", required=True, help="Path to raw .h5ad count matrix")
    parser.add_argument("--output", required=True, help="Path to write filtered .h5ad")
    parser.add_argument("--plot-dir", default="qc_plots", help="Directory for QC plots")
    parser.add_argument(
        "--mad", type=float, default=5.0,
        help="MAD multiplier for adaptive outlier detection (OSCA examples typically use 3-5)",
    )
    parser.add_argument(
        "--mt-ceiling", type=float, default=8.0, dest="mt_ceiling",
        help="Hard mitochondrial-percent ceiling applied in addition to the adaptive threshold",
    )
    parser.add_argument("--species", default="human", choices=["human", "mouse", "canine"])
    parser.add_argument(
        "--mt-prefix", default=None, dest="mt_prefix",
        help="Override the species-inferred mitochondrial gene-symbol prefix "
             "(e.g. if your reference annotation's convention differs from the default)",
    )
    parser.add_argument("--min-genes", type=int, default=200, help="Hard floor: min genes detected per cell")
    parser.add_argument("--min-cells", type=int, default=3, help="Hard floor: min cells a gene must appear in")
    parser.add_argument(
        "--batch-key", default="sample", dest="batch_key",
        help="adata.obs column to run Scrublet separately per batch on (default: 'sample'). "
             "Falls back to a single pooled run automatically if this column is missing or "
             "has only one value (e.g. single-sample data) -- pass '' to force pooled mode.",
    )
    parser.add_argument(
        "--mt-exclude", nargs="+", default=[], metavar="GENE",
        help="Genes that match the mitochondrial prefix but are nuclear, left out of pct_counts_mt "
             "(e.g. MT-III, a dog metallothionein gene, once dog mtDNA genes are named MT-*)",
    )
    dbl = parser.add_mutually_exclusive_group()
    dbl.add_argument(
        "--doublet-rate-fallback", type=float, default=None, metavar="RATE",
        help="Where Scrublet's automatic threshold called fewer than RATE/5 of a batch, flag the RATE "
             "fraction with the highest doublet score instead (e.g. 0.06). Default: off",
    )
    dbl.add_argument(
        "--doublet-threshold", type=float, default=None, metavar="SCORE",
        help="Replace Scrublet's automatic call with doublet_score > SCORE in every batch. Default: off",
    )
    args = parser.parse_args()
    if args.doublet_rate_fallback is not None and not 0 < args.doublet_rate_fallback < 0.5:
        parser.error("--doublet-rate-fallback must be between 0 and 0.5")

    adata = sc.read_h5ad(args.input)
    adata.var_names_make_unique()
    n_cells_raw, n_genes_raw = adata.shape

    sc.pp.filter_cells(adata, min_genes=args.min_genes)
    sc.pp.filter_genes(adata, min_cells=args.min_cells)

    mt_prefix = args.mt_prefix or SPECIES_MT_PREFIX[args.species]
    adata = compute_qc_metrics(adata, mt_prefix=mt_prefix, mt_exclude=args.mt_exclude)
    adata = flag_outliers(adata, n_mads=args.mad, hard_mt_ceiling=args.mt_ceiling)
    adata = flag_doublets(adata, batch_key=args.batch_key or None,
                          rate_fallback=args.doublet_rate_fallback, manual_threshold=args.doublet_threshold)

    figstyle.apply_style()
    save_qc_plots(adata, args.plot_dir)
    save_doublet_plot(adata, args.plot_dir, args.batch_key or None)

    n_before = adata.n_obs
    keep = ~adata.obs["qc_outlier"] & ~adata.obs["predicted_doublet"]
    adata_filtered = adata[keep].copy()
    n_after = adata_filtered.n_obs

    print(f"Loaded:            {n_cells_raw} cells x {n_genes_raw} genes")
    print(f"After hard floors: {n_before} cells x {adata.n_vars} genes")
    print(f"QC outliers:       {int(adata.obs['qc_outlier'].sum())} cells "
          f"(counts={int(adata.obs['outlier_counts'].sum())}, "
          f"genes={int(adata.obs['outlier_genes'].sum())}, "
          f"mito={int(adata.obs['outlier_mt'].sum())})")
    print(f"Predicted doublets: {int(adata.obs['predicted_doublet'].sum())} cells")
    print(f"Final:             {n_after} cells x {adata_filtered.n_vars} genes "
          f"({n_before - n_after} removed)")
    if n_after < 0.1 * n_before:
        worst = max(("counts", "genes", "mt"), key=lambda k: int(adata.obs[f"outlier_{k}"].sum()))
        hint = (" Check the mitochondrial gene list printed above; a nuclear gene that shares the"
                " prefix (e.g. dog MT-III) can be removed with --mt-exclude." if worst == "mt" else "")
        msg = (f"QC kept {n_after} of {n_before} cells; most were removed by the {worst} filter.{hint}")
        if n_after == 0:
            sys.exit("ERROR: " + msg)
        print("WARNING: " + msg)

    pathlib.Path(args.output).parent.mkdir(parents=True, exist_ok=True)
    adata_filtered.write_h5ad(args.output)


if __name__ == "__main__":
    main()
