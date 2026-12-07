"""Step 1b (optional): estimate ambient RNA, and remove it only if you choose to.

Ambient RNA is RNA from broken cells that is counted in other cells, so a T cell can seem
to express a macrophage or lung gene. In droplet methods it floats in the buffer. In Parse
split-pool data, barcoding happens inside fixed cells, so RNA floating free in a well is
washed away; but RNA from broken cells that stuck to cells or nuclei before fixation is
barcoded with them. This matters most for tissue, nuclei and FFPE samples.

Two methods, run per sample (round 1 barcodes the sample, so contamination comes from that
sample's own suspension):
  SoupX   (Young & Behjati, GigaScience 2020) measures the ambient profile from near-empty
          barcodes in split-pipe's DGE_unfiltered folder and estimates one contamination
          fraction (rho) per sample. Built for droplets: Parse's near-empty barcodes are mostly
          debris and cell fragments, a stand-in for the ambient pool, not the same thing.
  decontX (Yang et al., Genome Biology 2020) needs no empty barcodes. It models each cell
          as a mix of its own cluster's profile and the other clusters', and estimates a
          contamination fraction per cell. Closer to "RNA from other cells stuck to this one".

By default this step only ESTIMATES: it writes per-sample and per-cell estimates and the
genes each method would remove, and changes nothing. Read them, and check that the two
methods broadly agree, before correcting. --apply soupx or --apply decontx writes a new
.h5ad with corrected counts in X (rounded to whole numbers), the original counts in
layers["counts_uncorrected"], and the estimates in obs. Then continue from step 02 with it.

Needs the R packages SoupX and/or decontX, installed by envs/install_ambient.sh into their own
conda environment, scrna-ambient. This step finds that environment's Rscript by itself.

Usage:
    # estimate only (nothing changes)
    python 01b_ambient_rna.py --input 01_filtered.h5ad --plot-dir ambient_rna/ \
        --unfiltered-dir <combined>/all-sample/DGE_unfiltered
    # decontX only; no unfiltered folder needed
    python 01b_ambient_rna.py --input 01_filtered.h5ad --plot-dir ambient_rna/ --methods decontx
    # correct with one method
    python 01b_ambient_rna.py --input 01_filtered.h5ad --plot-dir ambient_rna/ \
        --unfiltered-dir <combined>/all-sample/DGE_unfiltered --apply decontx --output 01b_ambient.h5ad
"""
import argparse
import contextlib
import importlib.util
import io
import json
import os
import pathlib
import re
import shutil
import subprocess
import sys

import numpy as np
import pandas as pd
import scanpy as sc
import scipy.io
import scipy.sparse as sp

import figstyle

HERE = pathlib.Path(__file__).resolve().parent


def loader():
    spec = importlib.util.spec_from_file_location("load00", HERE / "00_load_parse_output.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def find_rscript(name="scrna-ambient"):
    """Rscript of the scrna-ambient environment if it exists, else Rscript on PATH."""
    conda = os.environ.get("CONDA_EXE") or shutil.which("conda")
    if conda:
        try:
            out = subprocess.run([conda, "env", "list", "--json"], capture_output=True, text=True, timeout=120)
            for env in json.loads(out.stdout).get("envs", []):
                r = pathlib.Path(env) / "bin" / "Rscript"
                if pathlib.Path(env).name == name and r.exists():
                    return str(r)
        except (OSError, ValueError, subprocess.TimeoutExpired):
            pass
    return "Rscript"


def sublibrary(names):
    """split-pipe's sublibrary tag from barcodes like 01_02_03__s4 (None where there is none)."""
    return pd.Series(names).str.extract(r"__(s\d+)$", expand=False).to_numpy()


def soup_profiles(dirs, var_names, batch_col, empty_min, empty_max, keep_sublibs=None):
    """Summed counts of near-empty barcodes, per batch, as a genes x batches table.

    keep_sublibs: only use barcodes from these split-pipe sublibraries (those the cells in
    --input come from), so a sublibrary left out of the analysis does not shape the profile."""
    load00 = loader()
    parts = []
    for d in dirs:
        d = pathlib.Path(d)
        print(f"Reading near-empty barcodes from {d}")
        with contextlib.redirect_stdout(io.StringIO()):   # its "set a cutoff" advice does not apply here
            a = load00.load_one_sample(d, d.parent.name)
        if batch_col not in a.obs:
            sys.exit(f"{d}: cell_metadata has no '{batch_col}' column to split the empty barcodes by")
        totals = np.asarray(a.X.sum(axis=1)).ravel()
        keep = (totals > empty_min) & (totals <= empty_max)
        print(f"  {int(keep.sum()):,} barcodes with {empty_min} < counts <= {empty_max}")
        if keep_sublibs:
            sub = sublibrary(a.obs_names)
            dropped = sorted({x for x in sub[keep & ~np.isin(sub, list(keep_sublibs))] if pd.notna(x)})
            if dropped:
                keep &= np.isin(sub, list(keep_sublibs))
                print(f"  left out sublibraries with no cells in --input: {', '.join(map(str, dropped))}; "
                      f"{int(keep.sum()):,} barcodes used")
        X = sp.csr_matrix(a.X)[keep]
        batches = a.obs[batch_col].astype(str).to_numpy()[keep]
        for b in np.unique(batches):
            parts.append(pd.Series(np.asarray(X[batches == b].sum(axis=0)).ravel(), index=a.var_names, name=b))
    if not parts:
        sys.exit("No near-empty barcodes found; check --unfiltered-dir and --empty-max.")
    table = pd.concat(parts, axis=1).T.groupby(level=0).sum().T
    missing = len(var_names.difference(table.index))
    if missing > 0.1 * len(var_names):
        sys.exit(f"{missing} of {len(var_names)} genes in --input are not in the unfiltered folder(s): "
                 "are they from the same reference and split-pipe run?")
    return table.reindex(var_names).fillna(0)


def quick_clusters(adata, resolution):
    a = adata.copy()
    sc.pp.normalize_total(a, target_sum=1e4)
    sc.pp.log1p(a)
    sc.pp.highly_variable_genes(a, n_top_genes=min(2000, a.n_vars))
    a = a[:, a.var["highly_variable"]].copy()
    sc.pp.pca(a, n_comps=min(30, a.n_obs - 1, a.n_vars - 1), random_state=0)
    sc.pp.neighbors(a, random_state=0)
    sc.tl.leiden(a, resolution=resolution, flavor="igraph", n_iterations=2, random_state=0)
    return a.obs["leiden"].astype(str).to_numpy()


def read_corrected(path, shape):
    m = scipy.io.mmread(path).T.tocsr().astype(np.float32)
    if m.shape != shape:
        sys.exit(f"{path}: shape {m.shape}, expected {shape}")
    return m


def save_plot(summary, methods, plot_dir):
    figstyle.apply_style()
    fig, axes = figstyle.subplots(1, 1, w_mm=max(45, 10 * len(summary) + 25), h_mm=45)
    ax = axes[0, 0]
    x = np.arange(len(summary))
    cols = [c for c in ("soupx_rho", "decontx_median") if c.split("_")[0] in methods]
    width = 0.8 / len(cols)
    names = {"soupx_rho": "SoupX", "decontx_median": "decontX (median cell)"}
    for i, c in enumerate(cols):
        ax.bar(x + (i - (len(cols) - 1) / 2) * width, summary[c] * 100, width=width,
               color=["0.25", "0.65"][i], label=names[c])
    ax.set_xticks(x)
    ax.set_xticklabels(summary.index, rotation=45, ha="right")
    ax.set_ylabel("Ambient fraction (%)")
    if len(cols) > 1:
        ax.legend(frameon=False)
    figstyle.save_figure(fig, plot_dir / "ambient_fraction",
                         legend="Estimated share of each sample's counts that is ambient RNA.", source_data=summary)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--input", required=True, help="QC-filtered .h5ad from 01_qc_filter.py (raw counts in X)")
    p.add_argument("--plot-dir", default="ambient_rna", help="Estimates, tables and plots (default ambient_rna/)")
    p.add_argument("--methods", nargs="+", choices=["soupx", "decontx"], default=["soupx", "decontx"],
                   help="Which estimates to make (default both)")
    p.add_argument("--unfiltered-dir", action="append", default=[],
                   help="split-pipe DGE_unfiltered folder (repeat for each); needed for SoupX")
    p.add_argument("--apply", choices=["soupx", "decontx"], default=None,
                   help="Correct the counts with this method and write --output. Without it, nothing changes.")
    p.add_argument("--output", default=None, help="Corrected .h5ad (only with --apply)")
    p.add_argument("--batch-key", default="sample", help="obs column to estimate separately (default sample)")
    p.add_argument("--empty-min", type=int, default=0, help="SoupX: empty barcodes have more counts than this (default 0)")
    p.add_argument("--empty-max", type=int, default=100,
                   help="SoupX: empty barcodes have at most this many counts (default 100, SoupX's default)")
    p.add_argument("--cluster-col", default=None, help="Use this obs column as clusters instead of quick clustering")
    p.add_argument("--resolution", type=float, default=0.5, help="Quick-clustering resolution (default 0.5)")
    how = p.add_mutually_exclusive_group()
    how.add_argument("--soup-genes", nargs="+", default=None,
                     help="SoupX: estimate rho from genes that most cells cannot express, e.g. markers of a minority cell type (in Parse blood data HBB/PPBP are not reliable; see docs page 5)")
    how.add_argument("--rho", type=float, default=None, help="SoupX: use this contamination fraction for every sample")
    p.add_argument("--tfidf-min", type=float, default=1.0,
                   help="SoupX auto mode: marker-gene specificity cutoff (default 1, SoupX's). Lower it "
                        "(e.g. 0.5) if SoupX reports no plausible marker genes")
    p.add_argument("--soup-quantile", type=float, default=0.9,
                   help="SoupX auto mode: markers must be above this quantile of the ambient profile "
                        "(default 0.9, SoupX's). Lower it (e.g. 0.75) with --tfidf-min if needed")
    p.add_argument("--work-dir", default=None,
                   help="Keep the files passed to R in this folder (default: <plot-dir>/work, deleted when done)")
    p.add_argument("--rscript", default=None,
                   help="Rscript to call (default: the scrna-ambient environment's, else Rscript on PATH)")
    args = p.parse_args()

    methods = list(dict.fromkeys(args.methods + ([args.apply] if args.apply else [])))
    if args.apply and not args.output:
        p.error("--apply needs --output")
    if args.output and not args.apply:
        p.error("--output is only written with --apply; without it this step only estimates")
    if "soupx" in methods and not args.unfiltered_dir:
        p.error("SoupX needs --unfiltered-dir (split-pipe DGE_unfiltered); or use --methods decontx")
    if args.rho is not None and not 0 <= args.rho < 1:
        p.error("--rho must be between 0 and 1")
    args.rscript = args.rscript or find_rscript()
    if shutil.which(args.rscript) is None:
        sys.exit(f"{args.rscript} not found. Run envs/install_ambient.sh as a job (docs/05-core-pipeline.md).")
    print(f"R: {shutil.which(args.rscript)}")

    adata = sc.read_h5ad(args.input)
    if args.batch_key not in adata.obs:
        sys.exit(f"--batch-key '{args.batch_key}' is not in {args.input}")
    X = sp.csr_matrix(adata.X)
    if X.nnz and not np.allclose(X.data[:10000], np.round(X.data[:10000])):
        sys.exit("X does not hold raw counts. Give the output of 01_qc_filter.py, before 02.")
    batches = adata.obs[args.batch_key].astype(str).to_numpy()
    order = list(dict.fromkeys(batches))

    soup = None
    if "soupx" in methods:
        subs = sublibrary(adata.obs_names)
        keep_sublibs = set(subs[pd.notna(subs)]) if pd.notna(subs).all() else None
        soup = soup_profiles(args.unfiltered_dir, adata.var_names, args.batch_key, args.empty_min,
                             args.empty_max, keep_sublibs)
        no_soup = sorted(set(order) - set(soup.columns))
        if no_soup:
            sys.exit(f"No near-empty barcodes for {args.batch_key} {no_soup}; the unfiltered folders have "
                     f"{list(soup.columns)}. Sample names must match those in --input.")

    plot_dir = pathlib.Path(args.plot_dir)
    work = pathlib.Path(args.work_dir) if args.work_dir else plot_dir / "work"
    work.mkdir(parents=True, exist_ok=True)
    clusters_all = pd.Series("", index=adata.obs_names)
    for i, b in enumerate(order):
        d = work / f"b{i}"
        d.mkdir(exist_ok=True)
        idx = np.flatnonzero(batches == b)
        clusters = (adata.obs[args.cluster_col].astype(str).to_numpy()[idx] if args.cluster_col
                    else quick_clusters(adata[idx], args.resolution))
        clusters_all.iloc[idx] = clusters
        if len(set(clusters)) < 2:
            sys.exit(f"{args.batch_key} {b}: only one cluster, so contamination cannot be estimated from it.")
        scipy.io.mmwrite(d / "counts.mtx", X[idx].T.tocoo(), field="integer")
        (d / "genes.txt").write_text("\n".join(adata.var_names) + "\n")
        (d / "cells.txt").write_text("\n".join(adata.obs_names[idx]) + "\n")
        (d / "clusters.txt").write_text("\n".join(clusters) + "\n")
        msg = f"{args.batch_key} {b}: {len(idx):,} cells, {len(set(clusters))} clusters"
        if soup is not None:
            counts = soup[b]
            if counts.sum() == 0:
                sys.exit(f"{args.batch_key} {b}: the near-empty barcodes have no counts")
            pd.DataFrame({"est": counts / counts.sum(), "counts": counts}).to_csv(d / "soup.csv")
            msg += f", {int(counts.sum()):,} ambient counts from near-empty barcodes"
        print(msg)
    (work / "batches.txt").write_text("\n".join(f"b{i}" for i in range(len(order))) + "\n")

    soupx_mode = "fixed" if args.rho is not None else "genes" if args.soup_genes else "auto"
    cmd = [args.rscript, str(HERE / "01b_ambient.R"), f"--work-dir={work}", "--methods=" + ",".join(methods),
           f"--soupx-mode={soupx_mode}"]
    if args.rho is not None:
        cmd.append(f"--rho={args.rho}")
    if args.soup_genes:
        cmd.append("--genes=" + ",".join(args.soup_genes))
    if soupx_mode == "auto":
        cmd += [f"--tfidf-min={args.tfidf_min}", f"--soup-quantile={args.soup_quantile}"]
    if subprocess.run(cmd).returncode:
        sys.exit("The R step failed (message above); nothing was changed.")

    plot_dir.mkdir(parents=True, exist_ok=True)
    blocks = {m: [] for m in methods}   # per-batch corrected rows, stacked once at the end
    row_order = []
    failed_soupx = []
    per_cell = pd.DataFrame({args.batch_key: batches, "cluster": clusters_all.to_numpy()}, index=adata.obs_names)
    rows = []
    for i, b in enumerate(order):
        d = work / f"b{i}"
        idx = np.flatnonzero(batches == b)
        row = {args.batch_key: b, "cells": len(idx)}
        before = X[idx].sum()
        row_order.append(idx)
        for m in methods:
            if m == "soupx" and (d / "soupx_failed.txt").exists():
                # no estimate for this batch: keep its counts as they are in the tables below
                failed_soupx.append(b)
                blocks[m].append(X[idx].astype(np.float32))
                row["soupx_pct_counts_removed"] = np.nan
                continue
            block = read_corrected(d / f"{m}.mtx", (len(idx), X.shape[1]))
            blocks[m].append(block)
            row[f"{m}_pct_counts_removed"] = round(100 * (1 - block.sum() / before), 2)
        if "soupx" in methods:
            failed = d / "soupx_failed.txt"
            row["soupx_rho"] = np.nan if failed.exists() else float((d / "soupx_rho.txt").read_text())
            row["soupx_note"] = ("could not estimate: " + failed.read_text().strip()) if failed.exists() else ""
            if (d / "rho_estimate.pdf").exists():
                shutil.copy(d / "rho_estimate.pdf", plot_dir / f"soupx_rho_estimate_{b}.pdf")
        if "decontx" in methods:
            cont = np.loadtxt(d / "decontx_contamination.txt", ndmin=1)
            per_cell.loc[adata.obs_names[idx], "decontx_contamination"] = cont
            row["decontx_median"] = float(np.median(cont))
            row["decontx_mean"] = float(np.mean(cont))
        rows.append(row)
    summary = pd.DataFrame(rows).set_index(args.batch_key)
    back = np.argsort(np.concatenate(row_order))  # stacked rows -> original cell order
    corrected = {m: sp.vstack(b, format="csr")[back] for m, b in blocks.items()}

    total = np.asarray(X.sum(axis=0)).ravel()
    genes = pd.DataFrame({"gene": adata.var_names, "counts_before": total})
    for m in methods:
        removed = total - np.asarray(corrected[m].sum(axis=0)).ravel()
        genes[f"{m}_removed"] = removed
        genes[f"{m}_fraction_removed"] = np.where(total > 0, removed / np.maximum(total, 1), 0)
    sort_col = f"{(args.apply or methods[0])}_removed"
    genes = genes.sort_values(sort_col, ascending=False)

    summary.to_csv(plot_dir / "ambient_summary.csv")
    genes.to_csv(plot_dir / "ambient_genes_removed.csv", index=False)
    per_cell.to_csv(plot_dir / "ambient_per_cell.csv")
    save_plot(summary, methods, plot_dir)
    with pd.option_context("display.width", 200):
        print(summary.round(4).to_string())
    for m in methods:
        top = genes.sort_values(f"{m}_removed", ascending=False)["gene"].head(10)
        print(f"{m}: genes with most counts removed: {', '.join(top)}")
    if len(methods) == 2:
        ratio = summary["soupx_rho"] / summary["decontx_median"].replace(0, np.nan)
        off = summary.index[(ratio > 3) | (ratio < 1 / 3)]
        if len(off):
            print("NOTE: SoupX and decontX differ more than 3-fold for " + ", ".join(map(str, off)) +
                  ". Treat the estimate as uncertain there; see docs/05-core-pipeline.md.")
    high = [m for m, c in (("soupx", "soupx_rho"), ("decontx", "decontx_median")) if c in summary and (summary[c] > 0.2).any()]
    if high:
        print(f"WARNING: estimate above 20% with {', '.join(high)}. A wrong estimate removes real expression; "
              "check the genes removed before applying.")

    if not args.work_dir:
        shutil.rmtree(work, ignore_errors=True)   # a full copy of the counts; not needed after this
    if failed_soupx:
        print(f"NOTE: SoupX could not estimate for {', '.join(map(str, failed_soupx))} (reason in "
              "ambient_summary.csv, column soupx_note). Try --tfidf-min 0.5 --soup-quantile 0.75, or "
              "--soup-genes with genes some cells cannot express; decontX estimates are unaffected.")
    if args.apply == "soupx" and failed_soupx:
        sys.exit("Not correcting: SoupX has no estimate for " + ", ".join(map(str, failed_soupx)) +
                 ". Fix that first (see the NOTE above), or use --apply decontx.")
    if not args.apply:
        print(f"Estimates only; counts unchanged. Wrote {plot_dir}/ambient_summary.csv. "
              "To correct, rerun with --apply soupx|decontx --output FILE.")
        return
    adata.layers["counts_uncorrected"] = X
    adata.X = corrected[args.apply]
    if "soupx" in methods:
        adata.obs["soupx_rho"] = pd.Series(batches, index=adata.obs_names).map(summary["soupx_rho"]).astype(float)
    if "decontx" in methods:
        adata.obs["decontx_contamination"] = per_cell["decontx_contamination"].astype(float)
    adata.uns["ambient_correction"] = {"method": args.apply, "batch_key": args.batch_key,
                                       "soupx_mode": soupx_mode if args.apply == "soupx" else "",
                                       "empty_range": [args.empty_min, args.empty_max]}
    pathlib.Path(args.output).parent.mkdir(parents=True, exist_ok=True)
    adata.write_h5ad(args.output)
    print(f"Wrote {args.output}: {args.apply}-corrected counts in X, originals in layers['counts_uncorrected']. "
          "Continue from step 02 with this file.")


if __name__ == "__main__":
    main()
