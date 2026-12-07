#!/usr/bin/env python3
"""Step 05e (optional): expression-inferred copy number, to support or question a tumour call.

Tumour cells often carry gains and losses of whole chromosomes or long segments. Many genes
in a gained segment are then expressed a little higher, so a running mean of expression along
the genome, relative to normal cells, shows the segment. This step builds that profile for
each cell group and for each cell. Expression only suggests copy number; it does not measure it.

Baseline. A random half of the cells in --reference-groups (cell types you are sure are normal,
for example T cells and endothelial cells) forms the baseline. The other half is held out as a
negative control and as the null for every test.

Group tests. For each group in --test-groups:
  shift       how far the group's chromosome segments (about --segment-genes genes each) sit from
              the baseline: the spread of the median log ratio per segment. A gained segment
              moves the median of all its genes; a cell type's own expression programme moves only
              some genes and barely moves the median. Tested against pools of held-out cells with
              the same total counts (shallow pools are noisier), then corrected for that noise.
  split_r     mean correlation between the group's profiles from different values of --split-col
              (samples, scrolls, blocks). A real change is the same in every sample.
Every normal cell type that is not part of the reference still differs from it a little, so
noise is not the right comparison on its own. Give --control-groups: normal cell types outside
the reference (fibroblasts, epithelial cells). A group is called "CNV-like" when its shift is
above noise, at least --min-fold times the largest shift among the control groups, and the same
across splits. Without control groups the step can say only whether a group is above noise.

Cell scores. Each cell's own profile is compared with a consensus profile built from
--consensus-groups (default: the groups called CNV-like) in the OTHER splits only, so a cell
never scores against itself. cnv_score is how much of the consensus the cell carries (1: as
strong as the consensus, 0: none), counting only the part of the consensus that the control
groups do not share, so a control cell type scores about 0; cnv_corr is the plain correlation, which ignores strength and
so also catches cells whose own expression merely resembles the consensus in shape. cnv_high
marks cells whose cnv_score is above the 95th percentile of held-out reference cells. With one
split, cells are split at random in two.

Gene positions come from a GTF (the one in your split-pipe reference folder; gene lines,
matched on gene ID when adata.var has gene_id or gene_ids, else on gene_name) or a CSV/TSV with columns
gene,chrom,start. Numbered chromosomes and X are used by default; Y, MT and unplaced contigs are
dropped. Use --chromosomes to choose.

Writes obs columns cnv_score, cnv_corr and cnv_high, and in --plot-dir: cnv_group_summary.csv,
cnv_group_profiles.csv, cnv_chromosome_medians.csv, cnv_cell_scores_by_group.csv and Fig_cnv.

Usage:
    python 05e_infer_cnv.py --input 05_labeled.h5ad --output 05e_cnv.h5ad \
        --gene-positions /path/to/split-pipe/reference/genes.gtf \
        --groupby cell_type --reference-groups "T cell" "Endothelial" "Macrophage" \
        --control-groups Fibroblast "AT2 cell" --split-col sample --plot-dir cnv
"""
import argparse
import gzip
import pathlib
import re
import sys

import anndata as ad
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scipy.sparse as sp

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import figstyle  # noqa: E402


def read_positions(path):
    """Return (by_id, by_name): gene -> (chrom, start). Names on more than one locus are dropped."""
    p = str(path)
    if re.search(r"\.gtf(\.gz)?$", p):
        opener = gzip.open if p.endswith(".gz") else open
        by_id, by_name = {}, {}
        with opener(p, "rt") as fh:
            for line in fh:
                if line.startswith("#"):
                    continue
                c = line.rstrip("\n").split("\t")
                if len(c) < 9 or c[2] != "gene":
                    continue
                gid = re.search(r'gene_id "([^"]+)"', c[8])
                gname = re.search(r'gene_name "([^"]+)"', c[8])
                if gid:
                    by_id[gid.group(1)] = (c[0], int(c[3]))
                if gname:
                    by_name.setdefault(gname.group(1), []).append((c[0], int(c[3])))
        if not by_id and not by_name:
            sys.exit(f"No 'gene' lines found in {p}. Give a GTF with gene lines, or a CSV with gene,chrom,start.")
        return by_id, {k: v[0] for k, v in by_name.items() if len(v) == 1}
    t = pd.read_csv(p, sep="\t" if p.endswith((".tsv", ".txt")) else ",")
    if not {"gene", "chrom", "start"} <= set(t.columns):
        sys.exit(f"{p}: needs columns gene,chrom,start (found {list(t.columns)}).")
    t = t.drop_duplicates("gene", keep=False)
    return {}, dict(zip(t.gene.astype(str), zip(t.chrom.astype(str), t.start.astype(int))))


def chrom_key(c):
    s = re.sub(r"^chr", "", str(c), flags=re.I)
    return (1, 0) if s.upper() == "X" else (0, int(s))


def default_chromosomes(chroms):
    keep = [c for c in set(chroms) if re.fullmatch(r"(chr)?(\d+|X)", str(c), flags=re.I)]
    return sorted(keep, key=chrom_key)


def smooth(M, bounds, window, min_genes=15):
    """Centred running mean along genes within each chromosome (windows shortened at the ends).
    M is cells x genes; chromosomes with fewer than min_genes genes become NaN."""
    out = np.full(M.shape, np.nan, dtype=np.float32)
    h = window // 2
    for s, e in bounds:
        n = e - s
        if n < min_genes:
            continue
        cs = np.zeros((M.shape[0], n + 1))
        np.cumsum(M[:, s:e], axis=1, dtype=np.float64, out=cs[:, 1:])
        i = np.arange(n)
        lo, hi = np.maximum(i - h, 0), np.minimum(i + h + 1, n)
        out[:, s:e] = (cs[:, hi] - cs[:, lo]) / (hi - lo)
    return out


class Genome:
    """Genes in genome order, the baseline and the profile functions."""

    def __init__(self, counts, lib, chrom, bounds, window, ref_cp, segment_genes):
        self.counts, self.lib, self.chrom, self.bounds, self.window = counts, lib, chrom, bounds, window
        self.ref_cp = ref_cp
        self.log_ref = np.log1p(ref_cp)
        # chromosome pieces of about segment_genes genes (a short chromosome is one piece)
        self.segments = [part for s, e in bounds
                         for part in np.array_split(np.arange(s, e), max(1, round((e - s) / segment_genes)))]
        self.seg_w = np.array([len(x) for x in self.segments], float)

    def log_ratio(self, mask):
        cnt = np.asarray(self.counts[mask].sum(axis=0)).ravel()
        cp = cnt / max(self.lib[mask].sum(), 1) * 1e4
        return np.clip(np.log2((cp + 0.25) / (self.ref_cp + 0.25)), -3, 3)

    def profile(self, mask):
        p = smooth(self.log_ratio(mask)[None, :], self.bounds, self.window)[0]
        return p - np.nanmedian(p)

    def segment_medians(self, mask):
        lr = self.log_ratio(mask)
        return np.array([np.median(lr[x]) for x in self.segments])

    def shift(self, mask):
        v = self.segment_medians(mask)
        m = np.average(v, weights=self.seg_w)
        return float(np.sqrt(np.average((v - m) ** 2, weights=self.seg_w)))

    def cell_profiles(self, idx):
        X = self.counts[idx].toarray().astype(np.float32)
        X = np.log1p(X / np.maximum(self.lib[idx], 1)[:, None] * 1e4) - self.log_ref
        S = smooth(np.clip(X, -3, 3), self.bounds, self.window)
        return S - np.nanmedian(S, axis=1, keepdims=True)


def corr(p, q):
    ok = ~np.isnan(p) & ~np.isnan(q)
    return float(np.corrcoef(p[ok], q[ok])[0, 1]) if ok.sum() > 10 else np.nan


def pool_to_depth(idx, lib, target, rng):
    """Random cells from idx whose counts add up to about target."""
    order = rng.permutation(idx)
    n = int(np.searchsorted(np.cumsum(lib[order]), target)) + 1
    return order[: max(5, min(n, len(order)))]


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--input", required=True)
    p.add_argument("--output", required=True)
    p.add_argument("--gene-positions", required=True, help="GTF (.gtf/.gtf.gz) or CSV/TSV with gene,chrom,start")
    p.add_argument("--groupby", required=True, help="obs column with cell-type labels")
    p.add_argument("--reference-groups", nargs="+", required=True, help="labels of cells you are sure are normal")
    p.add_argument("--test-groups", nargs="+", default=None, help="labels to test (default: every other label)")
    p.add_argument("--control-groups", nargs="+", default=None,
                   help="normal cell types outside the reference (e.g. Fibroblast); needed for a CNV-like call")
    p.add_argument("--min-fold", type=float, default=1.5,
                   help="CNV-like needs a shift at least this many times the largest control shift (default 1.5)")
    p.add_argument("--segment-genes", type=int, default=150,
                   help="genes per chromosome piece for the shift (default 150)")
    p.add_argument("--consensus-groups", nargs="+", default=None,
                   help="labels whose shared profile the cell score uses (default: groups called CNV-like)")
    p.add_argument("--split-col", default="sample", help="obs column for consistency and leave-one-out (default sample)")
    p.add_argument("--counts-layer", default="counts")
    p.add_argument("--chromosomes", nargs="+", default=None, help="default: numbered chromosomes and X")
    p.add_argument("--window", type=int, default=101, help="genes in the running mean (default 101)")
    p.add_argument("--min-ref-cp", type=float, default=0.5,
                   help="keep genes with at least this many counts per 10k in the baseline pool (default 0.5)")
    p.add_argument("--min-cells", type=int, default=20)
    p.add_argument("--min-cells-split", type=int, default=8)
    p.add_argument("--min-split-r", type=float, default=0.5)
    p.add_argument("--min-genes", type=int, default=2000, help="stop if fewer genes have positions (default 2000)")
    p.add_argument("--n-null", type=int, default=200)
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--plot-dir", default="cnv")
    args = p.parse_args()
    rng = np.random.default_rng(args.seed)
    out_dir = pathlib.Path(args.plot_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    a = ad.read_h5ad(args.input)
    if args.groupby not in a.obs:
        sys.exit(f"--groupby {args.groupby} is not an obs column ({list(a.obs.columns)})")
    if args.counts_layer in a.layers:
        counts_all = a.layers[args.counts_layer]
    else:
        counts_all = a.X
        if not np.allclose((counts_all[:200].data if sp.issparse(counts_all) else counts_all[:200]) % 1, 0):
            sys.exit(f"No '{args.counts_layer}' layer and X is not whole numbers. Give --counts-layer.")
        print(f"NOTE: no '{args.counts_layer}' layer; using X as counts.")
    counts_all = sp.csr_matrix(counts_all)
    lib = np.asarray(counts_all.sum(axis=1)).ravel().astype(float)
    labels = a.obs[args.groupby].astype(str).to_numpy()
    present = set(labels)
    missing = [g for g in args.reference_groups + (args.test_groups or []) + (args.consensus_groups or [])
               + (args.control_groups or [])
               if g not in present]
    if missing:
        sys.exit(f"Not in {args.groupby}: {missing}. Labels present: {sorted(present)}")

    # Gene positions
    by_id, by_name = read_positions(args.gene_positions)
    id_col = next((c for c in ("gene_ids", "gene_id") if c in a.var), None)
    pos = []
    for k, g in enumerate(a.var_names):
        hit = by_id.get(str(a.var[id_col].iloc[k])) if id_col and by_id else None
        pos.append(hit or by_name.get(str(g)))
    chroms_all = [x[0] if x else None for x in pos]
    chroms = args.chromosomes or default_chromosomes([c for c in chroms_all if c])
    genes = pd.DataFrame({"var_i": range(a.n_vars), "gene": a.var_names.astype(str),
                          "chrom": chroms_all, "start": [x[1] if x else -1 for x in pos]})
    genes = genes[genes.chrom.isin(chroms)]
    genes["chrom_i"] = genes.chrom.map({c: i for i, c in enumerate(chroms)})
    genes = genes.sort_values(["chrom_i", "start"])
    print(f"Genes with a position on {len(chroms)} chromosomes: {len(genes)} of {a.n_vars} "
          f"(matched on {'gene ID' if id_col and by_id else 'gene name'})")
    if len(genes) < args.min_genes:
        sys.exit(f"Only {len(genes)} genes have positions (< --min-genes {args.min_genes}). Is the GTF from the same "
                 "species and reference as the data? Do the names match (gene IDs in var['gene_id'], or symbols)?")

    # Baseline and held-out halves of each reference group
    is_ref = np.isin(labels, args.reference_groups)
    baseline, held = np.zeros(a.n_obs, bool), np.zeros(a.n_obs, bool)
    for g in args.reference_groups:
        idx = rng.permutation(np.where(labels == g)[0])
        baseline[idx[: len(idx) // 2]] = True
        held[idx[len(idx) // 2:]] = True
    if held.sum() < 30:
        sys.exit(f"Only {int(held.sum())} held-out reference cells. Add more --reference-groups.")
    X = counts_all[:, genes.var_i.to_numpy()].tocsr()
    ref_cp = np.asarray(X[baseline].sum(axis=0)).ravel() / lib[baseline].sum() * 1e4
    use = ref_cp >= args.min_ref_cp
    genes = genes[use].reset_index(drop=True)
    X = X[:, np.where(use)[0]]
    chrom_arr = genes.chrom.to_numpy()
    bounds = [(int(np.where(chrom_arr == c)[0][0]), int(np.where(chrom_arr == c)[0][-1]) + 1)
              for c in chroms if (chrom_arr == c).any()]
    print(f"Baseline: {int(baseline.sum())} reference cells; held out: {int(held.sum())}; genes used: {len(genes)}")
    G = Genome(X, lib, chrom_arr, bounds, args.window, ref_cp[use], args.segment_genes)
    print(f"Chromosome pieces for the shift: {len(G.segments)} (about {args.segment_genes} genes each)")
    if len(G.segments) < 20:
        print(f"WARNING: only {len(G.segments)} chromosome pieces; the shift rests on few values. "
              "Lower --segment-genes or --min-ref-cp.")

    # Splits
    if args.split_col in a.obs and a.obs[args.split_col].nunique() >= 2:
        split = a.obs[args.split_col].astype(str).to_numpy()
    else:
        print(f"NOTE: '{args.split_col}' missing or has one value; using a random two-way split of cells.")
        split = np.where(rng.random(a.n_obs) < 0.5, "half1", "half2")

    # Group tests
    controls = args.control_groups or []
    tests = args.test_groups or sorted(present - set(args.reference_groups))
    tests = tests + [g for g in controls if g not in tests]
    held_idx = np.where(held)[0]
    held_tot = lib[held].sum()
    null_cache = {}

    def null_shifts(target):
        key = round(float(target), -2)
        if key not in null_cache:
            res = []
            for _ in range(args.n_null):
                m = np.zeros(a.n_obs, bool)
                m[pool_to_depth(held_idx, lib, target, rng)] = True
                res.append(G.shift(m))
            null_cache[key] = np.array(res)
        return null_cache[key]

    rows, profs = [], {}
    for g in tests:
        m = labels == g
        n = int(m.sum())
        row = {"group": g, "role": "control" if g in controls else "test", "cells": n,
               "median_counts": float(np.median(lib[m])) if n else 0.0}
        if n < args.min_cells:
            rows.append({**row, "call": "too few cells"})
            continue
        profs[g] = G.profile(m)
        total = lib[m].sum()
        target = min(total, 0.5 * held_tot)
        if target < total:  # the null cannot reach this depth: test subsamples of the group
            sub = []
            for _ in range(20):
                mm = np.zeros(a.n_obs, bool)
                mm[pool_to_depth(np.where(m)[0], lib, target, rng)] = True
                sub.append(G.shift(mm))
            shift_t = float(np.median(sub))
        else:
            shift_t = G.shift(m)
        nul = null_shifts(target)
        shift_full = G.shift(m)
        noise = float(np.median(nul)) * np.sqrt(target / total)   # noise falls with depth
        signal = float(np.sqrt(max(shift_full ** 2 - noise ** 2, 0.0)))
        per = {s: G.profile(m & (split == s)) for s in np.unique(split) if (m & (split == s)).sum() >= args.min_cells_split}
        names = list(per)
        pairs = [corr(per[x], per[y]) for i, x in enumerate(names) for y in names[i + 1:]]
        split_r = float(np.nanmean(pairs)) if pairs else np.nan
        rows.append({**row, "pooled_counts": int(total), "shift": round(shift_full, 3), "noise": round(noise, 3),
                     "signal": round(signal, 3), "shift_p": round(float((np.sum(nul >= shift_t) + 1) / (len(nul) + 1)), 4),
                     "null_p95": round(float(np.percentile(nul, 95)), 3), "splits_tested": len(names),
                     "split_r": None if np.isnan(split_r) else round(split_r, 2)})
    summary = pd.DataFrame(rows)
    ctl = summary[(summary.role == "control") & summary.signal.notna()] if "signal" in summary else summary.iloc[0:0]
    ctl_max = float(ctl.signal.max()) if len(ctl) else np.nan
    if controls and not len(ctl):
        print("WARNING: no control group has enough cells; CNV-like calls are not possible.")

    def call(r):
        if r.get("call") == "too few cells":
            return "too few cells"
        if r.shift_p > 0.05:
            return "no signal"
        if r.role == "control":
            return "control"
        if np.isnan(ctl_max):
            return "above noise (no control groups)"
        # compare with the larger of the control signal and this group's own noise ceiling,
        # so a control that is barely above noise cannot make a tiny shift look large
        fold = r.signal / max(ctl_max, r.null_p95)
        if fold < args.min_fold:
            return "like control lineages"
        if pd.notna(r.split_r) and r.split_r < args.min_split_r:
            return "inconsistent between splits"
        return "CNV-like"

    if "shift_p" in summary:
        summary["fold_over_controls"] = ((summary.signal / np.maximum(ctl_max, summary.null_p95)).round(2)
                                         if not np.isnan(ctl_max) else np.nan)
        summary["call"] = summary.apply(call, axis=1)
    summary.to_csv(out_dir / "cnv_group_summary.csv", index=False)
    pd.set_option("display.width", 250, "display.max_columns", 30)
    print("\nGroups (shift: spread of chromosome-piece medians; noise from held-out reference pools at the same depth; "
          f"largest control signal {ctl_max:.3f}):")
    print(summary.to_string(index=False))
    if not controls:
        print("NOTE: no --control-groups. Normal cell types outside the reference are also 'above noise', so this "
              "run cannot tell copy number from a lineage's own expression. Add normal non-reference cell types.")
    profs["Held-out reference"] = G.profile(held)

    prof_tab = pd.DataFrame(profs)
    prof_tab.insert(0, "start", genes.start.to_numpy())
    prof_tab.insert(0, "chrom", chrom_arr)
    prof_tab.insert(0, "gene", genes.gene.to_numpy())
    prof_tab.to_csv(out_dir / "cnv_group_profiles.csv", index=False)
    chrom_med = pd.DataFrame({g: [np.median(G.log_ratio(labels == g)[s:e]) for s, e in bounds]
                              for g in profs if g != "Held-out reference"} | {"Held-out reference":
                              [np.median(G.log_ratio(held)[s:e]) for s, e in bounds]},
                             index=[chrom_arr[s] for s, _ in bounds])
    chrom_med = (chrom_med - chrom_med.median()).round(3)
    chrom_med.index.name = "chrom"
    chrom_med.to_csv(out_dir / "cnv_chromosome_medians.csv")

    # Cell scores against a leave-one-split-out consensus
    cons_groups = args.consensus_groups or summary.loc[summary["call"] == "CNV-like", "group"].tolist()
    score = np.full(a.n_obs, np.nan)
    score_r = np.full(a.n_obs, np.nan)
    if not cons_groups:
        print("\nNo group called CNV-like and no --consensus-groups given: cell scores skipped.")
    else:
        print(f"\nCell scores against the consensus of: {', '.join(cons_groups)} (each split scored against the others)")
        # Everything on the scale of single-cell profiles: the baseline, each control lineage and the
        # consensus are mean per-cell profiles. The consensus is kept per split, so each split is
        # scored against the others only.
        ok = ~np.isnan(G.cell_profiles(np.where(baseline)[0][:1])[0])

        def sum_profiles(idx, by=None):
            sums, ns = {}, {}
            for k in range(0, len(idx), 2000):
                c = idx[k:k + 2000]
                P = G.cell_profiles(c)[:, ok]
                keys = by[c] if by is not None else np.zeros(len(c), int)
                for key in np.unique(keys):
                    r = keys == key
                    sums[key] = sums.get(key, 0) + P[r].sum(axis=0)
                    ns[key] = ns.get(key, 0) + int(r.sum())
            return sums, ns

        bs, bn = sum_profiles(np.where(baseline)[0])
        base_mean = bs[0] / bn[0]
        sums, ns = sum_profiles(np.where(np.isin(labels, cons_groups))[0], split)
        total, n_total = sum(sums.values()), sum(ns.values())
        # directions shared with normal lineages outside the reference: the cell score ignores them,
        # so a control cell type scores about 0 however much its own expression differs
        ctl_vecs = []
        for g in controls:
            gi = np.where(labels == g)[0]
            if len(gi) >= args.min_cells:
                cs, cn = sum_profiles(gi)
                w = cs[0] / cn[0] - base_mean
                ctl_vecs.append(w - w.mean())
        Q = np.linalg.qr(np.vstack(ctl_vecs).T)[0] if ctl_vecs else None
        spec_share = []
        for s in np.unique(split):
            n_other = n_total - ns.get(s, 0)
            if n_other < args.min_cells:
                print(f"  {s}: fewer than {args.min_cells} consensus cells in the other splits; not scored")
                continue
            cons = (total - sums.get(s, 0)) / n_other - base_mean
            v = cons - cons.mean()
            v_spec = v - Q @ (Q.T @ v) if Q is not None else v
            spec_share.append(float(v_spec @ v_spec / (v @ v)))
            idx = np.where(split == s)[0]
            for k in range(0, len(idx), 2000):
                c = idx[k:k + 2000]
                M = G.cell_profiles(c)[:, ok] - base_mean
                M = M - M.mean(axis=1, keepdims=True)
                dot = M @ v
                den = np.sqrt((M ** 2).sum(axis=1) * (v @ v))
                score_r[c] = np.where(den > 0, dot / np.where(den > 0, den, 1), np.nan)
                score[c] = (M @ v_spec) / (v_spec @ v_spec)   # share of the consensus profile
        if Q is not None and spec_share:
            print(f"  {np.mean(spec_share):.0%} of the consensus profile is not shared with the control groups; "
                  "cnv_score uses that part only")
    a.obs["cnv_score"] = score
    a.obs["cnv_corr"] = score_r
    if np.isfinite(score[held]).any():
        cut = float(np.nanpercentile(score[held], 95))
        a.obs["cnv_high"] = score > cut
        by = pd.DataFrame({"group": labels, "score": score, "corr": score_r, "counts": lib, "high": score > cut})
        by.loc[held, "group"] = "Held-out reference"
        by.loc[baseline, "group"] = "Baseline reference"
        cell_tab = (by.groupby("group").agg(cells=("score", "size"), median_score=("score", "median"),
                                             median_corr=("corr", "median"), share_high=("high", "mean"),
                                             median_counts=("counts", "median"))
                    .round(3).sort_values("median_score", ascending=False))
        cell_tab.to_csv(out_dir / "cnv_cell_scores_by_group.csv")
        rho = by.loc[held, ["score", "counts"]].corr(method="spearman").iloc[0, 1]
        print(f"cnv_high cutoff (95th percentile of held-out reference cells): {cut:.3f}")
        print(cell_tab.to_string())
        print(f"Score vs depth in held-out cells, Spearman {rho:.2f} (near 0 is good)")
    else:
        cut, cell_tab = None, None
    a.uns["cnv"] = {"reference_groups": list(args.reference_groups), "consensus_groups": list(cons_groups),
                    "window": args.window, "cutoff": np.nan if cut is None else cut, "gene_positions": str(args.gene_positions)}
    a.write_h5ad(args.output)
    print(f"\nWrote {args.output} (obs: cnv_score, cnv_corr{', cnv_high' if cut is not None else ''})")

    # Figure
    figstyle.apply_style()
    order = [g for g in tests if g in profs] + ["Held-out reference"]
    H = np.vstack([profs[k] for k in order])
    two = cell_tab is not None
    fig, axes = plt.subplots(2 if two else 1, 1, squeeze=False,
                             figsize=(figstyle.DOUBLE * figstyle.MM, (40 + 3.2 * len(order) + (45 if two else 0)) * figstyle.MM))
    ax = axes[0, 0]
    lim = max(0.2, float(np.nanpercentile(np.abs(H), 99)))
    im = ax.imshow(np.nan_to_num(H), aspect="auto", cmap="RdBu_r", vmin=-lim, vmax=lim, interpolation="nearest",
                   rasterized=True)
    ax.set_yticks(range(len(order)), order)
    for s, _ in bounds[1:]:
        ax.axvline(s - 0.5, color="k", lw=0.25)
    names = [re.sub(r"^chr", "", chrom_arr[s], flags=re.I) for s, _ in bounds]
    if len(names) > 25:  # many small chromosomes (dog): label every other one
        names = [x if k % 2 == 0 or x.upper() == "X" else "" for k, x in enumerate(names)]
    ax.set_xticks([(s + e) / 2 for s, e in bounds], names, fontsize=5)
    ax.tick_params(axis="x", length=0)
    ax.set_xlabel("Chromosome")
    cb = fig.colorbar(im, ax=ax, fraction=0.015, pad=0.01)
    cb.set_label("Inferred log2 ratio")
    cb.outline.set_linewidth(0.4)
    figstyle.panel_letter(ax, "a", dx=-0.2)
    if two:
        ax = axes[1, 0]
        box = cell_tab.index.tolist()
        ax.boxplot([by.loc[by.group == g, "score"].dropna() for g in box], vert=False, showfliers=False, widths=0.6,
                   medianprops={"color": "k", "lw": 0.6}, boxprops={"lw": 0.4}, whiskerprops={"lw": 0.4},
                   capprops={"lw": 0.4})
        ax.set_yticks(range(1, len(box) + 1), box, fontsize=5)
        ax.invert_yaxis()
        ax.axvline(cut, color="#D55E00", lw=0.5, ls="--")
        ax.set_xlabel("Share of consensus profile per cell")
        ax.spines[["top", "right"]].set_visible(False)
        figstyle.panel_letter(ax, "b", dx=-0.2)
    fig.tight_layout()
    legend = (f"a, Expression-inferred copy-number profiles of pooled cells ({args.window}-gene running mean), relative to "
              "a baseline of half the reference cells; the other half is the held-out reference. ")
    if two:
        legend += (f"b, Each cell's profile projected onto a consensus of {', '.join(cons_groups)} cells from the other "
                   f"values of {args.split_col}. Boxes: quartiles; whiskers: 1.5 IQR; dashed line: 95th percentile of "
                   "held-out reference cells. ")
    legend += "Inferred from RNA, not measured from DNA."
    figstyle.save_figure(fig, out_dir / "Fig_cnv", legend=legend,
                         source_data=pd.DataFrame(H, index=order, columns=genes.gene))


if __name__ == "__main__":
    main()
