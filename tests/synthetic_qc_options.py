#!/usr/bin/env python3
"""Offline checks of step 01's optional QC settings, against planted truth.

1. Doublet fallback: planted doublets get high doublet scores while Scrublet's automatic call
   flags nothing (the failure seen on a real run). --doublet-rate-fallback must flag them in the
   failing batch only; --doublet-threshold must apply one cut everywhere; default must not change.
2. --mt-exclude: a nuclear gene that shares the mitochondrial prefix (like dog MT-III) inflates
   pct_counts_mt unless excluded.
3. End to end: step 01 runs on a small synthetic matrix with real Scrublet plus both options,
   and stops with a clear error when the mito filter would remove every cell.
4. Step 04b's marker detection report: a label whose markers were never captured (as with short
   transcripts in nuclei or FFPE data) is reported; a detected label is not.

Usage: python tests/synthetic_qc_options.py OUT_DIR
"""
import importlib.util
import pathlib
import subprocess
import sys

import anndata as ad
import numpy as np
import pandas as pd

REPO = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO / "scripts"))
spec = importlib.util.spec_from_file_location("qc01", REPO / "scripts" / "01_qc_filter.py")
qc01 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(qc01)

results = []


def check(name, ok, detail=""):
    results.append(bool(ok))
    print(f"{'PASS' if ok else 'FAIL'}  {name}: {detail}")


def scored_obs(rng):
    """Two batches of 1,000 cells; 60 planted doublets in each, with high scores."""
    rows = []
    for b, auto_works in (("A", True), ("B", False)):
        truth = np.zeros(1000, bool)
        truth[rng.choice(1000, 60, replace=False)] = True
        score = np.where(truth, rng.uniform(0.35, 0.8, 1000), rng.uniform(0.0, 0.25, 1000))
        # batch A: Scrublet's own call worked; batch B: it called nothing
        called = truth.copy() if auto_works else np.zeros(1000, bool)
        rows.append(pd.DataFrame({"batch": b, "doublet_score": score, "predicted_doublet": called,
                                  "truth": truth}))
    obs = pd.concat(rows, ignore_index=True)
    obs.index = obs.index.astype(str)
    return ad.AnnData(np.zeros((len(obs), 1), np.float32), obs=obs)


def unit_checks(rng):
    a = qc01.apply_doublet_rules(scored_obs(rng), "batch")
    check("default keeps Scrublet's call", (a.obs["doublet_call"] == "auto").all() and
          a.obs.loc[a.obs.batch == "B", "predicted_doublet"].sum() == 0)

    a = qc01.apply_doublet_rules(scored_obs(rng), "batch", rate_fallback=0.06)
    b = a.obs[a.obs.batch == "B"]
    recall = (b.predicted_doublet & b.truth).sum() / b.truth.sum()
    check("fallback replaces the failed batch only",
          set(a.obs.loc[a.obs.batch == "A", "doublet_call"]) == {"auto"} and set(b.doublet_call) == {"fallback"},
          f"calls A={set(a.obs.loc[a.obs.batch == 'A', 'doublet_call'])} B={set(b.doublet_call)}")
    check("fallback finds the planted doublets", recall >= 0.95 and b.predicted_doublet.mean() <= 0.07,
          f"recall {recall:.0%}, flagged {b.predicted_doublet.mean():.1%}")
    a_auto = a.obs[a.obs.batch == "A"]
    check("working batch unchanged", (a_auto.predicted_doublet == a_auto.truth).all())

    a = qc01.apply_doublet_rules(scored_obs(rng), "batch", manual_threshold=0.3)
    check("manual threshold applies everywhere", (a.obs["doublet_call"] == "manual").all() and
          (a.obs.predicted_doublet == a.obs.truth).all(), f"{int(a.obs.predicted_doublet.sum())} flagged")


def small_matrix(rng, out: pathlib.Path) -> pathlib.Path:
    """1,200 cells, 3 types, 6% planted doublets; 13 mt genes plus a nuclear 'MT-III'."""
    n_genes, n = 600, 1200
    genes = [f"G{i}" for i in range(n_genes - 14)] + [f"MT-{g}" for g in
             ("ND1", "ND2", "CO1", "CO2", "ATP8", "ATP6", "CO3", "ND3", "ND4L", "ND4", "ND5", "ND6", "CYB")] + ["MT-III"]
    base = rng.lognormal(-0.5, 1.0, n_genes)
    types = rng.integers(0, 3, n)
    prog = np.ones((3, n_genes))
    for t in range(3):
        prog[t, rng.choice(n_genes - 14, 40, replace=False)] = 12
    rate = base * prog[types] * rng.lognormal(0, 0.3, (n, 1))
    rate[:, -14:-1] *= 0.3                    # real mt genes: a few % of counts
    rate[:, -1] = rate.sum(1) * 0.15          # MT-III: ~13% of counts, nuclear, must not count as mito
    X = rng.poisson(rate).astype(np.float32)
    dbl = rng.choice(n, int(0.06 * n), replace=False)
    partner = rng.choice(n, len(dbl))
    X[dbl] = X[dbl] + X[partner]
    obs = pd.DataFrame({"sample": np.where(np.arange(n) < n // 2, "s1", "s2")}, index=[f"c{i}" for i in range(n)])
    path = out / "raw.h5ad"
    ad.AnnData(X, obs=obs, var=pd.DataFrame(index=genes)).write_h5ad(path)
    return path


def end_to_end(rng, out: pathlib.Path):
    raw = small_matrix(rng, out)
    run = lambda tag, *extra: subprocess.run(
        [sys.executable, str(REPO / "scripts" / "01_qc_filter.py"), "--input", str(raw), "--output",
         str(out / f"{tag}.h5ad"), "--plot-dir", str(out / f"plots_{tag}"), "--mad", "5", *extra],
        capture_output=True, text=True)
    r = run("default")
    check("default run stops with a clear error when the mito filter removes every cell",
          r.returncode != 0 and "--mt-exclude" in r.stderr and "mt filter" in r.stderr, r.stderr.strip()[-200:])
    r2 = run("excl", "--mt-exclude", "MT-III", "--doublet-rate-fallback", "0.06")
    check("step 01 runs with --mt-exclude and --doublet-rate-fallback", r2.returncode == 0, r2.stderr[-300:])
    if r2.returncode:
        return
    check("mito genes are listed", "MT-III" in r.stdout and "Mitochondrial genes" in r.stdout)
    pct = {}
    for tag, excl in (("default", ()), ("excl", ("MT-III",))):
        m = qc01.compute_qc_metrics(ad.read_h5ad(raw), "MT-", excl)
        pct[tag] = float(m.obs.pct_counts_mt.median())
    check("MT-III inflates mito % unless excluded", pct["default"] > 10 and pct["excl"] < 6,
          f"median mito % {pct['default']:.1f} -> {pct['excl']:.1f}")
    e = ad.read_h5ad(out / "excl.h5ad")
    check("excluding MT-III keeps the cells", e.n_obs > 0.8 * 1200, f"{e.n_obs} of 1200 kept")
    check("doublet score plot written", (out / "plots_excl" / "doublet_scores.png").exists())
    check("doublet_call recorded", "doublet_call" in e.obs.columns, str(e.obs.get("doublet_call", pd.Series()).unique()))


def marker_report_check(rng):
    spec4 = importlib.util.spec_from_file_location("ann04b", REPO / "scripts" / "04b_better_annotation.py")
    ann = importlib.util.module_from_spec(spec4)
    spec4.loader.exec_module(ann)
    n = 600
    cl = np.repeat(["0", "1", "2"], 200)
    genes = ["CD3E", "CD3D", "NKG7", "PRF1", "GNLY", "LYZ", "CD14", "FCN1"]
    X = rng.poisson(0.05, (n, len(genes))).astype(np.float32)
    X[:, 2:5] = 0                                  # NK markers lost, as short transcripts are in FFPE nuclei
    X[cl == "0", 0:2] += rng.poisson(3, (200, 2))  # T markers detected in cluster 0
    X[cl == "1", 5:8] += rng.poisson(3, (200, 3))  # monocyte markers in cluster 1
    a = ad.AnnData(X, obs=pd.DataFrame({"leiden_r0.6": cl}, index=[f"c{i}" for i in range(n)]),
                   var=pd.DataFrame(index=genes))
    a.raw = a
    markers = {"T": ["CD3E", "CD3D"], "NK": ["NKG7", "PRF1", "GNLY"], "Mono": ["LYZ", "CD14", "FCN1", "VCAN"]}
    import contextlib, io
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        t = ann.marker_detection(a, "leiden_r0.6", markers, 0.02)
    warned = buf.getvalue()
    check("04b reports the label whose markers were never captured", "NK (3/3)" in warned and "T (" not in warned
          and "Mono (" not in warned, warned.splitlines()[0] if warned else "no warning")
    check("04b marks markers absent from the data", not t.set_index("gene").loc["VCAN", "in_data"])


if __name__ == "__main__":
    out = pathlib.Path(sys.argv[1])
    out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(3)
    unit_checks(rng)
    end_to_end(rng, out)
    marker_report_check(rng)
    print(f"\n{sum(results)}/{len(results)} checks passed")
    sys.exit(0 if all(results) else 1)
