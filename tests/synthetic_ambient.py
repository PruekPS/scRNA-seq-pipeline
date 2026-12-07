#!/usr/bin/env python3
"""Checks of scripts/01b_ambient_rna.py against planted ambient RNA. Needs R with SoupX and decontX.

Three samples with planted contamination fractions 2%, 10% and 25%. Four cell types each
have 30 marker genes that no other type expresses. Each sample's ambient profile is the
average of its own cells, and every cell's counts are (1 - rho) its own profile plus rho the
ambient profile. split-pipe-style DGE_unfiltered folders hold the cells plus near-empty
barcodes (10-90 counts) drawn from the ambient profile.

Checks: estimate-only changes nothing; decontX ranks the samples and lands near the planted
fraction; SoupX's auto mode either does too or records why it could not (it fails on some
samples, a known limit); SoupX with --soup-genes ranks all three correctly; --apply removes most
off-type marker counts and keeps on-type ones; near-empty barcodes from a sublibrary with no
cells in the input are left out (the junk gene they carry would distort SoupX); --apply soupx
refuses when a sample has no estimate; errors for a missing unfiltered folder and for sample
names that do not match.

Usage: python tests/synthetic_ambient.py OUT_DIR
"""
import pathlib
import subprocess
import sys

import anndata as ad
import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp

REPO = pathlib.Path(__file__).resolve().parent.parent
SCRIPT = REPO / "scripts" / "01b_ambient_rna.py"
RHO = {"s_low": 0.02, "s_mid": 0.10, "s_high": 0.25}
N_TYPES, N_MARK, N_GENES, N_CELLS, N_EMPTY = 4, 30, 800, 600, 3000
results = []


def check(name, ok, detail=""):
    results.append(bool(ok))
    print(f"{'PASS' if ok else 'FAIL'}  {name}: {detail}")


def make_data(out, rng):
    genes = [f"G{i}" for i in range(N_GENES)]
    base = rng.lognormal(-1, 1, N_GENES)
    base[: N_TYPES * N_MARK] = 0
    profiles = np.tile(base, (N_TYPES, 1))
    for t in range(N_TYPES):
        profiles[t, t * N_MARK:(t + 1) * N_MARK] = rng.lognormal(1.5, 0.5, N_MARK)
    profiles /= profiles.sum(1, keepdims=True)

    cells, unf_X, unf_meta = [], [], []
    for s, rho in RHO.items():
        types = rng.integers(0, N_TYPES, N_CELLS)
        size = rng.lognormal(np.log(2500), 0.3, N_CELLS)
        amb = profiles[types].mean(0)
        lam = size[:, None] * ((1 - rho) * profiles[types] + rho * amb)
        Xc = rng.poisson(lam)
        names = [f"{s}_c{i}__s1" for i in range(N_CELLS)]
        cells.append(ad.AnnData(sp.csr_matrix(Xc.astype(np.float32)),
                                obs=pd.DataFrame({"sample": s, "true_type": types.astype(str)}, index=names),
                                var=pd.DataFrame(index=genes)))
        n_e = rng.integers(10, 91, N_EMPTY)
        Xe = np.vstack([rng.multinomial(k, amb) for k in n_e])
        # a second sublibrary with no cells in the input, whose near-empty barcodes hold one
        # junk gene: it must be left out of the ambient profile
        Xj = np.zeros((N_EMPTY, N_GENES), dtype=Xe.dtype)
        Xj[:, -1] = rng.integers(10, 91, N_EMPTY)
        unf_X.append(np.vstack([Xc, Xe, Xj]))
        unf_meta.append(pd.DataFrame({"bc_wells": names + [f"{s}_e{i}__s1" for i in range(N_EMPTY)]
                                      + [f"{s}_j{i}__s2" for i in range(N_EMPTY)], "sample": s}))
    adata = ad.concat(cells)
    adata.write_h5ad(out / "01_filtered.h5ad")

    unf = out / "comb" / "all-sample" / "DGE_unfiltered"
    unf.mkdir(parents=True, exist_ok=True)
    scipy.io.mmwrite(unf / "count_matrix.mtx", sp.csr_matrix(np.vstack(unf_X)), field="integer")
    pd.DataFrame({"gene_id": [f"ENSG{i:05d}" for i in range(N_GENES)], "gene_name": genes, "genome": "toy"}) \
        .to_csv(unf / "all_genes.csv", index=False)
    pd.concat(unf_meta).to_csv(unf / "cell_metadata.csv", index=False)
    return adata, unf


def run(*extra):
    return subprocess.run([sys.executable, str(SCRIPT), *extra], capture_output=True, text=True,
                          cwd=REPO / "scripts")


def marker_split(adata, X):
    """Counts of each cell's own markers, and of other types' markers, in the high sample."""
    hi = (adata.obs["sample"] == "s_high").to_numpy()
    t = adata.obs["true_type"].astype(int).to_numpy()
    own = other = 0.0
    for k in range(N_TYPES):
        cols = slice(k * N_MARK, (k + 1) * N_MARK)
        own += X[hi & (t == k)][:, cols].sum()
        other += X[hi & (t != k)][:, cols].sum()
    return own, other


def near(v, samples):
    """Each sample's estimate near its planted fraction: within 2-fold, or under 6% for s_low."""
    return all((v[s] < 0.06) if s == "s_low" else (RHO[s] / 2 <= v[s] <= RHO[s] * 2) for s in samples)


def main():
    out = pathlib.Path(sys.argv[1]).resolve()
    out.mkdir(parents=True, exist_ok=True)
    adata, unf = make_data(out, np.random.default_rng(11))
    inp = str(out / "01_filtered.h5ad")
    base = ["--input", inp, "--unfiltered-dir", str(unf)]

    # 1. default: estimate only, SoupX auto mode + decontX
    r = run(*base, "--plot-dir", str(out / "est"))
    check("estimate-only run", r.returncode == 0, (r.stdout + r.stderr)[-400:])
    if r.returncode:
        print(r.stdout[-3000:], r.stderr[-3000:])
        return
    summ = pd.read_csv(out / "est" / "ambient_summary.csv", index_col=0)
    print(summ.drop(columns="soupx_note").round(3).to_string())
    check("estimate-only changes nothing", not list((out / "est").glob("*.h5ad")) and "counts unchanged" in r.stdout)
    check("near-empty barcodes from a sublibrary with no cells in --input are left out",
          "left out sublibraries with no cells in --input: s2" in r.stdout)
    v = summ["decontx_median"]
    check("decontX ranks samples by planted contamination", v["s_low"] < v["s_mid"] < v["s_high"], v.round(3).to_dict())
    check("decontX lands near the planted fraction", near(v, RHO), v.round(3).to_dict())
    ok = summ["soupx_rho"].notna()
    notes = summ["soupx_note"].fillna("")
    check("SoupX auto: each sample is estimated near its fraction, or has a reason",
          near(summ.loc[ok, "soupx_rho"], summ.index[ok]) and (notes[~ok].str.len() > 0).all() and
          (ok.all() or "NOTE: SoupX could not estimate" in r.stdout),
          {s: (round(summ.loc[s, "soupx_rho"], 3) if ok[s] else notes[s][:60]) for s in summ.index})
    per_cell = pd.read_csv(out / "est" / "ambient_per_cell.csv", index_col=0)
    check("per-cell decontX estimates written", per_cell["decontx_contamination"].notna().all())

    # 2. SoupX with genes that type 1-3 cells cannot express (type 0's markers)
    genes0 = [f"G{i}" for i in range(N_MARK)]
    r = run(*base, "--plot-dir", str(out / "genes"), "--methods", "soupx", "--soup-genes", *genes0)
    check("SoupX --soup-genes run", r.returncode == 0, r.stderr[-300:])
    if r.returncode == 0:
        v = pd.read_csv(out / "genes" / "ambient_summary.csv", index_col=0)["soupx_rho"]
        check("SoupX --soup-genes ranks samples and lands near the planted fraction",
              v.notna().all() and v["s_low"] < v["s_mid"] < v["s_high"] and near(v, RHO), v.round(3).to_dict())

    # 3. correct with each method
    own0, other0 = marker_split(adata, sp.csr_matrix(adata.X))
    for m, extra in (("decontx", []), ("soupx", ["--soup-genes", *genes0])):
        o = out / f"01b_{m}.h5ad"
        r = run(*base, "--plot-dir", str(out / f"apply_{m}"), "--methods", m, "--apply", m, "--output", str(o), *extra)
        check(f"--apply {m} runs", r.returncode == 0, r.stderr[-300:])
        if r.returncode:
            continue
        a = ad.read_h5ad(o)
        own, other = marker_split(a, sp.csr_matrix(a.X))
        check(f"{m} removes most off-type marker counts and keeps own markers",
              other < 0.4 * other0 and own > 0.85 * own0,
              f"off-type {other0:.0f} -> {other:.0f}; own {own0:.0f} -> {own:.0f}")
        Xa = sp.csr_matrix(a.X)
        check(f"{m}: whole counts, originals kept", np.allclose(Xa.data, np.round(Xa.data)) and
              "counts_uncorrected" in a.layers and
              abs(sp.csr_matrix(a.layers["counts_uncorrected"]).sum() - sp.csr_matrix(adata.X).sum()) < 1)

    # 4. errors
    o = out / "should_not_exist.h5ad"
    r = run(*base, "--plot-dir", str(out / "e0"), "--methods", "soupx", "--tfidf-min", "1000",
            "--apply", "soupx", "--output", str(o))
    check("--apply soupx refuses when SoupX could not estimate a sample",
          r.returncode != 0 and not o.exists() and "Not correcting" in r.stderr, r.stderr[-200:])
    r = run("--input", inp, "--plot-dir", str(out / "e1"), "--methods", "soupx")
    check("SoupX without an unfiltered folder stops with advice", r.returncode != 0 and "--methods decontx" in r.stderr)
    renamed = adata.copy()
    renamed.obs["sample"] = renamed.obs["sample"].astype(str).str.upper()
    renamed.write_h5ad(out / "renamed.h5ad")
    r = run("--input", str(out / "renamed.h5ad"), "--plot-dir", str(out / "e2"), "--unfiltered-dir", str(unf))
    check("sample names that do not match stop the run", r.returncode != 0 and "must match" in r.stderr + r.stdout)


if __name__ == "__main__":
    main()
    print(f"\n{sum(results)}/{len(results)} checks passed")
    sys.exit(0 if results and all(results) else 1)
