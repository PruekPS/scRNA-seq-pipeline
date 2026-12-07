#!/usr/bin/env python3
"""Checks of scripts/13b_tcr_specificity.py with planted TCR families. Run in the tcrdist environment
(envs/install_tcrdist.sh), e.g.  conda run -n scrna-tcrdist python tests/synthetic_tcr_specificity.py OUT_DIR

Sample S1 (positive): 30 expanded clones, 15 of them in three families of five that share TRBV and
TRAV and whose beta CDR3s differ at one position (one family uses Parse's TRAV14DV4 spelling), plus
150 random singletons. Sample S2 (negative): 30 random expanded clones, including two pairs of
dual-alpha siblings (same beta CDR3, different alpha), plus 150 random singletons. Some singletons
are naive cells and must not count. A small VDJdb-format file holds copies of one family.

Checks: S1 primary test significant, plain and within TRBV; S2 not significant and siblings not
counted as neighbours; TRAV14DV4 kept as TRAV14/DV4; naive singletons excluded; background
enrichment E > S in S1; alpha V agreement of neighbours far above random; the three families come
out as clusters; reference neighbours found for the planted family only; GLIPH2 input and figure
written; Parse's mouse gene spellings; with GLIPH2_RSCRIPT set, GLIPH2 (13c) groups the families; mouse genes work; clear errors for a missing column and an unknown sample.

Usage: python tests/synthetic_tcr_specificity.py OUT_DIR
"""
import json
import os
import pathlib
import subprocess
import sys

import numpy as np
import pandas as pd

REPO = pathlib.Path(__file__).resolve().parent.parent
SCRIPT = REPO / "scripts" / "13b_tcr_specificity.py"
AA = list("ACDEFGHIKLMNPQRSTVWY")
results = []

HUMAN = dict(trbv=["TRBV5-1", "TRBV6-5", "TRBV7-9", "TRBV9", "TRBV12-3", "TRBV19", "TRBV20-1", "TRBV27", "TRBV28",
                   "TRBV29-1", "TRBV2", "TRBV4-1"],
             trav=["TRAV12-2", "TRAV1-2", "TRAV8-6", "TRAV13-1", "TRAV17", "TRAV19", "TRAV20", "TRAV21", "TRAV26-1",
                   "TRAV38-2DV8"],
             trbj=["TRBJ2-7", "TRBJ2-1", "TRBJ1-1"], traj=["TRAJ33", "TRAJ42", "TRAJ20"])
MOUSE = dict(trbv=["TRBV1", "TRBV2", "TRBV3", "TRBV4", "TRBV5", "TRBV13-1_1", "TRBV13-2", "TRBV13-3", "TRBV19", "TRBV31_2"],
             trav=["TRAV6-5_1", "TRAV7-3", "TRAV9-1", "TRAV12-1_1", "TRAV14D-3-DV8", "TRAV16D-DV11", "TRAV21-DV12"],
             trbj=["TRBJ2-7", "TRBJ1-1", "TRBJ2-3"], traj=["TRAJ33", "TRAJ42", "TRAJ27"])


def check(name, ok, detail=""):
    results.append(bool(ok))
    print(f"{'PASS' if ok else 'FAIL'}  {name}: {detail}")


def rand_cdr3(rng, start, end, lo=5, hi=8):
    return start + "".join(rng.choice(AA, rng.integers(lo, hi + 1))) + end


def make_cells(rng, genes, families):
    rows, k = [], 0

    def clone(sample, n_cells, b, a, bv, av, ct="CD8 memory"):
        nonlocal k
        k += 1
        for _ in range(n_cells):
            rows.append(dict(cell_id=f"c{len(rows)}", sample=sample, group="P1", cell_type=ct, clone_id=f"clone{k}",
                             chain_pairing="single pair", TRA_v=av, TRA_j=rng.choice(genes["traj"]), TRA_cdr3=a,
                             TRB_v=bv, TRB_j=rng.choice(genes["trbj"]), TRB_cdr3=b))

    def rnd(sample, n_cells, ct="CD8 memory"):
        clone(sample, n_cells, rand_cdr3(rng, "CASS", "EQYF"), rand_cdr3(rng, "CAV", "KLIF"),
              rng.choice(genes["trbv"]), rng.choice(genes["trav"]), ct)

    for core, bv, av in families:                      # S1: three planted families of five expanded clones
        for pos in range(5):
            b = core[:7] + "AGSTW"[pos] + core[8:]   # one position, five residues
            clone("S1", int(rng.integers(2, 6)), b, rand_cdr3(rng, "CAV", "KLIF"), bv, av)
    for _ in range(15):
        rnd("S1", int(rng.integers(2, 6)))
    for i in range(150):
        rnd("S1", 1, "CD8 naive" if i < 20 else "CD8 memory")
    for _ in range(2):                                 # S2: dual-alpha siblings, both expanded
        b, bv = rand_cdr3(rng, "CASS", "EQYF"), rng.choice(genes["trbv"])
        for _ in range(2):
            clone("S2", 3, b, rand_cdr3(rng, "CAV", "KLIF"), bv, rng.choice(genes["trav"]))
    for _ in range(26):
        rnd("S2", int(rng.integers(2, 6)))
    for _ in range(150):
        rnd("S2", 1)
    return pd.DataFrame(rows)


def run(out, tag, table, *extra):
    o = out / tag
    r = subprocess.run([sys.executable, str(SCRIPT), "--cell-table", str(table), "--output-dir", str(o),
                        "--exclude-labels", "CD8 naive", "--n-perm", "999", "--olga-background", "20000", *extra],
                       capture_output=True, text=True, cwd=REPO / "scripts")
    return r, o


def main():
    out = pathlib.Path(sys.argv[1]).resolve()
    out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(11)
    fams = [("CASSLGQGAYEQYF", "TRBV12-3", "TRAV14DV4"), ("CASSPRDRNTEAFF", "TRBV6-5", "TRAV20"),
            ("CASSYSGGTDTQYF", "TRBV28", "TRAV17")]
    cells = make_cells(rng, HUMAN, fams)
    cells.to_csv(out / "tcr_cells.csv", index=False)
    fam1 = cells[cells.TRA_v == "TRAV14DV4"].drop_duplicates("clone_id")
    pd.DataFrame({"gene": "TRB", "cdr3": list(fam1.TRB_cdr3[:3]) + ["CASSQETQYF"],
                  "species": "HomoSapiens", "v.segm": ["TRBV12-3*01"] * 3 + ["TRBV27*01"], "j.segm": "TRBJ2-7*01",
                  "antigen.epitope": ["PLANTED1"] * 3 + ["OTHER"], "antigen.species": ["Synthetic"] * 3 + ["Other"],
                  "mhc.class": "MHCI"}).to_csv(out / "reference.tsv", sep="\t", index=False)

    r, o = run(out, "pos", out / "tcr_cells.csv", "--focal-samples", "S1", "--reference-db", str(out / "reference.tsv"))
    if r.returncode != 0:
        check("step runs", False, r.stderr[-1500:])
        return
    cur = pd.read_csv(o / "convergence_radius_curve.csv")
    p1 = cur[cur.primary].iloc[0]
    check("S1: expanded clones converge (primary test, plain and within TRBV)",
          p1.frac_E_with_E_neighbour > 0.4 and p1.P_perm < 0.01 and p1.P_perm_within_TRBV < 0.01,
          f"E {p1.frac_E_with_E_neighbour:.2f}, null {p1.null_mean:.3f}, P {p1.P_perm:.4f}, within TRBV {p1.P_perm_within_TRBV:.4f}")
    cl = pd.read_csv(o / "clones.csv")
    s1 = cl[cl.set.isin(["E", "S"])]
    check("S1: 30 expanded and 130 singletons (20 naive singletons excluded)",
          (s1.set == "E").sum() == 30 and (s1.set == "S").sum() == 130,
          s1.set.value_counts().to_dict())
    dv = cl[cl.TRA_v == "TRAV14DV4"]
    check("Parse TRAV14DV4 mapped to TRAV14/DV4, no clone lost",
          len(dv) == 5 and dv.TRA_v_tcrdist.str.startswith("TRAV14/DV4").all() and "not usable" in r.stdout
          and "not usable (gene unknown to tcrdist3, missing chain or odd CDR3): 0" in r.stdout,
          f"{len(dv)} clones, {sorted(set(dv.TRA_v_tcrdist))}")
    bgs = pd.read_csv(o / "background_enrichment_summary.csv")
    b24 = bgs[bgs.primary_radius].iloc[0]
    check("background: family beta chains enriched, singletons not",
          b24.n_E_enriched >= 12 and b24.n_S_enriched <= 3 and b24.P_fisher < 1e-6,
          f"E {b24.n_E_enriched}/{b24.n_E}, S {b24.n_S_enriched}/{b24.n_S}, P {b24.P_fisher:.2g}")
    tv = pd.read_csv(o / "alpha_V_agreement.csv").set_index("pairs")
    allp = tv.iloc[0]
    check("alpha V agreement of beta neighbours far above random pairs",
          allp.frac_same_TRAV > 0.9 and allp.null_hi < 0.5 and allp.P < 0.01,
          f"{allp.frac_same_TRAV:.2f} vs {allp.null_mean:.2f} (n = {allp.n_pairs})")
    cls = pd.read_csv(o / "clusters_beta24.csv")
    big = cls[cls.cluster_size == 5]
    check("the three planted families are the clusters of five",
          big.cluster.nunique() == 3 and set(big.TRAV) == {"TRAV14DV4", "TRAV20", "TRAV17"} and (big.set == "E").all(),
          cls.groupby("cluster").size().value_counts().to_dict())
    ref = pd.read_csv(o / "reference_neighbours.csv")
    check("reference: planted-family beta chains hit PLANTED1, no other expanded clone does",
          len(ref) and set(ref.epitopes) == {"PLANTED1"} and set(ref.TRB_cdr3) <= set(fam1.TRB_cdr3),
          ref.groupby("epitopes").size().to_dict() if len(ref) else "no hits")
    gi = pd.read_csv(o / "gliph2_input.csv")
    info = json.loads((o / "run_info.json").read_text())
    check("GLIPH2 input, figure and run info written",
          {"CDR3b", "TRBV", "CDR3a", "patient", "counts"} <= set(gi.columns) and (gi.counts == 1).all()
          and (o / "Fig_tcr_specificity.pdf").exists() and info["n_E"] == 30)

    rs = os.environ.get("GLIPH2_RSCRIPT")             # optional: Rscript of the scrna-gliph2 environment
    if rs:
        g = subprocess.run([rs, str(REPO / "scripts" / "13c_gliph2.R"), "--input", str(o / "gliph2_input.csv"),
                            "--output-dir", str(o / "gliph2"), "--cores", "2"], capture_output=True, text=True)
        ok = g.returncode == 0 and (o / "gliph2" / "gliph2_summary.csv").exists()
        gs = pd.read_csv(o / "gliph2" / "gliph2_summary.csv").iloc[0] if ok else None
        mem = pd.read_csv(o / "gliph2" / "gliph2_group_members.csv") if ok else None
        fam_cdr3 = set(big.TRB_cdr3)                    # the 15 planted family members
        check("13c GLIPH2: planted families grouped, expanded > singletons",
              ok and gs.frac_E > gs.frac_S and len(fam_cdr3 & set(mem.CDR3b)) >= 10,
              f"E {gs.E_in_group}/{gs.n_E} vs S {gs.S_in_group}/{gs.n_S}; family CDR3b in groups "
              f"{len(fam_cdr3 & set(mem.CDR3b))}/{len(fam_cdr3)}" if ok else (g.stderr[-800:] + g.stdout[-400:]))

    r, o = run(out, "neg", out / "tcr_cells.csv", "--focal-samples", "S2")
    if r.returncode != 0:
        check("negative run", False, r.stderr[-800:])
        return
    cur = pd.read_csv(o / "convergence_radius_curve.csv")
    p2 = cur[cur.primary].iloc[0]
    sib = cur[(cur.chain == "beta") & (cur.radius == 6)].iloc[0]
    check("S2: random expansion not significant; dual-alpha siblings not counted as neighbours",
          p2.P_perm > 0.05 and sib.frac_E_with_E_neighbour == 0 and json.loads((o / "run_info.json").read_text())["sibling_pairs"] >= 2,
          f"E {p2.frac_E_with_E_neighbour:.2f}, P {p2.P_perm:.3f}, beta<=6 fraction {sib.frac_E_with_E_neighbour:.2f}")

    mc = make_cells(np.random.default_rng(3), MOUSE, [("CASSLGQGAYEQYF", "TRBV13-2", "TRAV21-DV12"),
                                                     ("CASSPRDRNTEAFF", "TRBV19", "TRAV6-5"),
                                                     ("CASSYSGGTDTQYF", "TRBV29", "TRAV9-1")])
    mc.to_csv(out / "tcr_cells_mouse.csv", index=False)
    r, o = run(out, "mouse", out / "tcr_cells_mouse.csv", "--organism", "mouse", "--focal-samples", "S1",
               "--olga-background", "5000")
    ok = r.returncode == 0
    p3 = pd.read_csv(o / "convergence_radius_curve.csv").query("primary").iloc[0] if ok else None
    check("mouse genes in Parse's spelling (TRAV21-DV12, TRAV12-1_1, TRBV31_2) and the mouse OLGA model work",
          ok and p3.P_perm < 0.01 and "not usable (gene unknown to tcrdist3, missing chain or odd CDR3): 0" in r.stdout,
          f"P {p3.P_perm:.4f}" if ok else r.stderr[-600:])

    cells.drop(columns=["TRB_cdr3"]).to_csv(out / "bad.csv", index=False)
    r, _ = run(out, "bad", out / "bad.csv")
    check("missing column stops with the columns needed", r.returncode != 0 and "TRB_cdr3" in r.stderr, r.stderr.strip()[-200:])
    r, _ = run(out, "badsample", out / "tcr_cells.csv", "--focal-samples", "S9")
    check("unknown sample stops with the samples present", r.returncode != 0 and "S9" in r.stderr and "S1" in r.stderr,
          r.stderr.strip()[-200:])


if __name__ == "__main__":
    main()
    print(f"\n{sum(results)}/{len(results)} checks passed")
    sys.exit(0 if results and all(results) else 1)
