#!/usr/bin/env python3
"""Offline checks of scripts/18_wt_cdr3.py on planted files. TRUST4 itself is not run. Prints PASS/FAIL.

Usage: python tests/synthetic_wt_cdr3.py OUT_DIR
"""
import gzip
import pathlib
import subprocess
import sys

import pandas as pd

out = pathlib.Path(sys.argv[1])
out.mkdir(parents=True, exist_ok=True)
SCRIPT = "scripts/18_wt_cdr3.py"
results = []


def check(name, ok, detail=""):
    results.append(bool(ok))
    print(f"{'PASS' if ok else 'FAIL'}  {name}: {detail}")


def run(*args, expect_ok=True):
    done = subprocess.run([sys.executable, SCRIPT, *map(str, args)], capture_output=True, text=True)
    if expect_ok and done.returncode:
        sys.exit(f"{args[0]} failed:\n{done.stdout}\n{done.stderr}")
    return done


# Well 1 has an R and a T bc1; AAAAAAAA and AAAAAAAT differ by one base in different wells of round 3.
barcode_data = out / "barcode_data.csv"
barcode_data.write_text("""# barcode data; Kit WT; Chemistry v4
bci,sequence,uid,well,plate,stype,wind,bc_round
1,CATCATCC,u1,A1,1,R,1,1
2,GGGGCCCC,u2,A1,1,T,1,1
3,TTTTGGGG,u3,A2,1,R,2,1
1,ACGTACGT,u4,A1,1,L,1,2
2,TGCATGCA,u5,A2,1,L,2,2
1,CCCCAAAA,u6,A1,1,L,1,3
2,CCCCAAAT,u7,A2,1,L,2,3
3,GATTACAG,u8,A3,1,L,3,3
""")
R, T, WELL2 = "CATCATCC", "GGGGCCCC", "TTTTGGGG"
B2, B3 = "ACGTACGT", "GATTACAG"
barcodes = {
    "r_primed": R + B2 + B3,
    "t_primed": T + B2 + B3,
    "one_mismatch": "CATCATCA" + B2 + B3,
    "other_well": WELL2 + B2 + B3,
    "ambiguous_bc3": R + B2 + "CCCCAAAG",  # one base from two different wells
    "no_match": "AAAAAAAA" + B2 + B3,
}
prefix = out / "all"
with open(f"{prefix}_toassemble.fq", "w") as fq, open(f"{prefix}_toassemble_bc.fa", "w") as bc, \
        open(f"{prefix}_toassemble_umi.fa", "w") as umi:
    for i, (name, seq) in enumerate(barcodes.items()):
        fq.write(f"@{name} x\nACGTACGTAC\n+\nIIIIIIIIII\n")
        bc.write(f">{name}\n{seq}\n")
        umi.write(f">{name}\nAAAAAAAAA{i}\n".replace(str(i), "ACGTAC"[i]))

run("decode", "--input-prefix", prefix, "--output-prefix", out / "dec" / "all", "--barcode-data", barcode_data)
decoded = {}
lines = open(out / "dec" / "all_toassemble_bc.fa").read().split()
for name, seq in zip(lines[::2], lines[1::2]):
    decoded[name[1:]] = seq
check("both primers of a well become one cell", decoded["r_primed"] == decoded["t_primed"], decoded["r_primed"])
check("a unique one-base error is corrected", decoded["one_mismatch"] == decoded["r_primed"])
check("a different well stays a different cell", decoded["other_well"] != decoded["r_primed"])
check("an error that fits two wells is dropped", "ambiguous_bc3" not in decoded)
check("an unknown barcode is dropped", "no_match" not in decoded)
n_fq = sum(1 for _ in open(out / "dec" / "all_toassemble.fq")) / 4
check("fastq, barcode and UMI files stay in step", n_fq == len(decoded) == 4, f"{n_fq:.0f} reads")

with open(f"{prefix}_toassemble.fq", "w") as fq, open(f"{prefix}_toassemble_bc.fa", "w") as bc, \
        open(f"{prefix}_toassemble_umi.fa", "w") as umi:
    for i in range(4000):
        fq.write(f"@read{i}\nACGT\n+\nIIII\n")
        bc.write(f">read{i}\n{R + B2 + B3}\n")
        umi.write(f">read{i}\nAAAAAAAAAA\n")
kept = {}
for fraction in (0.5, 0.25):
    run("decode", "--input-prefix", prefix, "--output-prefix", out / f"f{fraction}" / "all",
        "--barcode-data", barcode_data, "--fraction", fraction)
    kept[fraction] = set(open(out / f"f{fraction}" / "all_toassemble_bc.fa").read().split()[::2])
check("thinning keeps about the asked share", 900 < len(kept[0.25]) < 1100 and 1850 < len(kept[0.5]) < 2150,
      f"{len(kept[0.5])}, {len(kept[0.25])} of 4000")
check("a smaller share is inside a larger one", kept[0.25] <= kept[0.5])

# lenient barcodes: two errors are corrected only on request, and only if one well is closest
with open(f"{prefix}_toassemble.fq", "w") as fq, open(f"{prefix}_toassemble_bc.fa", "w") as bc, \
        open(f"{prefix}_toassemble_umi.fa", "w") as umi:
    for name, seq in {"exact": R + B2 + B3, "two_errors": "CATCATAA" + B2 + B3}.items():
        fq.write(f"@{name}\nACGT\n+\nIIII\n")
        bc.write(f">{name}\n{seq}\n")
        umi.write(f">{name}\nAAAAAAAAAA\n")
for setting, wanted in ((1, {"exact"}), (2, {"exact", "two_errors"})):
    run("decode", "--input-prefix", prefix, "--output-prefix", out / f"mm{setting}" / "all",
        "--barcode-data", barcode_data, "--max-mismatch", setting)
    names = {n[1:] for n in open(out / f"mm{setting}" / "all_toassemble_bc.fa").read().split()[::2]}
    check(f"--max-mismatch {setting} keeps the right reads", names == wanted, str(sorted(names)))

# broken pairing must stop the run rather than give cells the wrong reads
broken = out / "broken"
for suffix in ("_toassemble.fq", "_toassemble_bc.fa", "_toassemble_umi.fa"):
    pathlib.Path(f"{broken}{suffix}").write_text(pathlib.Path(f"{prefix}{suffix}").read_text())
pathlib.Path(f"{broken}_toassemble_umi.fa").write_text(">other\nAAAAAAAAAA\n")
done = run("decode", "--input-prefix", broken, "--output-prefix", out / "b" / "all", "--barcode-data", barcode_data,
           expect_ok=False)
check("files out of step stop the run", done.returncode != 0 and "differs" in done.stderr)

# Scoring. Canonical names: well 1 = sorted-first bc1 CATCATCC; cells 01_01_03 and 02_01_03; bc3 GATTACAG = well 3.
c1, c2, c3 = R + B2 + B3, WELL2 + B2 + B3, R + "TGCATGCA" + B3
n1, n2, n3 = "01_01_03", "02_01_03", "01_02_03"
pd.DataFrame({"bc_wells": [n1, n2, n3, "01_01_01"]}).to_csv(out / "cells.csv", index=False)
pd.DataFrame({"cell": [n1, n2, n3, "01_01_01"], "type": ["CD8 T", "CD4 T", "Monocyte", "B cell"]}).to_csv(
    out / "lineage.csv", index=False)
truth = pd.DataFrame([
    (n1, "TRB", "T", "TGTAAA", "CK"), (n1, "TRA", "T", "TGTCCC", "CP"),
    (n2, "TRB", "T", "TGTAAA", "CK"), (n2, "TRA", "T", "TGTGGG", "CG"),
    ("09_09_09", "TRB", "T", "TGTTTT", "CF"),  # not a WT cell, so ignored
], columns=["cell_id", "locus", "productive", "junction", "junction_aa"])
with gzip.open(out / "truth.tsv.gz", "wt") as fh:
    truth.to_csv(fh, sep="\t", index=False)
calls = pd.DataFrame([
    (c1, "TRB", "T", "TGTAAA", "CK", 3, "s1"),      # right, both nt and aa
    (c1, "TRA", "T", "TGTCCA", "CP", 1, "s2"),      # same aa, other nt
    (c2, "TRA", "T", "TGTAAG", "CK", 1, "s3"),      # wrong for this cell
    (c3, "TRB", "T", "TGTCAT", "CH", 1, "s4"),      # monocyte: no truth, non-T call
    (c2, "TRB", "F", "TGTAAA", "CK", 9, "s5"),      # not productive, ignored
    (c1, "IGH", "T", "TGTAAA", "CK", 9, "s6"),      # not TCR, ignored
], columns=["cell_id", "locus", "productive", "junction", "junction_aa", "consensus_count", "sequence_id"])
calls.to_csv(out / "calls.tsv", sep="\t", index=False)
run("score", "--library", "lib", "--truth-airr", out / "truth.tsv.gz", "--wt-cells", out / "cells.csv",
    "--barcode-data", barcode_data, "--total-reads", 8000, "--run", 1, out / "calls.tsv",
    "--lineage", out / "lineage.csv", "--output", out / "score.csv")
table = pd.read_csv(out / "score.csv")
one = table[table["min_reads"] == 1].iloc[0]
check("calls: 4 usable, 3 checkable", one["calls"] == 4 and one["calls_checkable"] == 3, f"{one['calls']}, {one['calls_checkable']}")
check("precision counts nt and aa separately", one["calls_exact_nt"] == 1 and one["calls_exact_aa"] == 2,
      f"nt {one['calls_exact_nt']}, aa {one['calls_exact_aa']}")
check("recovery uses TCR-library cells in WT only", one["truth_cells"] == 2 and one["pct_any"] == 50.0, f"{one['pct_any']}%")
check("both chains found in the one cell", one["found_both"] == 1 and one["pct_both"] == 50.0)
check("depth is reads per WT cell", one["reads_per_cell"] == 2000)
check("clone size: the 2-cell clone was found", one["clones_2-4"] == 1 and one["clones_2-4_found_pct"] == 100.0)
check("calls in non-T cells are counted", one["non_t_cells_with_call"] == 1 and one["pct_non_t_with_call"] == 50.0)
two = table[table["min_reads"] == 2].iloc[0]
check("--min-reads filters weak calls", two["calls"] == 1 and two["calls_exact_nt"] == 1)

run("export", "--trust4-airr", out / "calls.tsv", "--barcode-data", barcode_data, "--output", out / "export.tsv")
exported = pd.read_csv(out / "export.tsv", sep="\t", dtype=str)
check("export uses split-pipe cell names", set(exported["cell_id"]) == {n1, n2, n3}, str(sorted(set(exported["cell_id"]))))
check("export has what step 12 needs", {"cell_id", "locus", "junction_aa", "cdr3", "read_count"} <= set(exported.columns))
check("export keeps productive TCR only", len(exported) == 4 and set(exported["locus"]) == {"TRA", "TRB"})
pd.DataFrame({"bc_wells": [n1, n2]}).to_csv(out / "two_cells.csv", index=False)
run("export", "--trust4-airr", out / "calls.tsv", "--barcode-data", barcode_data, "--wt-cells", out / "two_cells.csv",
    "--output", out / "export_cells.tsv")
kept_cells = set(pd.read_csv(out / "export_cells.tsv", sep="\t", dtype=str)["cell_id"])
check("export --wt-cells drops other barcodes", kept_cells == {n1, n2}, str(sorted(kept_cells)))

print(f"\n{sum(results)}/{len(results)} checks passed")
sys.exit(0 if all(results) else 1)
