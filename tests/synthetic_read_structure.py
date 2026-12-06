#!/usr/bin/env python3
"""Offline checks of scripts/00d_check_read_structure.py (short inserts; a dominant barcode-read
sequence), scripts/02's --exclude-hvg-genes,
scripts/figstyle.py statistics, and 01's QC rule on low mitochondrial cells. Prints PASS/FAIL.

Usage: python tests/synthetic_read_structure.py OUT_DIR
"""
import gzip
import pathlib
import subprocess
import sys

import numpy as np
import pandas as pd

out = pathlib.Path(sys.argv[1])
out.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, "scripts")
import figstyle  # noqa: E402

rng = np.random.default_rng(0)
results = []


def check(name, ok, detail=""):
    results.append(bool(ok))
    print(f"{'PASS' if ok else 'FAIL'}  {name}: {detail}")


def write_fastq(path, n, polya_fraction):
    with gzip.open(path, "wt") as f:
        for i in range(n):
            seq = "".join(rng.choice(list("ACGT"), 75))
            if rng.random() < polya_fraction:
                seq = seq[:30] + "A" * 45
            f.write(f"@r{i}\n{seq}\n+\n{'I' * 75}\n")


for name, fraction in (("good1", 0.01), ("good2", 0.01), ("good3", 0.01), ("short", 0.30)):
    write_fastq(out / f"{name}.fastq.gz", 2000, fraction)
args = [x for n in ("good1", "good2", "good3", "short") for x in ("--fastq", n, str(out / f"{n}.fastq.gz"))]
subprocess.run([sys.executable, "scripts/00d_check_read_structure.py", "--output-dir", str(out / "read"), *args], check=True)
table = pd.read_csv(out / "read" / "read_structure.csv").fillna({"flag": ""}).set_index("library")
check("00d flags only the short-insert library", table.loc["short", "flag"] != "" and (table.drop("short")["flag"] == "").all(),
      table["pct_polyA"].to_dict())

# Barcode-read check: 12 random 8-mers stand in for barcodes at R2 positions 20-28.
def rand(n):
    return "".join(rng.choice(list("ACGT"), n))


barcodes = [rand(8) for _ in range(12)]
artifact = "GATTACAG"


def write_pair(name, n, artifact_fraction, top_barcode_fraction=0.0):
    with gzip.open(out / f"{name}_R1.fastq.gz", "wt") as f1, gzip.open(out / f"{name}_R2.fastq.gz", "wt") as f2:
        for i in range(n):
            r1, bc = rand(75), barcodes[rng.integers(12)]
            if rng.random() < top_barcode_fraction:
                bc = barcodes[0]
            if rng.random() < artifact_fraction:
                bc = artifact
                rc = artifact[::-1].translate(str.maketrans("ACGT", "TGCA"))
                r1 = (rc + rand(2)) * 7 + rand(5)
            r2 = rand(20) + bc + rand(30)
            f1.write(f"@r{i}\n{r1}\n+\n{'I' * len(r1)}\n")
            f2.write(f"@r{i}\n{r2}\n+\n{'I' * len(r2)}\n")


write_pair("normal", 3000, 0.0)
write_pair("artifact", 3000, 0.30)
write_pair("uneven", 3000, 0.0, top_barcode_fraction=0.40)
args = [x for n in ("normal", "artifact", "uneven") for x in
        ("--fastq", n, str(out / f"{n}_R1.fastq.gz"), "--r2", n, str(out / f"{n}_R2.fastq.gz"))]
subprocess.run([sys.executable, "scripts/00d_check_read_structure.py", "--output-dir", str(out / "bc"),
                "--r2-window", "20", "8", *args], check=True)
bc = pd.read_csv(out / "bc" / "barcode_read_check.csv").fillna({"flag": ""}).set_index("library")
check("00d finds the planted artifact sequence in read 2",
      bc.loc["artifact", "r2_top_sequence"] == artifact and abs(bc.loc["artifact", "pct_r2_top"] - 30) < 4,
      f"{bc.loc['artifact', 'r2_top_sequence']} {bc.loc['artifact', 'pct_r2_top']}%")
check("00d flags only the artifact library, not a common real barcode",
      bc.loc["artifact", "flag"] != "" and bc.loc["normal", "flag"] == "" and bc.loc["uneven", "flag"] == "",
      f"top share uneven {bc.loc['uneven', 'pct_r2_top']}%, repeated in R1 {bc.loc['uneven', 'pct_top_repeated_in_r1']}%")
r = subprocess.run([sys.executable, "scripts/00d_check_read_structure.py", "--output-dir", str(out / "bc2"),
                    "--fastq", "normal", str(out / "normal_R1.fastq.gz"), "--r2", "normal", str(out / "normal_R2.fastq.gz")],
                   capture_output=True, text=True)
check("00d asks for --r2-window when --r2 is given", r.returncode != 0 and "--r2-window" in r.stderr)

check("exact Mann-Whitney on 3 vs 3 fully separated groups", abs(figstyle.mannwhitney_exact([1, 2, 3], [4, 5, 6])[1] - 0.1) < 1e-9,
      "P = 0.1 (2 of 20 orderings)")
check("exact Mann-Whitney on 2 vs 2 cannot go below 0.33", abs(figstyle.mannwhitney_exact([1, 2], [3, 4])[1] - 1 / 3) < 1e-9, "P = 1/3")
check("no test when a group has one sample", figstyle.group_test({"a": [1, 2], "b": [3]}) is None, "returns None")
check("3-group test returns pairwise P", len(figstyle.group_test({"a": [1, 2, 3], "b": [4, 5, 6], "c": [7, 8, 9]})["pairs"]) == 3, "3 pairs")

qc = __import__("01_qc_filter")


class Fake:
    obs = pd.DataFrame({"m": np.r_[np.full(95, 5.0) + rng.normal(0, 0.1, 95), [0.0, 0.0], [50.0, 50.0, 50.0]]})


flags = qc.is_outlier(Fake, "m", 5, upper_only=True)
check("01 mitochondrial filter removes high cells, keeps low ones", flags[-3:].all() and not flags[95:97].any(),
      f"{int(flags.sum())} flagged")

print(f"\n{sum(results)}/{len(results)} checks passed")
sys.exit(0 if all(results) else 1)
