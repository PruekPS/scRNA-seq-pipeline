"""Step 0d (optional): look for short-insert libraries in the FASTQ files.

When a library contains many very short cDNA fragments, read 1 runs through the
short insert and on into the polyA tail, then the barcode region. Those stretches
can align spuriously, so a real library showed one fake highly-expressed gene per
barcode well, and clusters that were one sample + one sublibrary + one well. The
sequencing core's QC hinted at it: a much lower share of aligned reads for that one
library. This check compares libraries from a stream of their first reads.

It reports, per library, the share of read 1 with:
  - a polyA stretch (--polya-length, default 15 A),
  - the standard Illumina adapter (AGATCGGAAGAGC), and the median insert before it,
  - optionally your own sequence (--adapter), for example the reverse complement of a
    barcode linker from Parse's documentation (not distributed here).
A library is flagged if its polyA or --adapter share is at least --fold times the
median of the other libraries and above --min-percent.

Optional barcode-read check (--r2 and --r2-window): a library can be filled with
artifact read pairs that carry one fixed sequence where a cell barcode belongs, with
copies of it repeated in read 1 instead of cDNA (for example oligo concatemers in a
degraded or FFPE sample). The pipeline discards them, so they only cost depth, but
they explain a low valid-barcode rate. For each library this reports the most common
sequence in the read-2 window you give (START and LENGTH, 0-based, from the kit's
read structure), its share of reads, and how often read 1 of those pairs contains it
or its reverse complement at least twice. A real barcode is spread over many
sequences and does not repeat inside cDNA. Flagged if the top sequence is at least
--dominant-percent of reads and at least half of those pairs repeat it in read 1.

If one library is flagged, see "A library with short inserts" in docs/03-your-data.md
for the cutadapt rescue. Run this on a compute node: it reads compressed files.

Usage:
    python 00d_check_read_structure.py --output-dir read_check/ \
        --fastq lib1 fastq/lib1_R1.fastq.gz --fastq lib2 fastq/lib2_R1.fastq.gz \
        --fastq lib3 fastq/lib3_R1.fastq.gz

    # also check the barcode read (window positions from your kit's read structure)
    python 00d_check_read_structure.py --output-dir read_check/ \
        --fastq lib1 fastq/lib1_R1.fastq.gz --r2 lib1 fastq/lib1_R2.fastq.gz \
        --r2-window 50 8
"""
import argparse
import gzip
import pathlib
import sys

import numpy as np
import pandas as pd

ILLUMINA_ADAPTER = "AGATCGGAAGAGC"


def read_sequences(path: pathlib.Path, n_reads: int):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as handle:
        for i, line in enumerate(handle):
            if i // 4 >= n_reads:
                break
            if i % 4 == 1:
                yield line.strip()


def summarise(name: str, path: pathlib.Path, n_reads: int, polya: str, adapter: str | None) -> dict:
    total = with_polya = with_illumina = with_adapter = 0
    inserts = []
    for seq in read_sequences(path, n_reads):
        total += 1
        with_polya += polya in seq
        pos = seq.find(ILLUMINA_ADAPTER)
        with_illumina += pos >= 0
        inserts.append(pos if pos >= 0 else len(seq))
        if adapter:
            with_adapter += adapter in seq
    if total == 0:
        sys.exit(f"No reads found in {path}")
    row = {"library": name, "reads_checked": total, "pct_polyA": round(100 * with_polya / total, 2),
           "pct_illumina_adapter": round(100 * with_illumina / total, 2),
           "median_insert_before_adapter": int(np.median(inserts))}
    if adapter:
        row["pct_your_adapter"] = round(100 * with_adapter / total, 2)
    return row


def revcomp(seq: str) -> str:
    return seq[::-1].translate(str.maketrans("ACGTN", "TGCAN"))


def dominant_window(name: str, r1: pathlib.Path, r2: pathlib.Path, n_reads: int, start: int, length: int,
                    top: int = 3) -> dict:
    """Most common read-2 window sequence and how often read 1 of those pairs repeats it."""
    counts = {}
    pairs = []
    for s1, s2 in zip(read_sequences(r1, n_reads), read_sequences(r2, n_reads)):
        w = s2[start:start + length]
        if len(w) < length:
            continue
        counts[w] = counts.get(w, 0) + 1
        pairs.append((w, s1))
    total = len(pairs)
    if total == 0:
        sys.exit(f"No read 2 long enough for window {start}+{length} in {r2}")
    ranked = sorted(counts.items(), key=lambda kv: -kv[1])
    seq, n = ranked[0]
    rc = revcomp(seq)
    repeated = sum(1 for w, s1 in pairs if w == seq and s1.count(seq) + (s1.count(rc) if rc != seq else 0) >= 2)
    return {"library": name, "r2_pairs_checked": total, "r2_top_sequence": seq,
            "pct_r2_top": round(100 * n / total, 2),
            "pct_top_repeated_in_r1": round(100 * repeated / n, 2),
            "r2_distinct_sequences": len(counts),
            "r2_next_sequences": ";".join(f"{s}:{round(100 * c / total, 2)}" for s, c in ranked[1:top])}


def flag(table: pd.DataFrame, fold: float, min_percent: float) -> pd.DataFrame:
    table = table.copy()
    table["flag"] = ""
    columns = [c for c in ("pct_polyA", "pct_your_adapter") if c in table.columns]
    for i in table.index:
        for col in columns:
            others = table.loc[table.index != i, col]
            median = others.median() if len(others) else np.nan
            value = table.loc[i, col]
            if value >= min_percent and median == median and value >= fold * max(median, 0.01):
                table.loc[i, "flag"] += f"{col} {value:g}% vs {median:g}% in the others; "
    table["flag"] = table["flag"].str.rstrip("; ")
    return table


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--fastq", nargs=2, action="append", required=True, metavar=("NAME", "R1_FASTQ"),
                        help="A library name and its read 1 FASTQ (.fastq or .fastq.gz). Repeat for each library.")
    parser.add_argument("--r2", nargs=2, action="append", default=[], metavar=("NAME", "R2_FASTQ"),
                        help="Optional: the barcode read (read 2) for a library named in --fastq. Needs --r2-window.")
    parser.add_argument("--r2-window", nargs=2, type=int, metavar=("START", "LENGTH"), default=None,
                        help="0-based start and length of the read-2 barcode position to check")
    parser.add_argument("--dominant-percent", type=float, default=10.0,
                        help="Flag a read-2 top sequence at this percent of reads or more (default 10)")
    parser.add_argument("--output-dir", required=True, help="Where to write the table (created if needed)")
    parser.add_argument("--n-reads", type=int, default=500_000, help="Reads checked per library (default 500,000)")
    parser.add_argument("--polya-length", type=int, default=15, help="A-run length that counts as polyA (default 15)")
    parser.add_argument("--adapter", default=None, help="Optional extra sequence to count in read 1")
    parser.add_argument("--fold", type=float, default=5.0, help="Flag at this many times the others' median (default 5)")
    parser.add_argument("--min-percent", type=float, default=3.0, help="Never flag below this percent (default 3)")
    args = parser.parse_args()
    r1_paths = dict(args.fastq)
    if args.r2 and args.r2_window is None:
        parser.error("--r2 needs --r2-window START LENGTH (positions from your kit's read structure)")
    for name, _ in args.r2:
        if name not in r1_paths:
            parser.error(f"--r2 {name}: no --fastq with that name")

    rows = []
    for name, path in args.fastq:
        path = pathlib.Path(path)
        if not path.exists():
            sys.exit(f"File not found: {path}")
        print(f"Reading {name}: {path}")
        rows.append(summarise(name, path, args.n_reads, "A" * args.polya_length, args.adapter))
    table = flag(pd.DataFrame(rows), args.fold, args.min_percent)

    out = pathlib.Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)
    table.to_csv(out / "read_structure.csv", index=False)
    with pd.option_context("display.width", 200, "display.max_columns", 50):
        print(table.drop(columns="flag").to_string(index=False))
    if args.r2:
        check_barcode_read(args, r1_paths, out)
    flagged = table[table["flag"] != ""]
    if flagged.empty:
        print(f"\nOK: no library stands out in read 1. Wrote {out / 'read_structure.csv'}")
        return
    print(f"\nFLAGGED {len(flagged)} librar{'y' if len(flagged) == 1 else 'ies'}:")
    for _, r in flagged.iterrows():
        print(f"  {r['library']}: {r['flag']}")
    print("Possible short-insert library. See 'A library with short inserts' in docs/03-your-data.md.")


def check_barcode_read(args, r1_paths: dict, out: pathlib.Path):
    start, length = args.r2_window
    rows = []
    for name, r2 in args.r2:
        r2 = pathlib.Path(r2)
        if not r2.exists():
            sys.exit(f"File not found: {r2}")
        print(f"Reading barcode read of {name}: {r2}")
        rows.append(dominant_window(name, pathlib.Path(r1_paths[name]), r2, args.n_reads, start, length))
    table = pd.DataFrame(rows)
    table["flag"] = np.where((table["pct_r2_top"] >= args.dominant_percent) & (table["pct_top_repeated_in_r1"] >= 50),
                             "dominant read-2 sequence repeated in read 1", "")
    table.to_csv(out / "barcode_read_check.csv", index=False)
    with pd.option_context("display.width", 200, "display.max_columns", 50):
        print(table.drop(columns=["flag", "r2_next_sequences"]).to_string(index=False))
    flagged = table[table["flag"] != ""]
    if flagged.empty:
        print(f"OK: no dominant artifact sequence in read 2. Wrote {out / 'barcode_read_check.csv'}")
        return
    for _, r in flagged.iterrows():
        print(f"FLAGGED {r['library']}: {r['pct_r2_top']:g}% of read 2 carry {r['r2_top_sequence']} at the barcode "
              f"position, and {r['pct_top_repeated_in_r1']:g}% of those repeat it in read 1. These pairs have no "
              "valid barcode and no cDNA; the pipeline drops them. Expect usable depth to fall by that share. "
              "See 'A dominant sequence in the barcode read' in docs/03-your-data.md.")


if __name__ == "__main__":
    main()
