#!/usr/bin/env python3
"""Step 18 (optional): call TCR CDR3s from plain Parse WT reads, with no TCR library.

Random and oligo-dT primed WT reads sometimes cross the CDR3. TRUST4 (Song et al.,
Nat Methods 2021) can assemble them, but it does not know Parse barcodes: the same
well has a different bc1 for each primer type, so raw barcodes would split one cell
in two. This script sits around TRUST4 (pipeline/run_wt_cdr3.slurm runs the chain):

  decode  turn the raw barcodes of TRUST4's candidate reads into one barcode per cell
          using split-pipe's own table (process/barcode_data.csv), correcting one
          mismatch when the correction is unique. --fraction keeps a repeatable subset
          of reads, to ask what a shallower run would have found; a smaller fraction's
          reads are always contained in a larger one's.
  export  write TRUST4's barcode table as an AIRR table for scripts/12_tcr_attach.py,
          with split-pipe's cell names (NN_NN_NN).
  score   compare calls with a matched Evercode TCR library of the same cells:
          sensitivity, precision, calls in non-T cells, and detection by clone size.
  plot    recovery against sequencing depth, one panel per library.

Expect single chains in a minority of T cells, not paired clonotypes; docs/10-tcr.md
gives measured numbers. Only `score` can say whether calls are right, so run it on a
library with a TCR partner before trusting a species or kit without one.

Usage:
    python 18_wt_cdr3.py decode --input-prefix run/all --barcode-data process/barcode_data.csv \\
        --output-prefix run/f0.25/all --fraction 0.25
    python 18_wt_cdr3.py export --trust4-airr run/f1/all_barcode_airr.tsv \\
        --barcode-data process/barcode_data.csv --output run/wt_cdr3_airr.tsv
    python 18_wt_cdr3.py score --library lib1 --truth-airr TCR_filtered/tcr_annotation_airr.tsv.gz \\
        --wt-cells DGE_filtered/cell_metadata.csv --barcode-data process/barcode_data.csv \\
        --total-reads 1212191571 --run 1 run/f1/all_barcode_airr.tsv \\
        --run 0.25 run/f0.25/all_barcode_airr.tsv --output score_lib1.csv
    python 18_wt_cdr3.py plot --tables score_lib1.csv score_lib2.csv --output figures/wt_cdr3_recovery
"""
import argparse
import collections
import csv
import itertools
import json
import pathlib
import re
import sys
import zlib

BC_LENGTH = 8
NON_PRODUCTIVE = {"F", "FALSE", "False", "false", "0", ""}
DEFAULT_TCELL_PATTERN = r"T cell|Treg|CD4|CD8|\bT\b|MAIT|gamma|delta|NKT"
CLONE_BINS = [("1", 1, 1), ("2-4", 2, 4), ("5+", 5, 10**9)]


def load_barcode_table(path):
    """{round: {sequence: (well number, primer type)}} from split-pipe's barcode_data.csv."""
    tables = {1: {}, 2: {}, 3: {}}
    with open(path) as fh:
        reader = csv.DictReader(line for line in fh if not line.startswith("#"))
        missing = {"bc_round", "sequence", "wind", "stype"} - set(reader.fieldnames or [])
        if missing:
            sys.exit(f"{path} has no column(s) {sorted(missing)}: expected split-pipe's process/barcode_data.csv")
        for row in reader:
            tables[int(row["bc_round"])][row["sequence"]] = (int(row["wind"]), row["stype"])
    if not all(tables.values()):
        sys.exit(f"{path} does not list barcodes for all three rounds")
    return tables


def with_mismatches(table, max_mismatch=1):
    """Add neighbours up to max_mismatch bases away. The closest distance decides: a sequence is
    kept only if exactly one well sits at that distance. Primer types of a well do not conflict."""
    full = dict(table)
    for distance in range(1, max_mismatch + 1):
        votes = collections.defaultdict(set)
        values = collections.defaultdict(list)
        for seq, value in table.items():
            for positions in itertools.combinations(range(len(seq)), distance):
                for bases in itertools.product("ACGTN", repeat=distance):
                    if any(seq[p] == b for p, b in zip(positions, bases)):
                        continue
                    near = list(seq)
                    for p, b in zip(positions, bases):
                        near[p] = b
                    near = "".join(near)
                    if near not in full:
                        votes[near].add(value[0])
                        values[near].append(value)
        ambiguous = {near for near, wells in votes.items() if len(wells) > 1}
        full.update({near: v[0] for near, v in values.items() if near not in ambiguous})
        full.update({near: None for near in ambiguous})
    return {k: v for k, v in full.items() if v is not None}


def canonical_sequences(tables):
    """One sequence per well and round, so both bc1 primer types of a well share a name.
    TRUST4 reads the barcode as text, so a real sequence is the safest thing to give it."""
    out = {}
    for rnd, table in tables.items():
        chosen = {}
        for seq, (well, _) in sorted(table.items()):
            chosen.setdefault(well, seq)
        out[rnd] = chosen
    return out


def keep_read(name, fraction):
    return fraction >= 1 or zlib.crc32(name.encode()) / 2**32 < fraction


def fasta_records(handle):
    while True:
        name, seq = handle.readline(), handle.readline()
        if not seq:
            return
        yield name[1:].split()[0], seq.strip()


def decode(args):
    tables = load_barcode_table(args.barcode_data)
    canonical = canonical_sequences(tables)
    lookup = {rnd: with_mismatches(t, args.max_mismatch) for rnd, t in tables.items()}
    prefix, out = args.input_prefix, args.output_prefix
    pathlib.Path(out).parent.mkdir(parents=True, exist_ok=True)
    n = collections.Counter()
    with open(f"{prefix}_toassemble.fq") as fq, open(f"{prefix}_toassemble_bc.fa") as bc, \
            open(f"{prefix}_toassemble_umi.fa") as umi, open(f"{out}_toassemble.fq", "w") as fq_out, \
            open(f"{out}_toassemble_bc.fa", "w") as bc_out, open(f"{out}_toassemble_umi.fa", "w") as umi_out:
        for (bc_name, raw), (umi_name, umi_seq) in zip(fasta_records(bc), fasta_records(umi)):
            record = [fq.readline() for _ in range(4)]
            read_name = record[0][1:].split()[0] if record[0] else ""
            if not read_name == bc_name == umi_name:
                sys.exit(f"read {n['candidates'] + 1} differs between the fastq, barcode and UMI files: "
                         f"{read_name!r}, {bc_name!r}, {umi_name!r}. Re-run the extraction.")
            n["candidates"] += 1
            if len(raw) != 3 * BC_LENGTH:
                sys.exit(f"barcode {raw!r} is not {3 * BC_LENGTH} bases: the --readFormat must give bc1, bc2, bc3")
            parts = [lookup[r].get(raw[(r - 1) * BC_LENGTH:r * BC_LENGTH]) for r in (1, 2, 3)]
            if not all(parts):
                n["no_barcode"] += 1
                continue
            n[f"primer_{parts[0][1]}"] += 1
            if not keep_read(read_name, args.fraction):
                continue
            n["kept"] += 1
            cell = "".join(canonical[r][parts[r - 1][0]] for r in (1, 2, 3))
            fq_out.writelines(record)
            bc_out.write(f">{read_name}\n{cell}\n")
            umi_out.write(f">{read_name}\n{umi_seq}\n")
    if n["candidates"] == 0:
        sys.exit(f"No candidate reads in {prefix}_toassemble*: did the extraction finish?")
    n["fraction"] = args.fraction
    pathlib.Path(f"{out}_decode.json").write_text(json.dumps(n, indent=1))
    bad = n["no_barcode"] / n["candidates"]
    print(f"  {n['candidates']:,} candidate reads; {bad:.1%} without a barcode; kept {n['kept']:,} "
          f"at fraction {args.fraction}")
    if bad > 0.5:
        print("  !! more than half have no barcode: check the chemistry and the barcode positions in --readFormat")


def cell_namer(barcode_data):
    """Canonical 24-base barcode -> split-pipe cell name NN_NN_NN."""
    tables = load_barcode_table(barcode_data)
    canonical = canonical_sequences(tables)
    names = {}
    for w1, w2, w3 in itertools.product(canonical[1], canonical[2], canonical[3]):
        names[canonical[1][w1] + canonical[2][w2] + canonical[3][w3]] = f"{w1:02d}_{w2:02d}_{w3:02d}"
    return names


def read_trust4_calls(path, names):
    """Productive TRA/TRB calls from TRUST4's barcode AIRR table, with split-pipe cell names."""
    import pandas as pd
    df = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    for col in ("cell_id", "locus", "productive", "junction", "junction_aa"):
        if col not in df.columns:
            sys.exit(f"{path} has no '{col}' column: expected TRUST4's *_barcode_airr.tsv")
    df = df[df["locus"].isin(["TRA", "TRB"]) & ~df["productive"].isin(NON_PRODUCTIVE) & (df["junction_aa"] != "")].copy()
    unknown = ~df["cell_id"].isin(list(names))
    if unknown.any():
        sys.exit(f"{int(unknown.sum())} calls have barcodes not in the table (e.g. {df.loc[unknown, 'cell_id'].iloc[0]}): "
                 "use the barcode_data.csv given to `decode`")
    df["cell_id"] = df["cell_id"].map(names)
    df["consensus_count"] = pd.to_numeric(df["consensus_count"], errors="coerce").fillna(0)
    return df


def export(args):
    df = read_trust4_calls(args.trust4_airr, cell_namer(args.barcode_data))
    df = df[df["consensus_count"] >= args.min_reads].copy()
    if args.wt_cells:
        import pandas as pd
        cells = set(pd.read_csv(args.wt_cells, usecols=["bc_wells"], dtype=str)["bc_wells"])
        print(f"  dropping {int((~df['cell_id'].isin(cells)).sum()):,} chains on barcodes that are not WT cells")
        df = df[df["cell_id"].isin(cells)].copy()
    df["cdr3"], df["cdr3_aa"] = df["junction"], df["junction_aa"]
    df["read_count"] = df["consensus_count"].astype(int)
    df["sequence_id"] = df["cell_id"] + "__" + df["sequence_id"].astype(str)
    pathlib.Path(args.output).parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(args.output, sep="\t", index=False)
    print(f"  {len(df):,} chains in {df['cell_id'].nunique():,} cells -> {args.output}")


def score_one(calls, truth, cells, lineage, min_reads):
    """All numbers for one depth. `truth` is one row per (cell, locus, junction)."""
    calls = calls[calls["consensus_count"] >= min_reads]
    if cells is not None:
        calls = calls[calls["cell_id"].isin(cells)]
    row = {"calls": len(calls), "cells_with_call": calls["cell_id"].nunique()}
    truth_nt = set(zip(truth["cell_id"], truth["locus"], truth["junction"]))
    truth_aa = set(zip(truth["cell_id"], truth["locus"], truth["junction_aa"]))
    truth_loci = set(zip(truth["cell_id"], truth["locus"]))
    keys = list(zip(calls["cell_id"], calls["locus"]))
    nt_ok = [(c, l, j) in truth_nt for (c, l), j in zip(keys, calls["junction"])]
    aa_ok = [(c, l, j) in truth_aa for (c, l), j in zip(keys, calls["junction_aa"])]
    checkable = [k in truth_loci for k in keys]
    n_check = sum(checkable)
    row.update(calls_checkable=n_check, calls_exact_nt=sum(nt_ok), calls_exact_aa=sum(aa_ok),
               precision_nt_pct=round(100 * sum(nt_ok) / n_check, 1) if n_check else float("nan"),
               precision_aa_pct=round(100 * sum(aa_ok) / n_check, 1) if n_check else float("nan"))
    right = calls.assign(right=aa_ok)
    right = right[right["right"]]
    trb = set(right.loc[right["locus"] == "TRB", "cell_id"])
    tra = set(right.loc[right["locus"] == "TRA", "cell_id"])
    n_truth = truth["cell_id"].nunique()
    row.update(truth_cells=n_truth, found_trb=len(trb), found_tra=len(tra), found_any=len(trb | tra),
               found_both=len(trb & tra), pct_any=round(100 * len(trb | tra) / n_truth, 1),
               pct_both=round(100 * len(trb & tra) / n_truth, 1), pct_trb=round(100 * len(trb) / n_truth, 1),
               pct_tra=round(100 * len(tra) / n_truth, 1))
    for label, low, high in CLONE_BINS:
        clones = truth[truth["locus"] == "TRB"].groupby("junction_aa")["cell_id"].nunique()
        members = set(clones[(clones >= low) & (clones <= high)].index)
        found = set(right.loc[right["locus"] == "TRB", "junction_aa"]) & members
        row[f"clones_{label}"] = len(members)
        row[f"clones_{label}_found_pct"] = round(100 * len(found) / len(members), 1) if members else float("nan")
    if lineage is not None:
        called = set(calls["cell_id"])
        t_cells = {c for c, is_t in lineage.items() if is_t}
        other = set(lineage) - t_cells
        row.update(t_cells=len(t_cells), non_t_cells=len(other), t_cells_with_call=len(called & t_cells),
                   non_t_cells_with_call=len(called & other),
                   pct_t_with_call=round(100 * len(called & t_cells) / max(len(t_cells), 1), 1),
                   pct_non_t_with_call=round(100 * len(called & other) / max(len(other), 1), 2),
                   pct_calls_in_t=round(100 * len(called & t_cells) / max(len(called & set(lineage)), 1), 1))
    return row


def score(args):
    import pandas as pd
    names = cell_namer(args.barcode_data)
    cells = set(pd.read_csv(args.wt_cells, usecols=["bc_wells"], dtype=str)["bc_wells"])
    truth = pd.read_csv(args.truth_airr, sep="\t", dtype=str, keep_default_na=False)
    truth = truth[truth["locus"].isin(["TRA", "TRB"]) & ~truth["productive"].isin(NON_PRODUCTIVE)
                  & (truth["junction_aa"] != "")].copy()
    truth["cell_id"] = truth["cell_id"].str.replace(r"__[^_]+$", "", regex=True)
    if not args.all_barcodes:
        truth = truth[truth["cell_id"].isin(cells)]
    truth = truth[["cell_id", "locus", "junction", "junction_aa"]].drop_duplicates()
    if truth.empty:
        sys.exit("No TCR-library chain falls in a WT cell: are the TCR and WT libraries partners?")
    lineage = None
    if args.lineage:
        table = pd.read_csv(args.lineage, dtype=str)
        lineage = {c: bool(re.search(args.tcell_pattern, str(v)))
                   for c, v in zip(table.iloc[:, 0], table.iloc[:, 1]) if args.all_barcodes or c in cells}
    rows = []
    for fraction, path in args.run:
        calls = read_trust4_calls(path, names)
        for min_reads in args.min_reads:
            row = {"library": args.library, "fraction": float(fraction),
                   "reads_per_cell": round(float(fraction) * args.total_reads / len(cells)), "min_reads": min_reads}
            row.update(score_one(calls, truth, None if args.all_barcodes else cells, lineage, min_reads))
            rows.append(row)
    out = pd.DataFrame(rows).sort_values(["min_reads", "fraction"], ascending=[True, False])
    pathlib.Path(args.output).parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(args.output, index=False)
    print(out.T.to_string())


def plot(args):
    import pandas as pd
    sys.path.insert(0, str(pathlib.Path(__file__).parent))
    import figstyle
    figstyle.apply_style()
    table = pd.concat([pd.read_csv(t) for t in args.tables], ignore_index=True)
    table = table[table["min_reads"] == table["min_reads"].min()].sort_values("reads_per_cell")
    libraries = list(table["library"].unique())
    fig, axes = figstyle.subplots(1, len(libraries), w_mm=figstyle.SINGLE if len(libraries) == 1 else figstyle.DOUBLE,
                                  h_mm=55, squeeze=False, sharey=True)
    series = [("pct_any", "Any chain", figstyle.PALETTE[0]), ("pct_trb", "TRB", figstyle.PALETTE[1]),
              ("pct_tra", "TRA", figstyle.PALETTE[2]), ("pct_both", "Both chains", figstyle.PALETTE[3])]
    for i, (ax, library) in enumerate(zip(axes[0], libraries)):
        part = table[table["library"] == library]
        for col, label, color in series:
            ax.plot(part["reads_per_cell"] / 1000, part[col], marker="o", ms=2.5, color=color, label=label)
        ax.set_xscale("log", base=2)
        ax.set_xticks(part["reads_per_cell"] / 1000, [f"{v / 1000:.0f}" for v in part["reads_per_cell"]])
        ax.minorticks_off()
        ax.set_xlabel("WT reads per cell (thousands)")
        ax.set_title(library)
        if i == 0:
            ax.set_ylabel("TCR-library cells with\nthe same CDR3 in WT (%)")
            ax.legend(frameon=False)
    figstyle.save_figure(fig, args.output, source_data=table.set_index(["library", "fraction"]), legend="""
        Recovery of TCR-library CDR3s from whole-transcriptome reads alone, by sequencing depth. Depths below the
        highest are repeatable random subsets of the same reads. A cell counts when TRUST4 called the same CDR3 amino
        acid sequence, for the same chain, as the matched Evercode TCR library. The denominator is cells with a TCR
        library call, so cells the library missed cannot count.""")


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="command", required=True)
    d = sub.add_parser("decode", help="one barcode per cell for TRUST4's candidate reads")
    d.add_argument("--input-prefix", required=True, help="fastq-extractor -o, without _toassemble")
    d.add_argument("--output-prefix", required=True)
    d.add_argument("--barcode-data", required=True, help="split-pipe process/barcode_data.csv")
    d.add_argument("--fraction", type=float, default=1.0, help="share of reads to keep (default: all)")
    d.add_argument("--max-mismatch", type=int, default=1, choices=[0, 1, 2],
                   help="barcode errors corrected per round (default 1; 2 is the lenient setting)")
    e = sub.add_parser("export", help="AIRR table for scripts/12_tcr_attach.py")
    e.add_argument("--trust4-airr", required=True, help="TRUST4 *_barcode_airr.tsv")
    e.add_argument("--barcode-data", required=True)
    e.add_argument("--min-reads", type=float, default=1, help="drop calls with fewer supporting reads")
    e.add_argument("--wt-cells", help="WT DGE_filtered/cell_metadata.csv: keep only these cells (recommended)")
    e.add_argument("--output", required=True)
    s = sub.add_parser("score", help="compare with a matched Evercode TCR library")
    s.add_argument("--library", required=True, help="name for this library in the table and figure")
    s.add_argument("--truth-airr", required=True, help="TCR_filtered/tcr_annotation_airr.tsv(.gz)")
    s.add_argument("--wt-cells", required=True, help="WT DGE_filtered/cell_metadata.csv")
    s.add_argument("--all-barcodes", action="store_true",
                   help="lenient: score every barcode, not only --wt-cells (still used for reads per cell)")
    s.add_argument("--barcode-data", required=True)
    s.add_argument("--total-reads", type=int, required=True, help="WT read pairs in the library")
    s.add_argument("--run", nargs=2, action="append", required=True, metavar=("FRACTION", "AIRR"))
    s.add_argument("--min-reads", type=float, nargs="+", default=[1, 2])
    s.add_argument("--lineage", help="CSV: first column cell name NN_NN_NN, second column cell type")
    s.add_argument("--tcell-pattern", default=DEFAULT_TCELL_PATTERN, help="regex marking T-cell labels in --lineage")
    s.add_argument("--output", required=True)
    f = sub.add_parser("plot", help="recovery against depth")
    f.add_argument("--tables", nargs="+", required=True)
    f.add_argument("--output", required=True, help="path without extension")
    return p.parse_args()


if __name__ == "__main__":
    arguments = parse_args()
    {"decode": decode, "export": export, "score": score, "plot": plot}[arguments.command](arguments)
