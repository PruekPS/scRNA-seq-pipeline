# 10. T-cell receptors (Evercode TCR) — clonotypes, sharing, expansion

Every T cell carries a receptor made of two chains, alpha (**TRA**) and beta
(**TRB**). The **CDR3** region of each chain is the part that recognises
antigen, and it is close to unique to each T-cell family: when a T cell
divides after meeting its antigen, all its descendants keep the same CDR3s.
Cells sharing identical TRA and TRB CDR3 sequences form a **clonotype** — one
family. A clonotype with many cells has **expanded**, which usually means it
has been responding to something.

> **Status: tested on synthetic data in split-pipe's exact output format
> (page 4), and used on real Evercode TCR output.**

---

## Before you start

- You are in the code folder, with `$OUT` set and `conda activate scrna`, in a job or interactive
  session (pages 1, 4).
- The WT chain through step 04b is done (pages 5–6).
- split-pipe has processed each TCR sublibrary against its matching WT
  sublibrary and **combined them in the same order as the WT sublibraries**
  (page 3).
- The TCR libraries were sequenced long enough to read the CDR3 and the cell
  barcodes.

---

## Run it

```bash
python scripts/12_tcr_attach.py --wt-input $OUT/04b_annotated.h5ad \
  --airr-root <tcr_combined> --output $OUT/12_tcr.h5ad --plot-dir $OUT/tcr_plots/
python scripts/13_tcr_analysis.py --input $OUT/12_tcr.h5ad --output-dir $OUT/tcr_results/ \
  --sample-col sample --group-col patient --annotation-col cell_type_v2
```

Both use [scirpy](https://doi.org/10.1093/bioinformatics/btaa611), the standard
Python package for single-cell receptor data. On the cluster,
`pipeline/run_tcr.slurm` runs both (page 11).

---

## Step 12 — attach receptors to cells

It reads split-pipe's TCR tables (`<sample>/TCR_filtered/tcr_annotation_airr.tsv`,
or `.tsv.gz`) — a standard "AIRR" format, one row per chain — and matches them
to your annotated cells by name. It skips the `TCR_unfiltered` folders in the same tree, which hold
every barcode; use `--include-unfiltered` only if you mean to.

**Parse's rule for which barcodes count (default).** Parse counts a TCR barcode as a cell only if
it is a WT cell **and** split-pipe gave it a `clonotype_id`. split-pipe assigns one only to
barcodes that are not multiplets and have both a TRA and a TRB CDR3; single-chain barcodes get
`NA`. Step 12 reads `barcode_report.tsv` from the same folder as each AIRR table and keeps only
barcodes with a `clonotype_id`; it prints how many it dropped, and stores split-pipe's id in
`parse_clonotype_id`. If the report is missing, it stops. `--clonotype-rule none` keeps every
barcode, including single chains, as earlier versions did. Use it for AIRR tables split-pipe did
not make (step 18), or to look at single-chain cells on purpose.

**Read its first lines carefully.** It prints how many TCR cells matched:

```
match rate per sublibrary/source: s1 98% (n=306), s2 98% (n=305), s3 99% (n=292)
```

| What you see | Meaning |
|---|---|
| ~95–100% overall and per sublibrary | good; the missing few are cells QC removed |
| it **stops**: under 50% matched overall | cell names differ between WT and TCR, usually the sublibrary tag; the message says which option to use |
| it **stops**: one sublibrary matches poorly | TCR was combined in a different sublibrary order than WT; re-combine in the same order |
| it **stops**: `No barcode_report.tsv next to ...` | the AIRR table was copied without split-pipe's barcode report, or was not made by split-pipe | copy `barcode_report.tsv` from the same split-pipe folder, or pass `--clonotype-rule none` |

For TCR sublibraries processed one by one (not combined), give each table with
the sublibrary's number in the WT combine list:

```bash
python scripts/12_tcr_attach.py --wt-input $OUT/04b_annotated.h5ad --tcr-suffix-format '__s{label}' \
  --airr tcr_sub1/all-sample/TCR_filtered/tcr_annotation_airr.tsv 1 \
  --airr tcr_sub2/all-sample/TCR_filtered/tcr_annotation_airr.tsv 2 \
  --output $OUT/12_tcr.h5ad
```

It then defines clonotypes from **identical TRA + TRB CDR3 amino-acid
sequences** (`--same-v-gene` or `--clone-sequence nt` make it stricter), and
checks one thing biology guarantees:

**Check `$OUT/tcr_plots/tcr_fraction_by_celltype.png`:** receptors should be found
mostly in T cells, rarely in B cells or monocytes. If not, the match is wrong
or the data are doublets — and nothing after it should be trusted. The script
warns when fewer than 70% of paired-receptor cells sit in T-lineage clusters.

---

## Step 13 — the three questions

| Question | Output |
|---|---|
| How diverse is each sample's repertoire? | `repertoire_by_sample.csv`, `clonality_by_sample.png` |
| Which clonotypes appear in more than one sample — before and after, blood and tissue, or across patients ("public" clones)? | `shared_clones.csv`, `sample_overlap_counts.png`, `sample_overlap_jaccard.png` |
| Which cell states hold the expanded clones? | `expanded_by_celltype_by_sample.csv`, `expanded_by_celltype.png`, `top_clones.csv`, `embedding_expansion.png` |

**Compare diversity on the rarefied columns.** A sample with more cells always
looks more diverse, so every sample is repeatedly cut down to the same number
of cells (`rarefied_*` columns). The raw numbers are there for reference only.

**A clone counts as expanded** when it has at least 2 cells within the same
sample (`--expanded-min-size`). By default only cells with both chains are
used; single-chain cells cannot be assigned to a clone reliably.

**No p-values, on purpose.** Cells from one sample are not independent. To
test a difference between conditions, use the per-sample fractions in
`expanded_by_celltype_by_sample.csv` as the data points, with samples or
patients as replicates — the same reasoning as pseudobulk (page 9).

---

## Optional: CDR3s from WT reads alone, when there is no TCR library

Use this only when no Evercode TCR library exists, for example for an archived
sample or a species without a TCR kit. **A TCR library is far better whenever you
can make one.** Some ordinary WT reads happen to cross the CDR3, and
[TRUST4](https://doi.org/10.1038/s41592-021-01142-2) can assemble them. Step 18
gives TRUST4 one barcode per cell, because each Parse well has a different round 1
barcode for each primer type.

**What to expect.** Measured against a matched TCR library, one library each from
human PBMC and mouse lung, both with 75 bp reads:

| | Human PBMC | Mouse lung |
|---|---|---|
| TCR-library cells with the same CDR3 in WT, any chain, at about 20,000 reads per cell | 11% | 17% |
| The same, at full depth (89,000 human, 42,000 mouse) | 28% | 27% |
| The same, **both chains**, at full depth | 2.5% | 2.6% |
| Calls that agree where the TCR library read that chain (amino acids), full depth | 94% | 81% |
| The same, keeping calls with at least 2 reads | 98% | 85% |
| Non-T cells with a call, full depth | 0.35% | 6.1% |

The denominator is cells with a TCR-library call, so cells the library missed
cannot count. Requiring 2 reads costs most of the recovery: 28% falls to 9% (human).

Read this as: **single chains in a minority of T cells, and paired clonotypes
almost never.** Large clones are the most reachable result. A TRB clone with at
least 5 cells had at least one correct call in 67% of cases (human, about 22,000
reads per cell) and 46% (mouse, about 21,000). These are 15 and 11 clones, so treat
the percentages as rough.

Tissue is less clean than blood. Most CDR3s called in non-T cells also occur in the
TCR library, which suggests T-cell RNA in those barcodes (doublets or ambient RNA)
rather than assembly errors, although this was not shown directly. Always look at
where the calls fall.

**Run it.** Install once, then run per sublibrary:

```bash
sbatch --account=<g> --qos=<q> envs/install_trust4.slurm /path/to/envs/trust4 /path/to/trust4_refs

TRUST4_ENV=/path/to/envs/trust4 sbatch --account=<g> --qos=<q> --output=$LOG/wt-cdr3-%j.out \
  pipeline/run_wt_cdr3.slurm $OUT/wt_cdr3/sub1 R1.fastq.gz R2.fastq.gz \
  <wt_sublibrary>/process/barcode_data.csv /path/to/trust4_refs/hg38_bcrtcr.fa \
  /path/to/trust4_refs/human_IMGT+C.fa
```

For mouse, use `GRCm38_bcrtcr.fa` and `mouse_IMGT+C.fa`. Barcode positions are
checked for v3 and v4 chemistry; for anything else set `BC_FORMAT`. If `decode`
warns that more than half the reads have no barcode, the positions or the chemistry
are wrong.

Then write a table step 12 can read, keeping WT cells only:

```bash
python scripts/18_wt_cdr3.py export --trust4-airr $OUT/wt_cdr3/sub1/f1/all_barcode_airr.tsv \
  --barcode-data <wt_sublibrary>/process/barcode_data.csv \
  --wt-cells <wt_sublibrary>/all-sample/DGE_filtered/cell_metadata.csv \
  --output $OUT/wt_cdr3/sub1/wt_cdr3_airr.tsv
python scripts/12_tcr_attach.py --wt-input $OUT/04b_annotated.h5ad --tcr-suffix-format '__s{label}' \
  --airr $OUT/wt_cdr3/sub1/wt_cdr3_airr.tsv 1 --clonotype-rule none --output $OUT/12_wt_cdr3.h5ad
```

**Do not read step 13's numbers as a repertoire.** Steps 12 and 13 define clonotypes
for paired receptors, and these data are nearly all single chains. Group cells by
one chain yourself, and describe clones you detect rather than diversity or absence:
a clone not seen here may simply not have been read.

**Check a new species or kit against a TCR library if you can.** Run the same job
with `FRACTIONS="1 0.5 0.25 0.125"`, then `18_wt_cdr3.py score` and `plot` give the
numbers above for your data. Without a TCR library, nothing tells you the calls are
right. At the least, check that calls sit in T-cell clusters.

**Relaxed settings, for WT retrieval only.** Parse's rule for Evercode TCR data
(barcode in a WT cell and an assigned `clonotype_id`) still applies to real TCR
libraries. Step 18 reads neither library output, so it keeps single chains anyway.
Two more relaxations were tested at full depth:

| Setting | Human PBMC | Mouse lung | Advice |
|---|---|---|---|
| `decode --max-mismatch 2` | no change in calls or recovery | recovery 27.1% to 27.2% | leave at the default of 1 |
| `export` without `--wt-cells` (calls on any barcode) | 11% more calls | 53% more calls | use for clone lists; these barcodes have no cell state |

Agreement with `TCR_unfiltered` on all barcodes was 94% (human) and 83% (mouse),
similar to the called-cell results.

**Few T cells or nuclei: check first.** One canine FFPE single-nuclei run (2,470
cells after QC, 99 of them T/NK, 75 bp reads) gave **one** TCR call, from one read,
with its start called one codon early. A build check on human data gave identical calls with the same
IMGT-only reference route, so the route was not the cause. Reads holding TRB
constant-region sequence were about 65 times rarer per mapped read in those T/NK
nuclei than in human PBMC T cells, on one run and with exact matching. Before
running this step, add up the mapped reads in your T cells. If there are about
a million or fewer, expect little or nothing, however relaxed the settings.

**A species without TRUST4 references.** TRUST4's `BuildImgtAnnot.pl` makes one, for
example for dog:

```bash
perl $TRUST4_ENV/bin/BuildImgtAnnot.pl Canis_lupus_familiaris > dog_IMGT+C.fa
awk '/^>/{print;next}{gsub(/\./,"");print}' 'dog_IMGT+C.fa' > dog_vdjc_nogap.fa
```

Give `dog_vdjc_nogap.fa` as `VDJC_FASTA` and `dog_IMGT+C.fa` as `IMGT_FASTA`. Do not
commit these files to a public repository; check IMGT's licence first.

---

Next: [11. Running at scale with SLURM](11-running-on-slurm.md)
