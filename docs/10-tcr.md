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

## Optional: do the expanded clones share a specificity? (steps 13b, 13c)

T cells that recognise the same antigen often carry similar receptors: the same V genes, and CDR3s
that differ at one or two positions. Step 13b asks whether the **expanded** clones of the samples
you choose are closer to one another in sequence than the **singletons** are. If they are, part of
the expansion may be a response to one shared antigen. Step 13c adds GLIPH2 ([Huang et al. 2020](https://doi.org/10.1038/s41587-020-0505-4)), a second,
motif-based way of grouping receptors.

**Set up once.** Both run in their own environments, because tcrdist3 needs an older pandas than
`scrna` has. Submit the installers as jobs (never on the login node):

```bash
sbatch --account=<GROUP> --qos=<QOS> --cpus-per-task=2 --mem=16gb --time=01:30:00 \
  --output=tcrdist-install-%j.out --wrap="bash envs/install_tcrdist.sh"
# only if you want GLIPH2 (it clones turboGliph from Bioconductor's git):
sbatch --account=<GROUP> --qos=<QOS> --cpus-per-task=2 --mem=16gb --time=02:00:00 \
  --output=gliph2-install-%j.out --wrap="bash envs/install_gliph2.sh /path/to/software/turboGliph"
```

**Run it.** Step 13 writes the input when you add `--cell-table` (with `pipeline/run_tcr.slurm`:
`TCR_ANALYSIS_EXTRA="--cell-table"`). Then:

```bash
sbatch --account=<GROUP> --qos=<QOS> --output=tcr-spec-%j.out pipeline/run_tcr_specificity.slurm \
  $OUT/tcr_results/tcr_cells.csv $OUT/tcr_specificity --organism human \
  --cell-types "CD8 naive" "CD8 memory" "CD8 effector" --exclude-labels "CD8 naive" \
  --focal-samples patient1_week6
conda run -n scrna-gliph2 Rscript scripts/13c_gliph2.R \
  --input $OUT/tcr_specificity/gliph2_input.csv --output-dir $OUT/tcr_specificity/gliph2 --cores 4
```

**The sets of clones.** Each clone counts once, whatever its size.

| Set | Definition | Option |
|---|---|---|
| Expanded (E) | at least 2 cells in one of the focal samples | `--focal-samples`, `--expanded-min-size` |
| Singleton (S) | exactly 1 cell in the focal samples, not of an excluded type | `--exclude-labels` |
| Pool | at least one non-excluded cell in the pool samples (default: all) | `--pool-samples` |

Only cells of `--cell-types` count (all cells if you leave it out). Keep CD8 and CD4 apart: they see
different HLA classes. Exclude naive cells from the singletons: a naive cell has not met its
antigen, so it is not a fair comparison for an expanded clone.

**Distance.** TCRdist ([Dash et al. 2017](https://doi.org/10.1038/nature22383); tcrdist3,
[Mayer-Blackwell et al. 2021](https://doi.org/10.7554/eLife.68605)): mismatches in the CDR1, CDR2
and CDR2.5 loops (taken from the V gene) plus the CDR3 weighted three times. A beta distance of 24 or
less is about one or two similar CDR3 substitutions with the same V gene. **Siblings** never count as
neighbours: clones that share an identical CDR3 in either chain. In Parse data these are mostly one
T-cell family read with two different alpha chains.

**The tests.** Fix the primary test before you look (the default is beta TCRdist ≤ 24, `--radius`).

| Test | What it compares | Files |
|---|---|---|
| 1. Convergence (primary) | fraction of E clones with another E clone within the radius, against shuffling the E/S labels; also shuffled within TRBV gene, so V-gene usage alone cannot produce a result; repeated over radii for beta, alpha and both chains | `convergence_radius_curve.csv` (`primary` row) |
| 2. Background enrichment | per unique beta chain, neighbours in the pool against the number expected from an OLGA pre-selection repertoire ([Sethna et al. 2019](https://doi.org/10.1093/bioinformatics/btz035)); E vs S | `background_enrichment_by_beta.csv`, `background_enrichment_summary.csv` |
| 3. Alpha V agreement | of beta-neighbour pairs, the fraction that also share the alpha V gene, against random pairs with the same TRBV. The alpha chain plays no part in the beta distance, so this is independent support | `alpha_V_agreement.csv` |
| 4. Groups | clusters of clones joined by beta neighbours, with members, cell types and samples | `clusters_beta24.csv`, `edges_beta24.csv` |
| 5. Known specificities (optional) | beta neighbours in a VDJdb export you download yourself (`--reference-db vdjdb.slim.txt`, `--reference-mhc-class MHCI`) | `reference_neighbours.csv` |
| 13c. GLIPH2 (optional) | E vs S membership in significant GLIPH2 groups (Fisher p < 0.05, ≥ 3 unique CDR3b) | `gliph2/gliph2_summary.csv`, `gliph2_group_members.csv` |

`Fig_tcr_specificity` shows tests 1–3. `run_info.json` holds the counts, options and versions.

**Reading the results.**

- **A negative primary test** means the expansion as a whole is not one convergent response. It does not
  rule out a few convergent families: look at tests 2–4.
- **Background enrichment is fragile at small radii.** At radius 12 most enriched beta chains have a single
  neighbour, and their corrected q-values sit near 0.05. Counting a neighbour's dual-alpha siblings as extra
  neighbours, or drawing another OLGA sample, can move them across the line. 13b counts neighbours as
  unique beta chains, which is the conservative choice. Report the pre-set radius, and treat other radii
  as description.
- **Alpha V agreement is the strongest support.** Beta neighbours that also share TRAV far above
  random are likely real families with one specificity.
- **VDJdb neighbours are common for any public-like beta chain.** Compare E with S, never E alone.
  A hit names an antigen only when the CDR3 is very close (beta distance ≤ 12) *and* the epitope fits
  the HLA type.
- **The unit is the clone, not the patient.** With one patient, results describe that patient.
- **GLIPH2's bundled reference is human.** For mouse, pass `--refdb` with a mouse naive repertoire
  (columns `CDR3b`, `TRBV`), or use only step 13b.

**Parse V-gene names.** IMGT and tcrdist3 write `TRAV14/DV4` and `TRAV14D-3/DV8`. Parse writes
`TRAV14DV4` (human), and `TRAV14D-3-DV8` or `TRAV12-1_1` (mouse, some names with a `_1` or `_2` suffix). 13b
converts all of these. Without the conversion, every clone with one of these genes is dropped silently:
on one mouse lung data set, 158 of 1,104 clones. The log lists any V gene that is still unknown.

**Tested on.**

| Data | Clones | What was checked | Result |
|---|---|---|---|
| Synthetic (`tests/synthetic_tcr_specificity.py`) | about 370 per species | planted families found by every test; random expansion and sibling pairs not; Parse spellings; errors | 13/13 checks, in environments built by both installers (turboGliph 0.99.1, Bioconductor git commit 42bb77d) |
| Human blood, one patient, CD8 T cells, Parse WT + TCR | 697 (112 E, 285 S) | the same question answered earlier by a separate hand-written analysis | primary P = 0.35 (earlier 0.34), within TRBV 0.23 (0.24); alpha V agreement 34%, 48%, 55% (identical); VDJdb neighbours 40% vs 40% (identical); GLIPH2 7/105 vs 7/263 (identical). Background enrichment at radius 12: 4/106 vs 4/263, against 13/106 vs 10/263 earlier, which had counted neighbours' sibling clones (see above). 1.5 min, 4 CPUs |
| Mouse lung T cells, Parse WT + TCR, all samples | 5,404 | runs at this size; mouse gene names | 0 clones dropped (158 before the mouse spellings were added); 5 min, 4 CPUs, 16 GB |

**Memory.** It grows with the square of the number of clones: about 0.55 GB × (clones / 1,000)²,
measured at 16 GB for 5,400 clones. 48 GB covers about 9,000 clones (`--max-clones`, default 9000).
Above that, narrow `--cell-types` (CD8 only) or `--pool-samples`.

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
