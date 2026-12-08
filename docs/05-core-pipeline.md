# 5. The core pipeline, step by step

Load → QC → normalize → cluster → annotate. Run each step by hand once, on a
small dataset (page 4), and look at what it writes before you ever chain them
into one job (page 11). The plots are where problems show up.

> **Before you start**
> - You are in the code folder, with `$PROJECT` and `$OUT` set ([page 1](01-getting-started.md)).
> - You are in an interactive session, with `conda activate scrna` ([page 4](04-test-small-first.md)).
>   For a big dataset, use the job on [page 11](11-running-on-slurm.md) instead.
> - Your sample sheet is ready ([page 3](03-your-data.md)).
>
> You do not need to create the folders for plots and results: every script creates its own
> output folders. Only `$PROJECT/logs` must exist beforehand, and page 2 made it.

Every step reads the `.h5ad` file the previous one wrote. The *why* behind
each step is explained at more depth in
[teaching/concepts.md](../teaching/concepts.md); the validation numbers are in
[docs/reference/](reference/README.md).

---

## 00 — Load

```bash
python scripts/00_load_parse_output.py \
  --sample-dir <combined>/all-sample/DGE_filtered all-sample \
  --sample-sheet $PROJECT/samples.csv --output $OUT/00_raw.h5ad
```

Turns split-pipe's (or converted Trailmaker's) `DGE_filtered/` files into one
AnnData `.h5ad` file, joins your sample sheet, and records each cell's
sublibrary. Page 3 explains the inputs. For a single sample without a sheet:
`--sample-dir /path/to/DGE_filtered/ my_sample`.

**Check:** the printed cell and gene counts match what split-pipe reported;
`joined sample sheet columns: [...]` lists your columns.

**Optional, when split-pipe's cell calls are wrong:** if a sample has only a
few hundred cells with very high counts, run
`scripts/00a_check_cell_calls.py` on the sublibrary runs. If it flags
samples, load `all-sample/DGE_unfiltered` with one cutoff for every sample
(`--min-counts N --min-genes M`). Page 3 explains how to spot the problem and
choose the cutoff.

---

## 01 — Quality control

```bash
python scripts/01_qc_filter.py --input $OUT/00_raw.h5ad --output $OUT/01_filtered.h5ad \
  --plot-dir $OUT/qc_plots/ --species human --batch-key sample
```

| What it does | How |
|---|---|
| drops near-empty cells and genes | hard floors: ≥200 genes per cell (`--min-genes`), ≥3 cells per gene (`--min-cells`) |
| flags outliers | counts and genes more than *k* median absolute deviations from the median, either way, and mitochondrial % above it (`--mad`, default 5) — thresholds adapt to *this* dataset instead of a fixed number |
| caps mitochondrial % | a hard ceiling as a backstop (`--mt-ceiling`, default 8%) |
| removes doublets | Scrublet, run **per sample** (`--batch-key sample`) |

`--species` sets the mitochondrial gene prefix (`MT-` human, `mt-` mouse,
`MT-` dog; override with `--mt-prefix`). The script prints the genes that match.
A mitochondrial genome has 13 protein-coding genes (37 with rRNA and tRNA). If
the list has a nuclear gene that only shares the prefix, such as dog `MT-III`
(a metallothionein), remove it with `--mt-exclude MT-III`. Otherwise its counts
raise every cell's mitochondrial %, and the mito filter can remove most cells.
If QC keeps under 10% of cells, the script warns and names the filter that
removed most; if it keeps none, it stops with an error.

**Why per sample:** Scrublet assumes it is looking at one library. Pooling 24
donors into one call broke that assumption *and* ran out of memory on a
987,585-cell run even at 400 GB. Per sample fixed both.

**A warning to take seriously:** if Scrublet calls almost no doublets, its automatic threshold may
have failed (this happened on a real run), and the script says so. Doublets are then still in your
data. Look at `qc_plots/doublet_scores.png` (score histogram per sample), then choose one:

| Option | What it does |
|---|---|
| `--doublet-rate-fallback 0.06` | only in samples where Scrublet flagged under a fifth of this rate, flag the top 6% of doublet scores instead. Samples where Scrublet worked are unchanged. Set the rate from your kit's expected doublet rate for the cells loaded. |
| `--doublet-threshold 0.25` | one score cut for every sample, read off the histogram's valley |

The column `doublet_call` records which rule each cell got (`auto`, `fallback` or `manual`). Without
either option, nothing changes.

**Check `$OUT/qc_plots/qc_violin.png`:** do the flagged outliers look like a real
separate tail, or did the threshold cut through the middle of the main
population? If the latter, `--mad` is too strict for this dataset.

---

## 01b — Ambient RNA: estimate, and correct only if needed (optional)

> **Status:** tested on synthetic data with planted contamination (2%, 10%, 25%). Run in
> estimate-only mode on two real Parse datasets: human PBMC (11 samples, about 140,000 cells)
> and canine FFPE nuclei (4 samples, about 2,500 nuclei). There the two methods agreed within
> 2-fold for every sample. **Correcting has not been checked against a ground truth on real
> data**, so read the estimates before correcting anything.
>
> What the real data showed: FFPE nuclei 3–6% by both methods, removing mostly tumour genes
> from other nuclei. PBMC 4–17% (SoupX) and 4–31% (decontX, median cell), highest in samples
> made mostly of monocytes; the genes removed most were MALAT1, NEAT1, MT-RNR1/2 and monocyte
> genes (LYZ, VCAN). A per-lineage check changed that reading:
> - In lymphocytes, monocyte RNA implied 4–8% ambient in every sample, and decontX gave T
>   cells 4–10%: low and similar everywhere.
> - decontX's high values in monocyte-rich samples came from the monocytes themselves. In such
>   a sample the ambient RNA is mostly monocyte RNA, which cannot be told apart inside a
>   monocyte, so a high value there more likely reflects different monocyte states than
>   ambient RNA. Before correcting, look at `ambient_per_cell.csv` by cell type: trust the
>   estimate in cell types that are a minority of the sample, not in the dominant one.
> - Cells labelled as doublets had the highest decontX values (a useful sanity check).
> - `--soup-genes HBB HBA1 HBA2 PPBP PF4` gave 0.7–17% with no pattern. In Parse data, red
>   cells and platelets are barcoded themselves and land among the near-empty barcodes, so these
>   genes are not a clean ambient marker for blood; prefer genes of a minority cell type
>   that other cells cannot express.
>
> On 140,000 cells and 2 million unfiltered barcodes the step took 31 minutes and 18 GB of
> memory (ask for 32 GB); on 2,500 nuclei, 1 minute.

Ambient RNA is RNA from broken cells that is counted in other cells: a T cell seems to express a
macrophage or lung gene. It matters most for tissue, nuclei and FFPE samples.

**Parse is not droplet-based, and this changes what the tools mean.** In droplet methods, free
RNA floats in the buffer and every droplet takes some. In Parse's split-pool method, barcoding
happens inside fixed cells, so RNA floating free in a well is washed away. What still gets
counted is RNA from broken cells that stuck to cells or nuclei **before fixation**, during
dissociation or nuclei isolation. Round 1 barcodes the sample, so each sample has its own
contamination, and this step estimates it per sample.

| Method | How it estimates | Fit for Parse data |
|---|---|---|
| SoupX ([Young & Behjati 2020](https://doi.org/10.1093/gigascience/giaa151)) | measures the ambient profile from near-empty barcodes in `DGE_unfiltered`; one fraction (rho) per sample | built for droplets; Parse's near-empty barcodes are mostly debris and cell fragments, a stand-in for the ambient pool |
| decontX ([Yang et al. 2020](https://doi.org/10.1186/s13059-020-1950-6)) | models each cell as its own cluster's profile plus a share of the other clusters'; one fraction per cell | needs no empty barcodes; closer to "RNA from other cells stuck to this one" |

Install the two R packages once, as a job: `envs/install_ambient.sh` (its first lines give the
`sbatch` command). They go into their own small environment, `scrna-ambient`, so `scrna` is not
changed; 01b finds it by itself (or give `--rscript /path/to/Rscript`). Then estimate, which
changes nothing:

```bash
python scripts/01b_ambient_rna.py --input $OUT/01_filtered.h5ad --plot-dir $OUT/ambient_rna/ \
  --unfiltered-dir <combined>/all-sample/DGE_unfiltered
```

Without split-pipe's unfiltered folder (for example from Trailmaker), use `--methods decontx`.
SoupX uses near-empty barcodes only from the sublibraries your cells come from, so a sublibrary
you left out of the analysis does not shape the ambient profile (the output names any it left out).

**Check:**
- `ambient_rna/ambient_summary.csv` and `ambient_fraction.png`: the estimated fraction per sample from
  each method. If both are a few percent, correction will change little; skip it.
- Do the two methods agree? The script notes samples where they differ more than 3-fold. There,
  the estimate is uncertain.
- `ambient_genes_removed.csv`: the genes each method would remove most. They should be genes
  that are high in one cell type and leak into others (haemoglobin, immunoglobulin, a lung or
  tumour gene in immune cells). If they are genes the cells really express, the estimate is too
  high.
- In auto mode, SoupX's `soupx_rho_estimate_<sample>.pdf`. SoupX's automatic estimate fails on
  some samples (it needs clear marker genes; on our synthetic test it failed on some samples
  with 10–25% planted contamination). The step then records why in the `soupx_note` column,
  prints a NOTE, and still gives decontX's estimates and SoupX's for the other samples. To retry,
  lower SoupX's cutoffs (`--tfidf-min 0.5 --soup-quantile 0.75`), or give genes some cells
  cannot express (`--soup-genes`; for blood see the status note above about HBB), or a fixed
  `--rho`. `--apply soupx` refuses while any sample has no estimate.

Only if the estimates are clearly above zero, agree, and remove the right genes, correct with one
method and continue from step 02 with the new file:

```bash
python scripts/01b_ambient_rna.py --input $OUT/01_filtered.h5ad --plot-dir $OUT/ambient_rna/ \
  --unfiltered-dir <combined>/all-sample/DGE_unfiltered \
  --apply decontx --output $OUT/01b_ambient.h5ad
```

The corrected counts (rounded to whole numbers) replace `X`. The originals stay in
`layers["counts_uncorrected"]`, and the estimates are in `obs` (`soupx_rho`,
`decontx_contamination`). Pseudobulk DE (step 10) then uses the corrected counts; say so in your
methods. Step 05d is the lighter alternative: it flags likely ambient genes without changing counts.

---

## 02 — Normalize, select genes, reduce dimensions

```bash
python scripts/02_normalize_pca.py --input $OUT/01_filtered.h5ad --output $OUT/02_pca.h5ad --plot-dir $OUT/pca_plots/
```

| Step | What it does |
|---|---|
| normalize | rescales each cell to the same total (10,000), then log-transforms, so a deeply sequenced cell does not look like it expresses more of everything |
| highly variable genes | keeps the 2,000 genes that vary most (`--n-hvg`), chosen on raw counts (`seurat_v3` method) |
| scale | each gene to mean 0, variance 1, so high-expression genes do not dominate |
| PCA | compresses those genes into 50 components (`--n-pcs`) that later steps work from |

Raw counts are kept in `adata.layers["counts"]` — DE (page 9) needs them.

**Check `pca_plots/pca_elbow.png`:** variance explained should drop and then
flatten. Still falling steeply at 50 components? Real structure may be cut
off. Flat by component 10? The rest is mostly noise.

---

## 02b — Batch correction (multi-sample data)

Optional, but usually needed for real multi-sample runs — see
[page 6](06-batch-correction.md) before running it. If you run it, cluster on
its output in step 03 with `--use-rep X_pca_harmony`.

---

## 03 — Cluster

```bash
python scripts/03_cluster.py --input $OUT/02_pca.h5ad --output $OUT/03_clustered.h5ad \
  --plot-dir $OUT/cluster_plots/ --resolutions 0.2,0.4,0.6,0.8,1.0
```

Builds a nearest-neighbour graph in PCA space, groups cells with the Leiden
algorithm at several **resolutions** (each saved as a column `leiden_r0.6`
and so on), and computes a UMAP for viewing. Low resolution merges related
populations; high resolution can split one real population into noise-driven
pieces. There is no single correct resolution, which is why the script scans
several.

**Check `cluster_plots/umap_by_resolution.png`:** which resolution separates
populations you expect to differ, without fragmenting the obvious ones?

---

## 04b — Annotate cell types

```bash
python scripts/04b_better_annotation.py --input $OUT/03_clustered.h5ad --output $OUT/04b_annotated.h5ad \
  --plot-dir $OUT/marker_plots/ --resolution 0.6 --species human --markers-csv $OUT/top_markers.csv
```

Two parts: a Wilcoxon test ranks the most distinctive genes of each cluster,
then each cluster is scored against marker sets for 12 immune cell types
(human, mouse or dog marker names). A label is assigned **only when the best
score is clearly ahead of the runner-up** (`--margin`, in standard deviations);
otherwise the cluster is labelled `Ambiguous (top1 / top2)` for you to inspect.
The label column is `cell_type_v2`.

**Why 04b replaced 04:** the older `04_markers_annotation.py` always picked the
highest score, even when every score was weak. On real data at 20 clusters it
confidently labelled clusters "Platelet" because that score was merely the
*least negative*. An honest "not sure between these two" beats a confident
wrong answer.

**Check:**
- `marker_plots/marker_dotplot_fine.png`: does each label's marker set light
  up in the cluster it names? `marker_plots/umap_annotated_v2.png` shows the
  labels on the UMAP.
- `top_markers.csv` for each `Ambiguous` cluster: can you name it from its
  top genes? Page 12 and the [exercises](../teaching/exercises.md) cover this.
- The default marker sets are blood-focused. For tissue, use the lung and tumour
  panel below, or your own marker file.
- `marker_plots/marker_detection.csv`: for each marker, the highest share of
  cells detecting it in any cluster. If most of a label's markers are under
  `--min-detect` (default 2%) everywhere, the script warns: that label cannot be
  called from these data, which is common for short transcripts in nuclei and
  FFPE samples. The report does not change any label.
- On a real mouse lung dataset (2026) the blood-focused sets labelled lung
  cells as "Platelet" and "HSPC". Do not use the default panel for tissue.

### Tissue: the lung and tumour panel, or your own markers

```bash
python scripts/04b_better_annotation.py --input $OUT/03_clustered.h5ad --output $OUT/04b_annotated.h5ad \
  --plot-dir $OUT/marker_plots/ --resolution 0.6 --species mouse --panel lung_tme
# or your own markers: a CSV with columns label,gene (lines starting with # are skipped)
python scripts/04b_better_annotation.py ... --marker-file my_markers.csv
```

`--panel lung_tme` has 24 labels for lung and tumour microenvironment, in human, mouse and dog gene
names (`configs/marker_panels/lung_tme_<species>.csv`): T, NK, B and plasma cells; monocytes,
interstitial and alveolar macrophages, dendritic cells, pDCs, neutrophils, mast cells, osteoclasts;
blood and lymphatic endothelium, fibroblasts, smooth muscle or pericytes; AT1, AT2, club, ciliated,
basal and mesothelial cells; osteoblastic cells; and a cycling signature.

A tissue panel has many labels that are absent from any one sample, and scores are compared between
clusters, so an absent label can still "win" a cluster by noise. Two gates stop that (on by default
with `--panel lung_tme` or `--marker-file`, off for the blood panel): a label can only be given if
its score is above `--min-score` (0) **and** its markers are detected in at least
`--min-cluster-detect` (10%) of the cluster's cells, on average. A cluster with no eligible label is
`Ambiguous (no panel markers detected; nearest: X)`.

**Tested on** (2026, against hand labels made from each cluster's top genes):

| Data | Clusters labelled right | Cells in those clusters | Not right |
|---|---|---|---|
| Dog lung metastasis of osteosarcoma, FFPE nuclei, 18 clusters | 16 | 90% | low-count osteoblastic nuclei called Fibroblast (they share collagen genes); osteoclasts `Ambiguous (Neutrophil / Osteoclast)` |
| Mouse lung with a transplanted osteosarcoma, 17 clusters | 12 | 77% | tumour `Ambiguous (Fibroblast / Osteoblastic)`; neutrophils, alveolar macrophages and club cells `Ambiguous` with the right label as one of the two; one endothelial cluster called lymphatic, which its lymphatic markers (12 to 15% of cells, against 1% elsewhere) and step 04d both support |

Two markers were removed after this test because they are expressed outside their cell type in
tissue: VCAN (fibroblasts and tumour, not only monocytes) and MSLN (many tumours, not only
mesothelium). **A tumour cluster has no label of its own in this panel**: it is usually called after
its lineage (osteoblastic, fibroblast) or left `Ambiguous`. Use step 05e to support a tumour call.

**Dendritic cells in dog FFPE nuclei score weakly.** Of the dog panel's four dendritic-cell genes,
XCR1 is not in the dog gene annotation and CLEC10A was not detected in FFPE nuclei, so the label rests
on FLT3 and CCR7. Dendritic cells that do not make CCR7 (not migrating) then score low, and weak
genes of other labels can win: one dog group of such cells scored "B cell" (through BANK1) and
"Monocyte" (through S100A8). Before relabelling a small myeloid group as B cell or monocyte, check
FLT3 and ZBTB46 within the immune cells; KIT and IRF8 support a dendritic-cell call only together
with those, because mast cells make KIT and B cells and pDCs make IRF8. Mature dendritic cells add
CCR7, LAMP3 and CD274. Do not add ZBTB46 to the panel: in the dog nuclei it was in 58–60% of tumour
and 14–36% of endothelial, smooth muscle and fibroblast nuclei. Added as a test, it did not rescue
that group and pulled endothelial nuclei and a smooth muscle cluster towards Dendritic cell.

---

## 04c — Reference-based labels with CellTypist (optional, human immune cells)

```bash
python scripts/04c_celltypist_annotation.py --input $OUT/04b_annotated.h5ad --output $OUT/04c_celltypist.h5ad \
  --model $PROJECT/references/celltypist/data/models/Immune_All_Low.pkl --over-clustering leiden_r0.6 \
  --plot-dir $OUT/celltypist_plots
```

04b scores clusters against a hand-picked marker list. That breaks down when a
whole population shifts away from textbook markers (a strong interferon or
vaccine response, disease-skewed monocytes): on a real PBMC run most 04b labels
came out `Ambiguous`. CellTypist (Domínguez Conde et al., *Science* 2022)
instead applies models trained on large curated immune atlases to every gene of
every cell.

| Output column | Meaning |
|---|---|
| `celltypist_label` | per-cell prediction |
| `celltypist_majority` | majority vote within each cluster of `--over-clustering`, the label to use by default |
| `celltypist_conf` | confidence of the per-cell label |

The models are **human immune** atlases. Download them once, before the command above (the
script itself makes no network calls). Make the folder first, because the download needs it:

```bash
mkdir -p $PROJECT/references/celltypist
CELLTYPIST_FOLDER=$PROJECT/references/celltypist python -c "import celltypist; celltypist.models.download_models(model=['Immune_All_Low.pkl','Immune_All_High.pkl'])"
```

CellTypist saves them in a `data/models` subfolder of the folder you name, so check with
`ls $PROJECT/references/celltypist/data/models/`.

Run a second model for broad labels. Step 05 needs these:

```bash
python scripts/04c_celltypist_annotation.py --input $OUT/04c_celltypist.h5ad --output $OUT/04c_celltypist.h5ad \
  --model $PROJECT/references/celltypist/data/models/Immune_All_High.pkl --over-clustering leiden_r0.6 \
  --prefix celltypist_high --plot-dir $OUT/celltypist_plots
```

---

## 04d — Labels from a reference atlas (optional, any tissue)

```bash
python scripts/04d_reference_label_transfer.py --input $OUT/03_clustered.h5ad --output $OUT/04d_ref.h5ad \
  --reference lung_atlas.h5ad --label-col cell_type --ref-gene-col feature_name --plot-dir $OUT/ref_labels
# mouse data, human atlas: one-to-one orthologs from MGI
python scripts/04d_reference_label_transfer.py ... --orthologs HOM_MouseHumanSequence.rpt
```

Any labelled `.h5ad` with raw counts works as the reference. CELLxGENE downloads keep counts in
`.raw` and Ensembl IDs as row names: give `--ref-gene-col feature_name --label-col cell_type`.

How it works. Each of your clusters is compared with each reference cell type: average expression
on the reference's marker genes, each gene centred within its own dataset, Spearman correlation.
Centring cancels the shift between technologies (a 10x atlas against Parse data, cells against
nuclei), which moves a gene in every cell of one dataset. A cluster gets its best-matching label,
with three safeguards:

| Label | When |
|---|---|
| `Unassigned` | the best correlation is less than half the median best correlation over your clusters, **or** the label's 30 strongest markers are not high in the cluster (`marker_support` under 0.5). A tumour compared with a healthy-tissue atlas should end up here |
| `Ambiguous (A / B)` | the two best labels are closer than 3% of the median best correlation (`--min-margin`), as often happens for neighbouring subtypes (CD4 / CD8 T cells, artery / vein endothelium) |
| the label | otherwise |

Read `ref_labels/clusters_reference_labels.csv` (label, correlation, runner-up, margin,
`marker_support`) and the heatmap `cluster_label_correlation.pdf`; `agreement_with_04b.csv`
cross-tabulates with 04b when both have run. Labels are per cluster, so a cluster that mixes two
cell types gets one label: re-cluster at a finer resolution if a cluster looks mixed.

**Why not a per-cell classifier?** We first trained CellTypist on the atlas. It labelled the atlas's
own held-out cells well (94% correct), but on Parse data almost every cell came out with confidence 0:
the 10x-to-Parse shift moves every cell away from what the model learned. CellTypist 1.6.3 also cannot
train with the scikit-learn in our environment (1.9). 04c (CellTypist's own ready-made models, prediction only) is
unaffected.

| Use with care | Why |
|---|---|
| Another species | all correlations are lower, and a cell type missing from the atlas may not stand out. Check `marker_support` and the runner-up |
| A healthy atlas has no tumour | tumour clusters should be `Unassigned`; if one gets a label, check it against markers and step 05e |
| Atlas labels are the atlas's own | fine labels (e.g. "adventitial cell") may be too fine for your data; read the runner-up |

**Tested on** (2026, same hand labels as 04b; public CELLxGENE lung atlases):

| Data and atlas | Clusters labelled right | Cells in those clusters | Tumour |
|---|---|---|---|
| Mouse lung + Tabula Muris Senis lung (10x, 28 labels) | 11 of 16, plus 2 `Ambiguous` with the right label as one of the two | 73% | `Unassigned` (correct), as was the low-quality cluster |
| Dog lung (FFPE nuclei) + Krasnow human lung atlas, upper-case gene matching | 10 of 14 | 83% | 2 of 4 tumour or osteoclast clusters `Unassigned`; 2 given a normal label |
| Dog lung + Human Lung Cell Atlas core | 11 of 14 | 87% | same |

Wrong in the mouse: one blood-endothelial cluster called bronchial smooth muscle, club cells called
ciliated, and a CD8 T-cell cluster `Unassigned` (CD8 genes not strong enough). Across species
the method is right about the same share of normal cells, but it cannot be relied on to leave a tumour
unlabelled: check `marker_support`, step 04b and step 05e.

---

## 04e — Flag clusters that hide another cell type (optional)

```bash
python scripts/04e_flag_mixed_clusters.py --input $OUT/04b_annotated.h5ad --output $OUT/04e_checked.h5ad \
  --output-dir $OUT/mixed_check
# after you have looked at a flagged group's markers, relabel it:
python scripts/04e_flag_mixed_clusters.py ... --overrides $PROJECT/my_overrides.csv
```

04b gives every cluster one label. When two cell types are close in expression, Leiden can merge a
small group of one into a cluster of the other, and the cluster's label hides the group. On a dog
FFPE nuclei run, a group with no T-cell genes (no CD3E) made up 27% of a cluster labelled "T cell".
About half were mature dendritic cells (FLT3, LAMP3, CCR7 high); the other half carried B-cell genes
(PAX5, BLK, POU2AF1). A later cross-lineage check reported the whole group as T-myeloid doublets.

How it works. Each cluster with at least 40 cells (`--min-cluster`) is split again with Leiden
(`--sub-resolution 0.5`) on the existing neighbour graph. Subclusters are named `<cluster>.<n>`,
e.g. `9.1`. Each subcluster with at least 10 cells and 5% of its cluster is scored by the **mean**
of 04b's per-cell panel scores (the `score_*` columns). A group mean is much steadier than single
nuclei, whose scores are mostly noise in FFPE data. Each label belongs to a lineage (T/NK, B,
myeloid, stromal, ...). A subcluster is flagged when:

- its best label belongs to another lineage, **and**
- that label beats the best label of the cluster's own lineage by at least 0.15 (`--margin`, in
  04b's score units).

The second-best label may be the cluster's own lineage. In the dog, a group of B cells sat with
dendritic cells inside a macrophage cluster, so the group scored "B cell / Dendritic cell". The first
version of this rule also required the second label to be another lineage, and it missed that group;
`--strict-second` brings that rule back.

A flagged group can itself hold two cell types. So each flagged subcluster of 20 cells or more
(`--resplit-min`; 0 turns it off) is split once more the same way, into pieces named
`<cluster>.<n>.<m>` (e.g. `13.0.1`), and each piece is scored. In the dog, that group (`13.0`) split
into 23 dendritic cells and 17 nuclei that scored as B cells.

`Cycling` is never used, because any lineage can cycle (`--ignore-labels`). A tumour-like cluster
may contain stromal cells without a flag (`--compatible`). A cluster that 04b already called
`Ambiguous (A / B)` counts both lineages as its own.

Outputs:

| File | What |
|---|---|
| `mixed_subclusters.csv` | the flagged subclusters: size, share of the cluster, best and second label, best own-lineage label, median counts of the subcluster and of the rest of its cluster, `low_rna` |
| `subcluster_scores.csv` | every subcluster checked, flagged or not, so you can see how close the others came |
| `mixed_pieces.csv` | the pieces of each flagged subcluster, scored the same way; a piece's median counts are compared with the cluster outside its parent subcluster (the parent's own reference), so a low-RNA piece keeps the warning even when its sibling pieces are low-RNA too |
| `mixed_clusters.csv` | one row per cluster with a note, e.g. `subcluster 2.2 (50 cells, 17%) scores as B cell / Dendritic cell; split: 2.2.0 (30, B cell), 2.2.1 (20, Dendritic cell)` (from the test) |
| the `.h5ad` | obs `subcluster`, `piece` and `mixed_subcluster`; with `--overrides`, `cell_type_reviewed` |

`--overrides` is a CSV with columns `cluster,label`. A row may name a whole cluster (`9`), a
subcluster (`9.1`) or a piece (`9.1.0`); the most specific row wins. The result goes to
`cell_type_reviewed`; `cell_type_v2` is never changed. An ID that is not in the object stops the run.

For other panels or your own labels, give `--lineage-map` (CSV `label,lineage`). A label not in the
built-in table or your map is its own lineage.

| Use with care | Why |
|---|---|
| A flag is a prompt, not a verdict | read the subcluster's own top genes and doublet scores before relabelling. A flag can also mark a low-RNA group whose scores come from ambient transcripts. When a flagged subcluster has under half the median counts of the rest of its cluster, the note adds `low RNA: may be ambient signal` |
| The defaults come from one sample | tuned on one dog's FFPE nuclei (about 2,500 nuclei). `--margin` is in raw score units, so it depends on the panel and the data: read `subcluster_scores.csv` before trusting a flag or its absence |
| The best label is a pointer, not a name | in that dog, the panel's `B cell` label scored partly through BANK1, which macrophages and dendritic cells also express. The flagged group scored as "B cell / Dendritic cell" and turned out to be two groups: mature dendritic cells, and nuclei with PAX5, BLK and POU2AF1 that may be B cells or plasmacytoid DCs (CD79A/B, MS4A1 and IGHM were not detected anywhere in those data, so it stayed open). Read each piece's own markers. For a `B cell` best label, BANK1 is weak evidence (most myeloid cells there expressed it); PAX5, with BLK, POU2AF1, TNFRSF13B or CD22, is strong. If you cannot tell, label it "B cell or pDC" rather than guess |
| Per-cell ambient estimates mislead here | decontX compares each cell with its own cluster, so a real minority cell type inside a cluster also looks ambient-heavy (in the dog, the true DC subcluster read 19% against 2% for the rest). 04e uses counts for the low-RNA note, not decontX |
| A small dendritic-cell group can score as another lineage | in dog FFPE nuclei the dendritic-cell label rests on FLT3 and CCR7 (see 04b above), so dendritic cells without CCR7 can score best as `B cell` or `Monocyte`. In the dog data, one such piece scored "B cell / Monocyte" and was dendritic cells (ZBTB46, FLT3, IRF8; no PAX5). Check FLT3 and ZBTB46 (among immune cells only) before relabelling a piece |
| The flag says which lineage, not which cell type | the best label is a pointer; the subcluster's own markers decide the name |

**Tested on** a planted mouse-like dataset (`tests/synthetic_mixed_clusters.py`) with two hidden
groups that 04b does not see:

- 15% dendritic cells in a "T cell" cluster: flagged.
- B cells next to dendritic cells in a macrophage cluster: the group scores "B cell / Dendritic cell".
  The rule flags it and `--strict-second` misses it, as the first rule did in the dog. The second
  split separates the B cells.

Nothing is flagged in the clean fibroblast, dendritic-cell and B-cell clusters. Real data: the dog FFPE
run above, where both kinds of group were found.

---

## 05 / 05b — Refine labels per lineage, flag doublets, apply a curated label map (optional)

```bash
python scripts/05_refine_annotation.py --input $OUT/04c_celltypist.h5ad --outdir $OUT/refined/ \
  --broad-col celltypist_high_majority --fine-col celltypist_label --batch-key sample
python scripts/05b_apply_label_map.py --input $OUT/refined/refined.h5ad --output $OUT/final_labels.h5ad \
  --subcluster-map $PROJECT/my_subcluster_labels.csv --rescued-map $PROJECT/my_rescued_labels.csv
```

A majority vote over ~25 whole-dataset clusters merges real subtypes, gives
rare cells (plasma cells, progenitors) their neighbours' label, and labels
doublet pockets as one of their parents. **05** re-clusters each lineage (T/NK,
B/plasma, myeloid, other) on its own variable genes, labels each subcluster by
its majority CellTypist call, flags subclusters that score high for *another*
lineage's markers *and* have high doublet scores as `Doublet (A+B)`, and keeps
confident rare-type calls. It writes `subcluster_summary.csv` (size, majority
label, agreement, doublet and cross-lineage scores, top markers) for review.

**05b** then applies **your** decisions: a CSV mapping every subcluster to a
final label and broad lineage, so curated labels live in a reviewable file,
not in code. It refuses a map that does not cover every subcluster.
`configs/label_maps/example_pbmc_*.csv` are the maps from a real PBMC run, as
examples of the format and level of evidence. Write your own for your data.

---

## 05c — Score published gene programs (optional)

```bash
python scripts/05c_score_gene_programs.py --input $OUT/04b_annotated.h5ad --output $OUT/05c_programs.h5ad \
  --species mouse --summary-csv $OUT/programs_per_sample.csv --group-col condition
# Treg programs, Treg cells only:
python scripts/05c_score_gene_programs.py --input $OUT/t_cells.h5ad --output $OUT/t_programs.h5ad --species mouse \
  --subset-col cell_type --subset-values Treg --summary-csv $OUT/treg_programs_per_sample.csv
```

A label says what a cell *is*; a program score says how strongly it runs a
function. Each program is scored per cell (mean of its genes minus an
expression-matched random control set, `scanpy.tl.score_genes`), stored as
`prog_<program>`, and averaged per sample.

Built-in T-cell programs (`--programs builtin`, mouse or human symbols):
naive, effector/memory, Th1, Th2, Th17, Tfh, Tr1 (IL-10), cytotoxic,
tissue-resident, IFN response, exhaustion, progenitor-exhausted, two
activation sets, Treg resting / effector / tissue-tumour / Tfr, proliferation,
and a dissociation-stress set for QC. Or give your own CSV (`program,gene`).

| Use with care | Why |
|---|---|
| compare per sample (mouse/patient), not per cell | cells of one sample are not independent |
| check `Dissociation stress (QC)` first | heat-shock and immediate-early genes rise with tissue handling and inflate activation scores |
| a baseline "AIM" score is not an AIM assay | AIM needs antigen restimulation; `AIM-like activation` includes immediate-early genes (Cd69, Nr4a1, Egr2), so use `AIM core (no IEG)` |
| scores are relative | compare the same program across samples, not different programs with each other |

The gene choices follow T-cell reference atlases and reviews, for example
ProjecTILs (Andreatta et al., *Nat Commun* 2021,
[doi:10.1038/s41467-021-23324-4](https://doi.org/10.1038/s41467-021-23324-4)),
the pan-cancer T-cell landscape (Zheng et al., *Science* 2021,
[doi:10.1126/science.abe6474](https://doi.org/10.1126/science.abe6474)),
tissue Treg adaptation (Miragaia et al., *Immunity* 2019,
[doi:10.1016/j.immuni.2019.01.001](https://doi.org/10.1016/j.immuni.2019.01.001))
and Tr1 cells (Gagliani et al., *Nat Med* 2013,
[doi:10.1038/nm.3179](https://doi.org/10.1038/nm.3179)).

---

## 05d — Find ambient and stress genes (optional)

Two things can look like biology. **Ambient RNA:** damaged cells release RNA that ends up with other
cells, so a T cell can seem to express a macrophage gene. **Stress:** heat-shock and early-response
genes rise with handling and time on ice, so samples collected on different days can differ for that
reason alone. Nothing is removed by this step; it gives you lists and flags.

**Part 1, ambient genes.** You need a cluster of low-quality cells (low counts, no clear identity),
and a clean population in which those genes should not be expressed. Replace the cluster numbers
with your own, from `$OUT/cluster_plots` and `top_markers.csv`:

```bash
python scripts/05d_flag_ambient_stress.py --output-dir $OUT/ambient --input $OUT/04b_annotated.h5ad \
  --low-quality-col leiden_r0.6 --low-quality-values 2 \
  --reference-col leiden_r0.6 --reference-values 4 8 9
```

Read `$OUT/ambient/ambient_genes.csv`. To stop those genes shaping the clusters, go back to step 02
and add `--exclude-hvg-genes $OUT/ambient/ambient_genes.csv`, then redo the later steps.

**Part 2, flag a DE result** (after [page 9](09-differential-expression.md)):

```bash
python scripts/05d_flag_ambient_stress.py --output-dir $OUT/ambient \
  --de-table $OUT/pseudobulk_de/de_all_celltypes_combined.csv --ambient-genes $OUT/ambient/ambient_genes.csv
```

`de_flagged.csv` gains two columns, `stress_gene` and `possible_ambient`. `de_summary_counts.csv` counts
the hits left without them. If most hits in a comparison are stress genes, ask whether the groups
were handled differently before reading it as biology.

---

## 05e — Inferred copy number: is this cluster a tumour? (optional)

Tumour cells often gain or lose whole chromosomes or long pieces of them. Genes in a gained piece are
then expressed a little higher, so expression along the genome, compared with normal cells, shows the
change. This step builds that profile for each cell group and each cell. **It is inferred from RNA, not
measured from DNA:** use it to support or question a tumour label, alongside markers and morphology.

You need:

- cell-type labels (step 04b, 05 or 05b);
- the GTF of the reference you aligned to (split-pipe keeps it as `genes.gtf` in the reference folder);
- **reference groups:** cell types you are sure are normal and that form the baseline. Immune and
  endothelial cells are the usual choice; use several, so no single lineage shapes the baseline;
- **control groups:** other normal cell types that are *not* in the reference, such as fibroblasts,
  epithelial cells or smooth muscle. Every cell type differs from immune cells in its own genes, and
  that can look like copy number. The controls show how large that difference is in your data.

```bash
python scripts/05e_infer_cnv.py --input $OUT/05_labeled.h5ad --output $OUT/05e_cnv.h5ad \
  --gene-positions /path/to/split-pipe/reference/genes.gtf \
  --groupby cell_type --reference-groups "T cell" "Endothelial" "Macrophage" \
  --control-groups Fibroblast "AT2 cell" --split-col sample --plot-dir $OUT/cnv
```

Half of the reference cells form the baseline; the other half is held out as a negative control.
Each chromosome is cut into pieces of about 150 genes (`--segment-genes`), and the median change of
each piece is taken. A gained piece moves the median of all its genes; a cell type's own expression
programme moves only some genes and hardly moves the median. `cnv/cnv_group_summary.csv` has, per group:

| Column | Meaning |
|---|---|
| `shift` | spread of the piece medians: how far the group's genome-wide pattern is from the baseline |
| `noise`, `shift_p` | the same measure in pools of held-out cells **with the same total counts** (shallow pools are noisier), and whether the group is above that |
| `signal` | the shift with that noise removed |
| `fold_over_controls` | signal divided by the largest control-group signal |
| `split_r` | is the profile the same in each sample (or scroll, block, mouse) of `--split-col`? |

| `call` | Meaning |
|---|---|
| `CNV-like` | above noise, at least `--min-fold` (1.5) times the largest control, and the same across splits |
| `like control lineages` | above noise but no more than a normal cell type outside the reference: its own expression, not copy number |
| `inconsistent between splits` | large, but different between samples: check for one odd sample |
| `no signal` | not distinguishable from the held-out reference cells |
| `above noise (no control groups)` | without `--control-groups` the step cannot tell copy number from a lineage's own expression |

Each cell then gets `cnv_score`: how much of the `CNV-like` groups' profile it carries, using the
groups' cells **from the other splits** only (so a cell never scores against itself). About 1 means
as much as a typical cell of those groups; about 0 means none. `cnv_high` marks cells above the 95th
percentile of held-out reference cells, so about 5% of normal cells are `cnv_high` by construction.
`cnv_corr` is the plain correlation, which ignores strength; a high `cnv_corr` with a low `cnv_score`
means the cell's pattern resembles the tumour's in shape only. Per group: `cnv_cell_scores_by_group.csv`.
Use `--consensus-groups` to choose the groups for the cell score yourself.

| Use with care | Why |
|---|---|
| Choose controls honestly | controls must be cell types you know are normal; a control that is itself tumour hides the signal |
| Tumours without copy-number change look normal here | some tumours (and some mouse models) have few large changes; "no signal" does not mean "not tumour" |
| Cells or nuclei with few counts score lower | read `cnv_score` next to `median_counts`; the log prints how much the score follows depth in normal cells |
| `cnv_high` cells outside the tumour clusters | can be tumour cells in the wrong cluster, doublets with tumour cells, or macrophages that took up tumour RNA. Check markers and doublet scores |
| Samples from one patient are not independent | consistency across scrolls of one dog supports a call; it is not replication |

Numbered chromosomes and X are used; Y, mitochondrial and unplaced contigs are dropped
(`--chromosomes` to change). Genes are matched on gene ID when `adata.var` has `gene_id` or `gene_ids`
(the step 00 loader keeps `gene_id`), otherwise on gene name. A CSV with `gene,chrom,start` also works
in place of a GTF. The figure shows each group's profile as a 101-gene running mean (`--window`).

**Tested on** (2026, two real datasets with hand-labelled tumour clusters):

| Data | Tumour groups | Normal groups |
|---|---|---|
| Dog osteosarcoma lung metastasis, FFPE nuclei, 4 scrolls; reference immune + endothelial; controls fibroblast, pericyte, smooth muscle, AT1, AT2 | all three osteoblastic groups `CNV-like`, 2.1 to 3.1 times the largest control; same profile in all scrolls (split_r 0.79 to 0.94); median `cnv_score` 1.2 in the two main groups, 0.5 in the low-count one; 85 to 100% of nuclei `cnv_high` | osteoclasts and unresolved stromal cells `like control lineages`; every normal group 0 to 24% `cnv_high` (held-out reference 5%) |
| Mouse lung with a transplanted osteosarcoma line (8 samples); reference T, B, endothelial clusters; controls fibroblast, smooth muscle, club, two macrophage clusters | the tumour cluster is the only `CNV-like` group (2.2 times the largest control); median `cnv_score` 1.0; 80% `cnv_high` | every other cluster 0 to 4% `cnv_high` |

The first version tested whether profiles were segmental against held-out reference cells only. On
the dog nuclei it called neither tumour, because chromosomes there have about 90 usable genes, and
normal lineages differ from immune cells in a chromosome-wide way of their own. Hence the control
groups.

---

Next: [6. Batch correction (Harmony)](06-batch-correction.md)
