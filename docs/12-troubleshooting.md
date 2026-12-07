# 12. When it goes wrong

Every problem below actually happened while building this pipeline. Find the
symptom, read what it means, do what it says.

---

## First: read the log

```bash
tail -50 $PROJECT/logs/<name>-<jobid>.out
sacct -j <jobid> -X --format=JobID,State,ExitCode,Elapsed,MaxRSS
```

A job that dies **within seconds with almost no output** is almost always a
script problem — wrong path, missing argument, wrong folder — not a compute
problem. The log nearly always has the Python or R error spelled out.

---

## Jobs

| Symptom | What it means | What to do |
|---|---|---|
| `submit this job from the pipeline folder`, or `python: can't open file '.../scripts/...'` | you ran `sbatch` from the wrong folder | `cd` into the code folder, resubmit (page 11) |
| the job vanishes at once and **there is no log file** | the folder in `--output` does not exist; SLURM will not create it | `mkdir -p $PROJECT/logs`, resubmit |
| `Invalid account or account/partition combination` or `Invalid qos specification` | `--account` or `--qos` is wrong, or still has the angle brackets | find your values: `sacctmgr show assoc user=$USER format=account,qos` |
| `QOSGrpCpuLimit` in `squeue` | your group's CPU limit is in use, or the job asks for more than it allows | wait, ask for fewer CPUs (`--cpus-per-task=8`), or use the burst QoS (`<group>-b`) if you have one |
| `could not activate the conda environment` | the environment is missing, or conda looks elsewhere | run `pipeline/check_setup.sh` (page 2, step 7), which says what to do |
| `command not found: python`, or `No module named scanpy` | the environment is not active in this session | `module load conda`, then `conda activate scrna` |
| `No such file or directory`, with a path starting oddly such as `/results/x.h5ad` | a saved value such as `$OUT` is empty, because you logged out or opened a new session | set them again (page 1), and check with `echo $OUT` |
| `unrecognized arguments` with an odd word | a `\` at the end of a line is followed by a space, or a value with spaces has no quotes | remove the space; put quotes around values with spaces: `--labels "B cell"` |
| state `OUT_OF_MEMORY`, or "Killed" in the log | the job used more memory than requested | check `MaxRSS`; then see the next table before asking for more |
| `PENDING` for a long time | waiting for a free machine | normal; do not resubmit. Smaller memory/time requests start sooner |

## Running out of memory

More memory is not always the fix. Two real cases where it was not:

| Case | Real cause | Real fix |
|---|---|---|
| QC died at 400 GB on 987,585 cells | doublet detection ran on all 24 samples at once | per sample (`--batch-key sample`, the default) — correct *and* far less memory |
| CellChat died with 8 workers | each worker is a separate R process with its own copy of the data, so 8 workers ≈ 8× the memory | `--workers=1` (the default); it finished in ~1.5 h |

If a parallel job runs out of memory where a smaller one did not, try fewer
workers before asking for more memory.

---

## Installs

| Symptom | What is going on | What to do |
|---|---|---|
| `dependencies X are not available` installing an R package from GitHub | the installer looks only on CRAN; X is a Bioconductor package | install X with conda first (already done in `envs/install_r_extras.sh`) |
| a C/C++ compile fails with a linker error | the cluster's compilers lack a library the source build needs | use the precompiled conda-forge / bioconda build instead |
| `namespace X ... >= Y is required` | conda's newest build of X is older than needed | check `conda search X`; install that one from CRAN instead (done for NMF) |
| `No space left on device`, or `Disk quota exceeded`, during an install | conda is filling your home folder | page 2, step 3, then delete the partial environment with `conda env remove -n scrna` and install again |
| `No module named 'pkg_resources'` reading TCR tables | setuptools 81+ removed it; scirpy's `airr` still needs it | `setuptools<81` (pinned in `environment.yml`, or run `envs/install_tcr.slurm`) |
| `cellrank` will not install into `scrna` | CellRank needs Python ≥3.12, `scrna` is 3.11 | use the separate `scrna-traj` environment (page 2) |
| an install "succeeded" but the script fails to import | a clean exit is not proof it worked | always run the verify step on page 2 |

---

## Pipeline steps

| Symptom | Meaning | What to do |
|---|---|---|
| loader stops: `Samples with cells but no --sample-sheet row` | sheet names differ from split-pipe's sample names | copy the names exactly (case, underscores) |
| `00c` says `FLAGGED`: two sublibraries share most barcodes | the same material is in both libraries | stop and check the bench records; see page 3 |
| UMAP has small islands that are each one sample, one sublibrary and one well | a library with short inserts | `00d_check_read_structure.py` (page 3) |
| step 01 warns Scrublet called only a few doublets | its automatic threshold may have failed | look at `qc_plots/doublet_scores.png`, then rerun with `--doublet-rate-fallback` or `--doublet-threshold` (page 5) |
| step 01 stops: `QC kept 0 of N cells; most were removed by the mt filter` | a nuclear gene shares the mitochondrial prefix (dog `MT-III`), or the prefix is wrong | read the printed mitochondrial gene list; `--mt-exclude MT-III` or fix `--species` (page 5) |
| step 01 lists no mitochondrial genes for a species that should have them | the reference has no mitochondrial genome (e.g. Ensembl dog ROS_Cfam_1.0) | add it and rebuild the reference (page 3) |
| split-pipe's valid-barcode rate is low (about 50%) | many read pairs may carry an artifact sequence instead of a barcode | `00d_check_read_structure.py` with `--r2` and `--r2-window` (page 3) |
| 01b stops: `R package SoupX (or decontX) is not installed` | the optional R packages are missing, or 01b used another R | run `envs/install_ambient.sh` as a job (page 5); the line `R:` at the top of 01b's output shows which R it used |
| 01b notes `SoupX could not estimate for <sample>` (reason in `soupx_note`) | SoupX found too few clear marker genes in that sample | decontX's estimate still stands; retry SoupX with `--tfidf-min 0.5 --soup-quantile 0.75`, or `--soup-genes` with genes some cells cannot express, or `--rho` (page 5) |
| 01b stops: `Not correcting: SoupX has no estimate for ...` | `--apply soupx` with a sample SoupX could not estimate | fix that sample's SoupX estimate first, or use `--apply decontx` (page 5) |
| 01b notes SoupX and decontX differ more than 3-fold | the estimate is uncertain for that sample | do not correct on that estimate alone; check the genes each would remove (page 5) |
| 04b warns that most markers of a label are detected in under 2% of cells | the transcripts were not captured (common in nuclei and FFPE samples) | that label cannot be called from these data; use detected markers (page 5) |
| step 14 stops: `No TF has 5+ targets` | the network's species does not match the data | fetch the right one with `14a_fetch_collectri.py` (page 9) |
| step 13 stops: `No cell has a usable TCR` | no TCR cell passed step 12 | read step 12's match rate and chain-pairing report |
| `layout note ...: overlap` while saving a figure | two labels overlap | look at the figure; shorten names, or move the labels in Illustrator using the PDF (page 13) |
| some samples have only a few hundred cells, each with tens of thousands of transcripts | split-pipe's per-sample cell cutoff landed above the main population | run `00a_check_cell_calls.py`; if it flags samples, load `DGE_unfiltered` with `--min-counts`/`--min-genes` (page 3) |
| mouse data: QC removes almost nothing for mitochondria, and `0 genes matched mt-prefix 'MT-'` | species left at the human default | `--species mouse` (step 01) or `SPECIES=mouse` for `run_pipeline.slurm` |
| tissue cells (lung, tumour, stroma) labelled "Platelet" or "HSPC" by 04b | 04b's marker sets are blood-focused | read `top_markers.csv` and label those clusters yourself, or extend the marker dictionary |
| mouse TF activity: few TFs scored, or results odd | human CollecTRI used on mouse genes | fetch the mouse network: `14a_fetch_collectri.py ... --organism mouse` (page 9) |
| loader warns `DGE_unfiltered holds every barcode ... no --min-counts` | unfiltered folder loaded without a cutoff, so empty barcodes come in too | add `--min-counts N --min-genes M` (page 3) |
| about a third of genes have IDs instead of names | those genes have a blank `gene_name` in Parse's output | expected; the loader falls back to `gene_id` |
| Harmony step: `Value passed for key 'X_pca_harmony' is of incorrect shape` | harmonypy 2.0.0 is installed | the environment pins 0.0.10; reinstall it |
| many `Ambiguous (A / B)` labels | the marker sets cannot separate those clusters confidently | look at `top_markers.csv` for those clusters; for non-blood tissue, extend the marker dictionary in `04b_better_annotation.py` |
| step 12 stops: `Only N% of TCR cell ids match` | WT and TCR cell names differ (usually the sublibrary tag) | follow the option the message names (`--tcr-suffix-format`, `--strip-tcr-suffix`) |
| step 12 stops: one sublibrary `matched only N%` | TCR was combined in a different sublibrary order than WT | re-combine TCR in the WT order |
| step 12 stops: `No barcode_report.tsv next to ...` | Parse's clonotype rule needs split-pipe's barcode report beside each AIRR table | copy it from the same split-pipe folder, or `--clonotype-rule none` for tables split-pipe did not make (page 10) |
| step 12 has fewer TCR cells than before | Parse's rule now drops barcodes without a `clonotype_id` (single chain or multiplet) | expected; the summary's `n_dropped_without_clonotype_id` gives the count (page 10) |
| step 12 warns few TCR cells are in T-cell clusters | wrong cell matching, doublets, or annotation without T-cell labels | do not use the TCR results until explained |
| step 11: `SKIP '<cell type>': design ... is not estimable` | the covariate lines up exactly with the condition for that cell type | that cell type cannot be tested with this design; drop or change `--covariates` |
| step 11: `SKIP ... need >= 2 each` | fewer than 2 samples in a condition for that cell type | expected with few samples; not an error |
| step 04b with `--panel lung_tme`: a cluster is `Ambiguous (no panel markers detected; nearest: X)` | none of the panel's labels has its markers in 10% of the cluster's cells | a cell type the panel lacks, or a low-quality cluster: read its top genes; lower `--min-cluster-detect` (e.g. 0.05) for shallow nuclei (page 5) |
| step 04e flags a subcluster | its panel scores point to another lineage than its cluster's label | read the subcluster's top genes and doublet scores; if it is a real cell type, relabel it with `--overrides` (`9.1,Dendritic cell`); if the note says `low RNA: may be ambient signal`, it may be ambient-heavy nuclei rather than a cell type (page 5) |
| step 04e: a cell type you can see in the markers is not flagged | its group's best label is not another lineage by `--margin`, or the group is under 10 cells or 5% of its cluster | read `subcluster_scores.csv` for that cluster; lower `--margin` or `--min-share`; check you did not set `--strict-second` (page 5) |
| step 04e stops: `No neighbour graph` or `No cell_type_v2 or score_* columns` | the input is not 04b's output | give the `.h5ad` that 04b wrote (page 5) |
| step 04d: every cluster `Unassigned` | the atlas is from another tissue or species, or gene names do not match | check `Genes shared` in the log; give `--orthologs`; choose an atlas of the same tissue (page 5) |
| step 04d: a tumour cluster gets a normal label | something in the atlas resembles it | check `marker_support` and the runner-up; confirm with markers and step 05e (page 5) |
| step 05e: `Only N genes have positions` | the GTF is from another species or reference, or names do not match | use the `genes.gtf` from the split-pipe reference you aligned to (page 5) |
| step 05e: every group is `above noise (no control groups)` | no `--control-groups` given | add normal cell types that are not in the reference, e.g. fibroblasts (page 5) |
| step 05e calls a normal cell type `like control lineages` | its own expression differs from the reference cells as much as the controls do | expected; only `CNV-like` suggests copy-number change (page 5) |
| step 05e: `WARNING: only N chromosome pieces` | few well-expressed genes (shallow nuclei, many small chromosomes) | lower `--segment-genes`, e.g. 75, or `--min-ref-cp` (page 5) |
| step 13b: `Too few clones to compare` | the focal samples hold fewer than 3 expanded or 3 singleton clones of the chosen cell types | check `--focal-samples` and `--cell-types` against the counts in step 13; join samples from one time point (page 10) |
| step 13b: `V genes not in tcrdist3's database` | a V gene spelled in a way the converter does not know, or a pseudogene | clones with these genes are left out; if many, report the spelling so it can be added (page 10) |
| step 13b: `libstdc++` or `GLIBCXX` error on import | the job uses the system C++ library instead of the environment's | run through `pipeline/run_tcr_specificity.slurm`, which sets `LD_LIBRARY_PATH` (page 10) |
| step 13b: `would need a N x N distance matrix` | too many clones for memory | narrow `--cell-types` (e.g. CD8 only) or `--pool-samples`; or raise `--max-clones` with more memory, about 0.55 GB × (clones / 1,000)² (page 10) |
| `envs/install_tcrdist.sh` or another installer: `Bus error (core dumped)` while collecting package metadata | conda's default solver (libmamba) crashed | the installers use `--solver classic`; for your own installs add the same option |

---

## Something in the results looks wrong

Stop and check before building on it. A step that finishes but produces
nonsense is worse than one that crashes, because it looks like a result. Good
first questions: does the cell count still make sense? Do the plots for that
step look like the ones in [docs/reference/](reference/README.md)? Does the
result hold in every sample, or only when pooled?

---

Next: [13. Publication figures](13-publication-figures.md)
