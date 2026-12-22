# CLAUDE.md

This file tells Claude Code what this repository is and what to do in it. Assume
no prior context — everything you need is here or in `fourparam/`.

## What this project is

For each of the **54 GTEx v11 human tissues**, we characterise the shape of every
gene's expression-level distribution across the population of donors. Per gene we
fit a **4-parameter Gaussian** to its 40-bin expression histogram and compute a
set of shape / truncation metrics (see "Generated statistics" below). The headline
metrics are the two **truncation indices**, clg_idx and flr_idx:

- **clg_idx** (ceiling, the upper edge) — how strongly the *upper* tail is "capped". A candidate signal
  for genes whose **over**-expression is deleterious: individuals expressing past
  a ceiling are censored from the healthy population.
- **flr_idx** (floor, the lower edge) — the mirror, how strongly the *lower* tail is capped. The
  corresponding signal for **haplo**insufficiency: individuals expressing below a
  floor are censored.

> **Naming (renamed 2026-11-06).** These were called RTI and LTI until
> 2026-11-06. Old → new: `rti` → `clg_idx`, `lti` → `flr_idx`, `rti_sigma_dist`
> → `clg_z`, `lti_sigma_dist` → `flr_z`, `rti_missing` / `lti_missing` →
> `clg_missing` / `flr_missing`, `rti_lr` / `lti_lr` → `clg_lr` / `flr_lr`,
> newRTI / newLTI → `new_clg_idx` / `new_flr_idx`, oldLTI → `old_flr_idx`,
> idkLTI → `idk_flr_idx`, dRTI → `d_clg_idx`. Only headers and names changed;
> every value is byte-identical. The locked `utc/` and `d_clg_idx/` PLAN and
> RESULTS files keep the old names, with a note at the top. The browser maps
> old names in saved working sets and shared links (`LEGACY_COL`).
>
> `clg_z` is the z-score of the ceiling under the fitted curve,
> `(x_max − x0)/σ` with `σ = w/√2`: the fitted peak and width, not the sample
> `mean`/`std`. `flr_z` is `(x0 − x_min)/σ`, the floor's z-score **negated**,
> so both read "lower = more truncated".

**Exactly one of the two is non-zero for any given gene.** Both are measured
above the same baseline — the fitted curve's minimum over `[min, max]` — and for
a bell that minimum is whichever edge sits farther from the peak, so that edge
reads 0 and the nearer one carries the whole ratio. They name *which side is
closer*, and are not two independent measurements. In practice clg_idx is exactly 0
for ~96% of genes (kidney cortex) and flr_idx carries the spread, median 0.457.

**Read flr_idx beside `mean`.** The data floor is also where detection fails, and in
the excluded tables 63% of genes sit within 0.1 of the −1 cut. Spearman(`flr_z`,
`mean`) = **+0.67** in muscle skeletal, so a high flr_idx on a barely-expressed gene
is likely the detection floor rather than biology. Match on expression before
reading anything into it.

The expression matrices have already been downloaded and transformed (see
`data/`). **Your job is to generate the fourparam tables** (see "What to do").

## Layout

```
CLAUDE.md                     <- this file
fourparam/                    <- all the code (kept separate from the data)
  bhuvanfitter.py             <- the fit library (4-param Gaussian, KDE, truncated MLE + metrics); single source of truth
  normality.py                <- distribution-classification cascade + calibrated thresholds
  compute_qc.py               <- generate ONE qc table from ONE matrix (raw or excluded)
  compute_r2.py               <- add r_squared to ONE table, without refitting -> r2/
  build_r2.py                 <- publish r_squared to the browser as a fixed-width string
  append_r2_column.py         <- append r_squared as a real last column of the excluded tables
  migrate_clg_idx_flr_idx.py          <- rewrite tables into the clg_idx/flr_idx schema, no refit; --recheck audits
  stage_worm_table.py         <- publish the C. elegans table, repairing Excel-mangled gene names
  generate_fourparam.py       <- generate ONE fourparam table from ONE matrix (raw or excluded)
  generate_fourparam_adaptive_bins.py <- refit ONE tissue at the linear n-dependent bin count -> results/adaptive_bins/
  generate_fourparam_auto_bins.py     <- refit ONE tissue under Igor's Sturges/Scott/FD auto-bin rules vs 40 -> results/auto_binning/
  generate_all.py             <- driver: both tables for every tissue -> 108 tables
  run_cluster.py              <- same 108 tables, spread over several machines
  convert_gct_to_log2.py      <- (reference) raw GTEx GCT -> log2(TPM+1)-1 CSV
  download_data.py            <- (reference) how data/ was produced
  extract_genes.py            <- pull a gene set out of the tables -> one tidy CSV
  build_gene_major.py         <- re-orient outputs/ into gene_major/ shards
  build_hist_major.py         <- mirror hist/hist_max into hist_major/ shards
  build_gui_data.py           <- regenerate the browser GUI's static inputs
  make_diagrams.py            <- 5-histogram summary sheet per table -> diagrams/ + excluded_diagrams/
  make_r2_diagrams.py         <- one R^2 histogram per tissue -> r2_histograms/
  verify_hist_columns.py      <- check hist/hist_max invariants in outputs/
  backfill_hist.py            <- add hist/hist_max to an excluded table that predates them, no refit
  tailmodel.py                <- censored-left / truncated-right MLE: truncation as fraction missing (candidate clg_idx/flr_idx replacement)
  simulate_truncation.py      <- simulation harness scoring old vs new truncation metrics -> results/truncation_sim/
  compute_tailmodel.py        <- fit the tail model to ONE tissue's RAW rows -> tailmodel/ (muscle_skeletal only so far)
  compute_idk_flr_idx.py           <- idk_flr_idx (old flr_idx, 0 where the floor is the left edge), all 54 tissues + worm -> idk_flr_idx/
  build_tailmodel.py          <- publish new_clg_idx / new_flr_idx to the browser -> docs/tailmodel/ + manifest
  build_gene_type.py          <- publish GENCODE v47 gene_type to the browser -> docs/genetype/ + manifest
  build_gene_pos.py           <- publish GENCODE v47 chr/start/end to the browser -> docs/genepos/ + manifest
  build_matched_pct.py        <- expression-matched clg_pct / flr_pct, all 54 tissues -> docs/matched/ + manifest
  utc.py                      <- upper-tail compression (UTC/LTC/VAR), quantile-based, expression-adjusted -> utc/
  simulate_utc.py             <- UTC validation V1-V3 (truncation vs composition) -> utc/simulation.csv
  evaluate_utc.py             <- the locked UTC tests P1-P4, S1 (see utc/PLAN.md) -> utc/evaluation.json
  d_clg_idx_prep.py                <- per-tissue residuals (covariates + 10 PCs, robust z) for d_clg_idx, npz per tissue
  d_clg_idx_viability.py           <- d_clg_idx viability: single tissue vs donor mean on spike-ins -> d_clg_idx/viability.csv
  d_clg_idx_core.py                <- donor-level objects (mean/blup/factor) + right-truncation statistics
  d_clg_idx_bench.py               <- locked spike-in benchmark + selection rule -> d_clg_idx/bench_*, selection*.json
  d_clg_idx_final.py               <- phase 5 scoring of the chosen recipe (written, not run: nothing admissible)
  d_clg_idx_evaluate.py            <- phase 6 locked pTriplo test (written, not run)
  collins_mmc7.py             <- top-10%-of-tissues clg_idx / flr_idx (idk_flr_idx values) joined to Collins 2022 Table S7 + Spearman / partial -> results/collins_mmc7/
  tests/                      <- pytest suite: `python -m pytest tests/ -q`
data/                         <- the 54 input matrices (nothing else)
  v11_log2_<tissue>.csv.gz    <- one per tissue, already log2(TPM+1)-1 transformed
outputs/                      <- the generated tables go here (starts empty)
  v11_log2_<tissue>_fourparam.csv                              <- raw (not browsable)
  v11_log2_<tissue>_fourparam_excluded_at_or_below_-1.csv      <- excluded <= -1, +r_squared
qc/                           <- distribution class + fit-validity, joined on `gene`
  v11_log2_<tissue>_qc[_excluded_at_or_below_-1].csv
r2/                           <- r_squared alone, joined on `gene` (see "Fit quality")
idk_flr_idx/                       <- idk_flr_idx alone, joined on `gene`, every excluded table (see "Tail model")
tailmodel/                    <- tail-model fit per gene, muscle_skeletal only (see "Tail model")
utc/                          <- upper-tail compression: PLAN.md (locked before scoring), scores, evaluation
d_clg_idx/                         <- donor-level right truncation: PLAN.md (locked), benchmark, RESULTS.md
  v11_log2_<tissue>_r2[_excluded_at_or_below_-1].csv
worm/                         <- C. elegans, one table (see "Worm data")
  worm_fourparam_excluded_at_or_below_-1.csv
  worm_r2_excluded_at_or_below_-1.csv  <- r_squared alone, joined on `gene`
gene_major/                   <- the same rows re-oriented for the browser
  shard_NNNN.csv              <- 16 genes x all 54 tissues x both filters
hist_major/                   <- just hist/hist_max, sharded the same way
  shard_NNNN.csv              <- 16 genes' histograms, all 54 tissues, ~84 KB
diagrams/                     <- one 5-histogram summary sheet per RAW table
  v11_log2_<tissue>_fourparam.png
excluded_diagrams/            <- the same sheets for the EXCLUDED (<= -1) tables
  v11_log2_<tissue>_fourparam_excluded_at_or_below_-1.png
r2_histograms/                <- one R^2 histogram per tissue, excluded set
  v11_log2_<tissue>_r2_hist.png
  _overview_r2_by_tissue.png  <- all 54 on shared axes, ordered by donor count
genelists/                    <- reusable gene sets, one token per line
results/                      <- extracted gene subsets (output of extract_genes.py)
```

At the **repo root** (one level up) `docs/` holds the GitHub Pages GUI — see
"The browser GUI" below.

Requires Python with `numpy`, `pandas`, `scipy` (and `matplotlib`, imported by
`bhuvanfitter.py`).

## The data (`data/`)

Each `data/v11_log2_<tissue>.csv.gz` is a **genes-as-rows** matrix:

    Name,Description,<sample_1>,<sample_2>, ...
    ENSG00000223972.6,DDX11L1,-1.0,0.585, ...

- `Name` = versioned Ensembl gene id (the gene identifier).
- `Description` = common gene name / symbol.
- Every other column is one donor sample.

Values are already **`log2(TPM + 1) - 1`** transformed (linear TPM → log2). Under
this transform **TPM = 0 maps to exactly `-1`** (the floor, no clamping) and every
value is `>= -1`. Integer TPMs 0,1,2,3,… → −1, 0, 0.585, 1, …

## What to do (produces 108 tables)

Generate **two** fourparam tables **per tissue** — 54 tissues × 2 = **108 tables**
in `outputs/`:

```bash
cd fourparam
python generate_all.py            # both tables for all 54 tissues (skips any already written)
```

`generate_all.py` is resumable — it skips tables that already exist, so if it is
interrupted just run it again. Tune `--jobs N` for parallelism (default 8);
`--max-nfev` caps the curve-fit effort (default 2000).

### Running it across several machines (much faster)

The work is ~74.6k curve fits per table and ~7.5M in total, which is hours on
one box. `run_cluster.py` spreads the 54 tissues over several machines:

```bash
cd fourparam
python3 run_cluster.py                    # all configured nodes
python3 run_cluster.py --dry-run          # show the plan, run nothing
python3 run_cluster.py --nodes local,kup  # a subset
```

It reimplements none of the science — each node runs `generate_fourparam.py`
unchanged, so the tables match a local run. Nodes pull from a shared work queue,
so machines with different core counts and speeds each do as much as they can
and a slow or dead node just does less rather than stalling the run. Per tissue
a node receives the one `.csv.gz`, writes both tables, sends them back, then
deletes its copy. Like `generate_all.py` it is resumable, so re-running it picks
up whatever is missing.

Nodes are listed in the `NODES` table at the top of the script (an
`~/.ssh/config` host alias plus the worker count to use); `local` means this
machine, with no copying. Each remote node needs a `~/fourparam-venv` holding
`numpy`, `pandas`, `scipy` and `matplotlib` — a preflight check imports
`bhuvanfitter` and runs a real fit on every node, and drops any node that fails
instead of letting it die mid-run.

To fetch a tissue matrix that is missing from `data/` (the converted
`log2(TPM+1)−1` CSV is derived from GTEx's raw GCT):

```bash
cd fourparam
python download_data.py --tissues thyroid,whole_blood   # omit --tissues for all 54
```

To fit one tissue by hand:

```bash
cd fourparam
# raw table
python generate_fourparam.py --input ../data/v11_log2_liver.csv.gz \
    --id-col Name --name-col Description --jobs 8
# excluded (<= -1) table
python generate_fourparam.py --input ../data/v11_log2_liver.csv.gz \
    --id-col Name --name-col Description --threshold -1 --jobs 8
```

### Check the histogram columns after regenerating

```bash
cd fourparam
python verify_hist_columns.py                      # every table in outputs/
python verify_hist_columns.py --tissues uterus     # just one
```

Exits non-zero on any problem. It checks the things the browser depends on and
cannot defend itself against: uniform field counts (one stray comma in `hist`
shifts every column index after it), fixed 40-char `hist`, integer `hist_max`,
`hist` empty exactly when `n_obs = 0`, and — the one that has already bitten
once — **no histogram shipped without its `min`/`max` bin edges**.

### Backfilling `hist` into a table that predates it (`backfill_hist.py`)

```bash
cd fourparam
python backfill_hist.py                  # every excluded table without hist
python backfill_hist.py --check uterus   # recompute one that has it, compare only
```

All 54 excluded tables were generated before `hist` existed except uterus and
vagina. Rather than refit (~852 MB of push), this recomputes the histogram from
`data/` with the generator's own filter and `encode_histogram`, and splices
`hist,hist_max` in after `fit_success` as text — `r_squared` stays last, every
other field stays byte-identical. `--check uterus,vagina` reproduces all
74,628 published strings exactly, which is the proof the two paths agree.

**One field does change: blank `min` / `max` on a failed row.** The older
generator wrote them blank whenever the fit failed; the current one fills them,
because they are the histogram's bin edges and a histogram without them cannot
be drawn. The backfill fills exactly those (673,682 cells across the 52
tables), with `repr()` — the same text pandas writes — and refuses a tissue if
any `n_obs`, or any `min` / `max` that was not blank, disagrees with the matrix.
Since `min` / `max` are gene-major columns too, **rebuild `gene_major/` after a
backfill**, or the gene page reads blank bin edges for those rows.

### The two table types differ by exactly one filter

- **raw** (`v11_log2_<tissue>_fourparam.csv`): keeps **every finite** expression
  value for each gene.
- **excluded ≤ −1** (`..._fourparam_excluded_at_or_below_-1.csv`): additionally
  drops every value **at or below −1** from a gene's array *before* fitting.
  Because `log2(TPM+1)−1` hits `−1` only at TPM = 0, this removes exactly the
  **zero-expression (undetected) samples**, so a gene's `n_obs` shrinks and it may
  fall below the minimum.

Nothing else changes between the two — same fit, same handling. The excluded
tables carry one extra column, `r_squared` (see "Fit quality"); the raw ones do
not, because `r2/` was only ever computed for excluded.

> **The browser serves the excluded tables only.** `manifest.json` no longer
> lists a `raw` kind, and the *Values included* toggle is gone from both the
> results tab and the gene page — the zero-expression spike drags the fit, so
> every analysis here worked off the excluded tables anyway. The raw tables are
> still generated and still in `outputs/`, still reachable through
> `extract_genes.py --table raw`; they are simply not published to the page. A
> shared link carrying `table=raw` now opens on the excluded tables.

### Default filters (applied to BOTH table types)

These are the standard filters and are **not** specific to the excluded table.
Per gene, in order:

1. **Drop non-finite values** (NaN / inf).
2. *(excluded table only — this is the one exclusion-specific step)* drop values
   **≤ −1**.
3. **Minimum observations:** if the surviving count `n_obs < 10` (`MIN_OBS`), the
   gene is still written, as a row with `fit_success = False` and all metrics
   `NaN`. Genes are never silently dropped.
4. **Fit convergence:** if `curve_fit` fails to converge, same
   `fit_success = False` / `NaN` row.

So the **only** thing that makes an "excluded ≤ −1" table different from a "raw"
table is step 2. Everything else — the finite filter, the `MIN_OBS = 10` floor,
the failure rows, the columns — is default behaviour shared by both.

> Note on downstream analysis filters: some analyses additionally keep only
> `fit_success == True`, `0 < clg_idx < 1`, and raise the floor to
> `n_obs >= 30`. Those are **analysis-time** filters you apply when *using* a
> table — they are deliberately **not** baked into the generated tables, which
> keep every gene (with `fit_success` flags) so nothing is thrown away up front.

## Generated statistics (columns of every table)

One row per gene. Columns, in order:

| column | meaning |
|---|---|
| `gene` | Ensembl gene id (`Name`) |
| `genename` | common gene name / symbol (`Description`) |
| `y0` | fitted Gaussian baseline offset |
| `A` | fitted amplitude (peak height above baseline) |
| `x0` | fitted peak centre |
| `w` | fitted width (`w = sigma * sqrt(2)`) |
| `sumsquarevalue` | residual sum of squares of the fit (lower = better). **Unnormalised** — it tracks `n_obs` (ρ = 0.99 across tissues) and cannot compare two genes. Use `r_squared` from `r2/` for that; see "Fit quality" |
| `clg_z` | `(x_max − x0)/(w/√2)` — z-score of the **ceiling** under the fitted curve: how many σ it sits above the peak; **lower = more truncated** |
| `clg_idx` | **right height-ratio truncation index**, `f(x_max)/f(peak)` with the curve's interval-minimum subtracted from both; **bounded [0, 1]**; higher = more truncated (0 = ceiling at curve min, 1 = ceiling at peak) |
| `flr_z` | `(x0 − x_min)/(w/√2)` — the **floor**'s z-score, negated: how many σ it sits below the peak; **lower = more truncated**. The mirror of `clg_z` |
| `flr_idx` | **left height-ratio truncation index**, `f(x_min)/f(peak)` on the same baseline and the same denominator as `clg_idx`; **bounded [0, 1]** |
| `min`, `max` | min / max of the values used for the fit |
| `mean`, `std` | mean and **sample** std (ddof=1) of those values |
| `skew`, `kurt` | skewness and **Fisher excess** kurtosis (normal → 0) of those values |
| `left`, `right` | the truncation floor `x_min` / ceiling `x_max` used by the metrics (the data min / max). Blank on a `fit_success = False` row, where `min`/`max` still carry values |
| `maxheight`, `rightheight`, `leftheight` | curve height at the peak / at `x_max` / at `x_min`, above the curve's interval-minimum baseline (`clg_idx = rightheight/maxheight`, `flr_idx = leftheight/maxheight`) |
| `n_obs` | number of finite values fit (after any exclusion) |
| `fit_success` | `True` if the fit converged with `n_obs >= 10`, else `False` (metrics `NaN`) |
| `hist` | 40-character thumbnail histogram, one character per bin from `A-Za-z0-9+/` (= 0–63), each `round(count * 63 / hist_max)`. **Not analysis data** — quantised and lossy to 1/63 of the peak. Read by the browser's **gene page**, which decodes it into real bars and overlays the fitted curve on the same count axis. Not by the table's Shape cells, which draw the fitted curve alone. Empty when `n_obs = 0`. Written whenever `n_obs >= 1`, **independent of `fit_success`**, so a gene whose fit failed still shows its real distribution. Bin edges are not stored: they are `linspace(min, max, 41)`, and numpy widens a zero-width range to `[min-0.5, max+0.5]` |
| `hist_max` | exact count in the tallest bin; `0` when there is no histogram (never `NaN` — one `NaN` in the column makes pandas write every other row's value as a float) |
| `r_squared` | **excluded tables only, last column.** `1 − SSR/TSS` over the 40 bins, appended verbatim from `r2/` (`worm/` for the worm table) by `append_r2_column.py` — nothing is refit. Blank on a `fit_success = False` row. Deliberately **not** in `manifest.columns`: the browser reads the `r2/` join instead, so that the gene-major route gets it too. Read it beside `n_obs`, never alone — at 40 fixed bins `1 − R² ≈ 1.1 × bins/n`, so R² partly restates donor count |

Fitting details (in `bhuvanfitter.py`, the single source of truth): the histogram
is always **40 bins**; the curve is fit by ordinary least squares (Trust Region
Reflective) minimising the residual sum of squares; the truncation ceiling
`x_max` defaults to the gene's observed max. The `mean/std/skew/kurt` are plain
summary statistics of the (post-exclusion) values and are reported regardless of
whether the fit converged (NaN on a `fit_success=False` row).

## Bin-count sensitivity (`results/auto_binning/`, `generate_fourparam_auto_bins.py`)

Does the fixed 40 bins drive clg_idx / flr_idx? Igor Pro's three auto-bin rules
(Sturges `ceil(1 + log2 n)`; Scott width `3.49·sd·n^(-1/3)`; Freedman–Diaconis
width `2·IQR·n^(-1/3)`) are applied **per gene** to its excluded values, so
Scott and FD give a bin count per gene, not per tissue. Each rule, plus fixed 40
and the linear rule's 18, is a full refit, ~20 min per arm at `--jobs 4`;
the script is resumable per arm.

```bash
cd fourparam
python generate_fourparam_auto_bins.py \
    --input ../data/v11_log2_brain_spinal_cord_cervical_c-1.csv.gz --threshold -1 --jobs 4
```

Spinal cord (n = 204), genes with `n_obs >= 30` fit in both arms, vs 40 bins:

| arm | median bins (p5–p95) | fit_success | ρ clg_idx | ρ flr_idx | ρ clg_z | side flips |
|---|---|---|---|---|---|---|
| 18 | 18 | 53,317 | 0.997 | 0.950 | 0.961 | 0.6% |
| Sturges | 9 (5–9) | 52,266 | 0.994 | 0.877 | 0.917 | 0.8% |
| Scott | 9 (5–12) | 42,278 | 0.994 | 0.874 | 0.917 | 0.6% |
| FD | 11 (6–22) | 49,745 | 0.995 | 0.915 | 0.934 | 0.7% |

**The ceiling ranking is insensitive to bin count; the floor is not.** Scott
loses ~11k genes to fewer than 5 bins (`MIN_BINS`). Median R² rises as bins
coarsen (0.72 at 40, 0.95–0.97 at 9–11), which is the bins-per-n effect under
"Fit quality", not better fits — do not pick a rule by R².

`..._clg_idx_by_binning_...png` plots per-gene clg_idx under each rule against the
40-bin clg_idx of the same gene, for the 11,377 genes with clg_idx > 0 under any rule.
On that subset ρ is 0.964 (Sturges) to 0.987 (18); the table's higher ρ also
counts the ~30k genes at clg_idx = 0 under every rule. `..._clg_idx_hist_by_binning_...png`
is the `make_diagrams.py` clg_idx panel once per rule on a shared y axis: the shapes
match, except the spike at clg_idx = 1 (24 genes at 40 bins, 33 at 18) nearly
vanishes under Scott (3) and FD (1).

**Sample size decides where binning matters (2026-11-08).**
`..._ceiling_examples_by_binning_...png` shows three QC-passing genes with
n_obs ≥ 75 whose 40-bin clg_idx is closest to 0.05, 0.25 and 0.55 (RPL21,
TRPC1, LIAS, all n = 204) under every rule; their clg_idx moves by
0.02–0.09. `..._ceiling_scatter_by_n_...png` plots 40-bin clg_idx against
each rule for every gene, one panel per rule × n_obs band, and
`..._ceiling_agreement_by_n_...csv` summarizes it per band. Ceilings almost
only exist at high n: of fitted genes, 11,241 of 28,313 at n_obs 150–204
have clg_idx > 0, against 169 / 3 / 5 in the 10–29 / 30–74 / 75–149 bands,
because partially detected genes sit against the floor, making it the
closer edge. In the 150–204 band every rule agrees (ρ 0.96–0.99 on ceiling
genes, median |Δ| 0.006–0.013). In the 10–29 band clg_idx is noise: ρ ≈ 0
and the 90th-percentile |Δ| is ~0.99, i.e. genes jump between 0 and 1. FD
and Scott suppress most of those low-n ceilings rather than reproducing them.

## A ceiling needs every donor detected (`results/detection_gate/`, 2026-11-08)

Checked on the published 40-bin excluded tables for spinal cord (204 donors),
cerebellar hemisphere (277; v11 has 277 samples, not the 696 sometimes quoted)
and skeletal muscle (818). Share of fitted genes with `clg_idx > 0`, by how
many of the tissue's donors the gene was **not** detected in:

| undetected donors | spinal cord | cerebellar hemisphere | muscle |
|---|---|---|---|
| 0 | 60.7% | 69.2% | 18.6% |
| 1 | 4.9% | 12.4% | 1.6% |
| 2 | 2.3% | 7.0% | 0.9% |
| 3–5 | 0.8% | 3.1% | 0.4% |
| over 10% | 0.6% | 0.7% | 0.5% |

`frac_of_fitted_genes` in the CSV is each group's share of the tissue's fitted
genes: fully detected genes are 34.4% (spinal cord), 34.8% (cerebellar) and
24.0% (muscle); genes missing from more than 10% of donors are 53–66%.

**The gate is complete detection, not an absolute n_obs or a percentage.**
In absolute terms the jump sits at each tissue's own donor count (150–204 in
spinal cord, 204–300 in cerebellar, 500–818 in muscle). A gene undetected in
even one donor almost always has its floor at the detection limit:
`min <= -0.75` in 95–100% of them, against 23–27% of fully detected genes, and
then the floor is the closer edge, so `clg_idx` is 0. **For a gene with any
undetected donor, `clg_idx = 0` means "not measurable", not "no ceiling".**
It is the ceiling-side counterpart of the `idk_flr_idx` floor rule.

Among fully detected genes the share also falls with cohort size (61–69% in
the brain tissues vs 19% in muscle), consistent with a larger cohort reaching
further into the upper tail, so the observed max sits farther from the peak.
Do not compare raw `clg_idx` across tissues of different size.

## Extracting a gene set (`extract_genes.py`)

Pulls the rows for a gene set out of all 108 tables into one tidy CSV, one row
per `gene × tissue × table`, carrying every statistic column:

```bash
cd fourparam
python extract_genes.py --genes APP SNCA "ALDH*" -o ../results/genes.csv
python extract_genes.py --genes-file ../genelists/adh_aldh_plus.txt -o ../results/out.csv
python extract_genes.py --genes "ADH*" --tissues liver,lung --table raw -o out.csv
```

Tokens may be gene symbols, Ensembl ids, or globs (matched against symbols first,
then ids). **Ensembl versions are always stripped before matching** — GTEx bumps
the `.NN` suffix between releases, so an id list written against an older
annotation (`ENSG00000142192.20`) still resolves against these tables (`.22`).
Matching the full versioned string would silently return nothing, which is the
single easiest way to get a wrong answer here.

Each query token is reported as resolved (with what it hit) or `NOT FOUND`, so a
typo or an absent symbol is loud rather than quietly empty.

## Distribution sheets (`diagrams/`, `excluded_diagrams/`, `make_diagrams.py`)

One PNG per table — 54 tissues × 2 filters = **108 sheets, 540 histograms** —
covering `clg_idx`, `flr_idx`, `sumsquarevalue`, `mean`, `std`, `clg_z` and
`flr_z` over the genes in that table, plus a panel stating what was
excluded. Seven metric panels plus the info panel, laid out 2 x 4. File names mirror the table names, so a sheet sorts next to its
source.

**The two filters go to two directories** — raw sheets to `diagrams/`, excluded
(`<= -1`) sheets to `excluded_diagrams/`. They answer different questions and are
almost never read side by side; in one flat folder of 108 the pairs interleave
alphabetically and neither set can be skimmed. Routing is by the source table's
own filename suffix, not by the display label, so rewording a title cannot
silently relocate files. Override with `--diagrams` / `--excluded-diagrams`.

```bash
cd fourparam
python make_diagrams.py                 # all 108, skips existing
python make_diagrams.py --tissues liver --force
```

Only `fit_success == True` rows with a finite value are histogrammed, and the
dropped counts are printed on the sheet rather than silently omitted.

**The axis rules are per-metric on purpose** — these five columns do not share a
shape, so one rule cannot serve them all. Do not "simplify" them to a common
linear axis; each choice is load-bearing:

- `clg_idx` / `flr_idx` are bounded [0, 1] and violently zero-inflated (~91% of liver
  genes sit at exactly 0 for `clg_idx`; `flr_idx` is the zeroed side for the rest).
  Fixed [0, 1] domain with a **log count axis**; on a linear one the panel is a
  single bar and the tail is invisible. Both sides share the rule.
- `clg_z` / `flr_z` span ~6 orders of magnitude either side of zero
  (degenerate fits with `w ≈ 1e-4` reach 1e5 while the meaningful range is single
  digits). **Symlog x**, linear within ±1, with symlog-spaced bins. Nothing is
  clipped — no linear window shows the bulk without hiding ~10% of the genes.
- `sumsquarevalue`, `mean`, `std` get an adaptive linear window: the narrower of
  the 6×IQR fences and the p0.5–p99.5 span that hides ≤ 2%, falling back to
  whichever hides less. The hidden count is stamped on the panel.

## Distribution QC (`qc/`, `compute_qc.py`, `normality.py`)

Answers two questions the fourparam tables cannot: **is this gene's distribution
even Gaussian**, and **is this particular fit usable**. One row per gene, joined
to `outputs/` on `gene`.

```bash
cd fourparam
python compute_qc.py --input ../data/v11_log2_kidney_cortex.csv.gz \
    --id-col Name --name-col Description --jobs 8              # raw
python compute_qc.py --input ../data/v11_log2_kidney_cortex.csv.gz \
    --id-col Name --name-col Description --threshold -1 --jobs 8  # excluded
```

Skips existing output unless `--force`. ~16 MB and a few minutes per table.

**This deliberately does not add columns to `outputs/`.** Those tables are
mirrored into 4,665 gene_major shards, pinned by four hardcoded column lists,
and carry a byte-identity guarantee with `extract_genes.py`. A separate table
joined on `gene` costs none of that.

### The cascade (`normality.py`)

One p-value is not an answer, because "not normal" covers zero-inflation,
bimodality, right skew and right-truncation, and only the last is this project's
hypothesis. Each stage only sees what survives the one before:

```mermaid
flowchart TD
    S["one gene's finite values"] --> G1{"stage 0 &middot; support<br/>&ge;20% of donors at the floor?"}
    G1 -->|yes| Z(["zero_inflated"])
    G1 -->|no| G2{"stage 0 &middot; sample size<br/>fewer than 20 values left?"}
    G2 -->|yes| U(["undetermined"])
    G2 -->|no| G3{"stage 1 &middot; shape<br/>more than one KDE mode?"}
    G3 -->|yes| M(["multimodal"])
    G3 -->|no| G4{"stages 3+4 &middot; truncation<br/>leans LEFT past the null skew band<br/><b>AND</b> d_aic &gt; calibrated threshold"}
    G4 -->|both| T(["right_truncated"])
    G4 -->|not both| G5{"stage 3 &middot; direction<br/>leans RIGHT past the band?"}
    G5 -->|yes| RS(["right_skewed"])
    G5 -->|no| G6{"stage 2 &middot; normality<br/>fails Shapiro-Wilk, BH-corrected?"}
    G6 -->|yes| NN(["non_normal"])
    G6 -->|no| N(["normal"])

    classDef hot stroke:#c0402b,stroke-width:2px,color:#c0402b
    classDef good stroke:#2f6f4f,stroke-width:2px,color:#2f6f4f
    class G4,T hot
    class N good
```

Falling through means "still a candidate"; branching right ends the test. The
**order is load-bearing** — a bimodal gene is also non-normal and also skewed, so
asking in a different sequence would give it a different, less informative label.

| stage | function | rules out |
|---|---|---|
| 0 | `classify_support` | ≥20% of donors at the −1 floor — a spike plus a smear, not a failed Gaussian |
| 1 | `count_modes` | >1 KDE mode (reuses `gene_peaks`) — wants a mixture, not a truncated Gaussian |
| 2 | `run_tests` | Shapiro–Wilk, D'Agostino–Pearson, Anderson–Darling |
| 3 | skew direction | right-truncation removes the **upper** tail, so it makes skew **negative** |
| 4 | `fit_truncated` + `calibrate_null` | truncated-Gaussian MLE vs plain Gaussian, against a simulated null |
| 5 | `classify` | one `dist_class` label |

**Kolmogorov–Smirnov is deliberately absent** — against parameters estimated from
the same sample its null distribution is wrong, and Lilliefors is still weaker
than Shapiro–Wilk here.

**`FLOOR` is −0.75, but the excluded table cuts at −1.0, and that gap is
deliberate.** Values in `(−1, −0.75]` survive the exclusion filter and still
count toward `frac_at_floor`, so 59.6% of genes stay `zero_inflated` in the
excluded kidney-cortex table. That is correct, not a leak: the band maps to
`0 < TPM ≤ 0.19`, which is trace expression, and a gene made up of it is no more
Gaussian than one made of exact zeros. It matches `has_minus_one_peak` in the
notebook. Genes where *every* donor was at TPM=0 come back `undetermined`
(n_obs = 0 after filtering), which is 14.1% of the excluded table.

### `calibrate_null` is the load-bearing piece — do not replace it with a constant

The truncation point is fixed at the **observed maximum**, which is
data-dependent and therefore biased toward the truncated model. Measured against
2,000 samples drawn from a true Gaussian at n=104:

```
dAIC > 2      fires on 41.4% of genuinely normal data   <-- unusable
dAIC > 5.87   is the calibrated 95th percentile          <-- correct at n=104
skew noise    +/-0.37 at n=104                           <-- |skew| below this is nothing
```

So `d_aic` and `skew` are **always** judged against `calibrate_null(n)`, never a
literal. `d_aic` is a likelihood ratio between two location-scale families and
`skew` is standardised, so both are scale-free — one calibration per sample size
serves every gene in a tissue, and it is `lru_cache`d for exactly that reason.
`tests/test_normality.py` pins both the ~5% flag rate on held-out null data and
the fact that the naive threshold is wrong.

**Power is the real limit.** At n=104 a ceiling at 0.5σ or 1σ is detectable; at
2σ or 3σ it is not, because too little mass is missing to see. Read a null result
in a small tissue as "underpowered", not "no truncation". Kidney cortex has 104
donors and ranks 49th of 54; muscle skeletal has 818.

### QC gates are absolute, not percentile-based

A percentile rule flags a fixed fraction however good the fits are. These are
derived quantities with meaning, so they get real thresholds:

| gate | keep | catches (kidney cortex, raw) |
|---|---|---|
| `sigma_span_ratio = (abs(w)/√2)/(max−min)` | 0.05 – 1.0 | **~25%** collapsed spikes below, **3.3%** APP-mode above |
| `x0_in_range` | `x0` ∈ `[min, max]` | **23.5%** — peak never observed |
| `n_obs` | ≥ 30 | thin excluded-table rows |
| `frac_at_floor` | < 0.20 | **63%** zero-inflated |

Two opposite degeneracies both report `fit_success = True`: `w → 0` collapses the
Gaussian onto one bin (DDX11L1: `w ≈ 1e-6`, `sigma_dist = −17,676`), and `w → ∞`
fits a shallow slice off the top of an enormous one (APP: `w = 22.7`, σ = 16.0
against a 3.95-unit span, `sigma_dist = 0.124` reading as maximal truncation).
Neither is biology.

**`r_squared` replaces `sumsquarevalue` for within-tissue comparison** — it now ships for all 54 excluded tables in `r2/`, and in the browser; see "Fit quality". The
stored SSR is unnormalised — it scales with n and peak height, so p50 = 58 says
nothing about whether one fit is good.

R² is **not** a monotone function of SSE. `R² = 1 − SSR/TSS`, and TSS grows faster
with donor count than SSR does (muscle: `TSS ~ n_obs^1.82` against `SSE ~ n_obs^1.20`),
so across genes the two need not even agree in sign: Spearman(SSE, R²) has median
**+0.37** over the 54 excluded tables and ranges **−0.60 to +0.52**. In muscle it is
**+0.45** — higher SSE goes with *better* R².

Measured values are high, not low — median R² over the 54 excluded tables is **0.816**:

| tissue | donors | median R² |
|---|---|---|
| `kidney_medulla` | 11 | 0.21 |
| `cervix_endocervix` | 23 | 0.23 |
| `adrenal_gland` | 295 | 0.85 |
| `muscle_skeletal` | 818 | 0.91 |

**So R² does not make tissues comparable.** Spearman(donor count, median R²) = **0.975**;
R² = 0.85 is unremarkable in adrenal gland and would be extraordinary in kidney medulla.
It reduces the donor-count dependence rather than removing it — median ρ(`n_obs`, SSE)
= **+0.82** falls only to ρ(`n_obs`, R²) = **+0.60**. Use it to rank genes *within* a
tissue, and compare across tissues by percentile-within-tissue, never by raw R².

### What the first two tissues actually showed — read this before trusting a candidate list

Judge the `right_truncated` rate against the **joint** null of the compound rule
(skew below the band **and** `d_aic` past the threshold). The two criteria are
positively correlated — left skew is exactly what makes the truncated model fit
better — so the joint rate is nowhere near `0.05 x 0.05`. Measured by simulation:
**2.00% at n=104**, **0.67% at n=818**.

| tissue | n | observed (of testable) | joint null | vs chance |
|---|---|---|---|---|
| kidney_cortex | 104 | 0.59% (111/18,819) | 2.00% | **0.29x** |
| muscle_skeletal | 818 | 2.08% (5,000-gene sample) | 0.67% | **3.10x** |

**Power was the limiting factor, and the plan's suspicion was right.** At n=104
there is no excess at all. At n=818 there is a real one, three times chance.
Do not read a null result in a small tissue as absence of truncation — 20 of the
54 tissues have n < 200.

**But the excess is very likely compositional, not lethality.** The candidates
are each tissue's own highly-expressed identity genes, and the two lists do not
overlap at all:

```
kidney_cortex    NPHS2 NPHS1 WT1 SLC22A6 SLC22A8 SLC5A2 SLC6A19 SLC13A3 ANPEP + 11 MT-*
muscle_skeletal  ATP2A1 TNNC1 CASQ2 MYOM3 FHL1 SPEG PPP1R3C RCAN2 TMEM143
```

Both sit at the **92nd-93rd percentile of expression** in their tissue, and MT
genes are **60x enriched** among kidney-cortex candidates (10% vs 0.17%).

Donor-to-donor variation in tissue composition and RNA quality produces exactly
this: a biopsy with less pure cortex has less podocyte and tubule signal, a
degraded sample has less mitochondrial content, and either drags a subset of
donors downward into a long **left** tail. Sample heterogeneity and a biological
expression ceiling are indistinguishable to this statistic.

A dosage-lethality signal should be at least partly **shared** across tissues,
since dosage-sensitive genes tend to be broadly dosage-sensitive. Getting each
tissue's own marker genes back instead is the signature of an artefact.

**Before treating any of these as biology**, regress the candidates against GTEx
sample covariates (RIN, ischemic time, `SMTSISCH`) or a cell-type deconvolution,
and check whether the left tail survives. Those covariates are not in this repo —
they come from the GTEx sample attributes file.

### `dist_class` values

`zero_inflated` · `multimodal` · `right_truncated` · `right_skewed` ·
`non_normal` · `normal` · `undetermined`

`right_truncated` requires **both** skew below the null band and `d_aic` past the
calibrated threshold. Either alone is common noise.

## Tail model: truncation as fraction missing (`tailmodel.py`, `simulate_truncation.py`)

A candidate replacement for clg_idx / flr_idx. **Run on muscle_skeletal only**, as a
side-car in `tailmodel/` joined on `gene` (not in `outputs/`, for the same
reasons as `qc/` and `r2/`). It exists because both indices turned out to
measure expression level rather than truncation (see "Read flr_idx beside `mean`"
above).

The two edges of a gene's distribution are lost in different ways, and the
model treats each one the way it actually happened:

- **Left = censoring.** Donors at TPM = 0 (exactly −1) exist, and we know how
  many there are. They enter the likelihood as `n_cens · log Φ((−1 − μ)/σ)`. This
  is why `fit_tail_model` takes the **raw** row, not the excluded one: the
  censored count is the information the excluded tables throw away.
- **Right = truncation** at `x_max`. Donors past it are absent, and every donor
  pays `−log Φ((x_max − μ)/σ)`.

Outputs are `clg_missing = 1 − Φ((x_max − μ)/σ)`, the estimated fraction of the
population missing above the ceiling, and `flr_missing`, its mirror below
`x_min`. **`flr_missing` is NaN whenever any donor is censored.** Left truncation
cannot be told apart from the detection limit there, so the answer is "unknown",
not 0. `clg_lr` / `flr_lr` are the likelihood-ratio gains for truncating each side.

```bash
cd fourparam
python simulate_truncation.py              # 168 cells x 200 reps, ~7 min on 11 workers
python simulate_truncation.py --reps 40 --n 300
```

Simulated with latent σ = 1, μ from −1.5 to 3 (≈69% to 0% of donors censored),
n ∈ {100, 300, 800}, and the cut 0.5/1/2σ from the mean, the numbers were:

| check | old `clg_idx` / `flr_idx` | new `clg_missing` / `flr_missing` |
|---|---|---|
| untruncated low- vs high-expression gene (ideal AUC 0.5) | `flr_idx` **0.86–1.00**, `clg_idx` **0.28–0.30** | `clg_missing` **0.44–0.53** |
| power, 1σ right cut, μ ≤ −0.5 | `clg_idx` 0.50–0.61 (blind) | 0.96–1.00 |
| missing fraction recovered (n=800, true 15.9%) | n/a | 16.0–18.4% |
| left-skewed but **untruncated** read as truncated | `clg_z` 0.57–1.00 | **0.68–1.00** |

**The last row is the open problem.** A naturally short tail (left skew) and a
cut tail look the same to any Gaussian tail model, and the new metric is fooled
at least as much as the old one. Do not read `clg_missing` as lethality
without a skew-robust check (e.g. a generalized-Pareto tail-shape fit) or the
covariate regression described under "What the first two tissues actually
showed".

Both cut points sit at the observed extremes, so under a true Gaussian of N
donors the expected `clg_missing` is about `1/(N+1)`, not 0. Judge it against a
simulated null at the same N, as with `d_aic`.

### Real data: muscle skeletal (`tailmodel/`, `compute_tailmodel.py`)

```bash
cd fourparam
python compute_tailmodel.py --input ../data/v11_log2_muscle_skeletal.csv.gz   # ~9 min
python compute_idk_flr_idx.py --tissue muscle_skeletal
python build_tailmodel.py
```

**Read the metrics only where `usable` is True.** The first real run exposed a
degeneracy the simulation never hit: a gene with ~800 of 818 donors at the
floor and a handful detected "fits" as the lower sliver of an enormous
distribution (μ ≈ 10⁵) with almost all of it missing, so `clg_missing` = 1.0.
The whole top of the ranking was such genes. `usable` adds the QC-gate analogs:
≥ 30 detected donors, `mu <= x_max` (the `x0_in_range` analog), and
`sigma <= x_max − lower edge` (the `sigma_span_ratio` analog).

| | genes |
|---|---|
| total | 74,628 |
| fit converged | 61,729 |
| `usable` | **49,560** |
| `usable` with a defined `flr_missing` (no donor censored) | 14,660 |

**The expression confound is reduced, not gone.** Spearman(`clg_missing`, `mu`)
= −0.06, but `mu` is the model's own latent mean. Against observed expression
(the excluded table's `mean`) it is **+0.26** (old `clg_idx`: +0.36). It tracks
left skew harder than the old index does: Spearman with `skew` is **−0.55**
(old: −0.39). The top `clg_missing` genes are ACTA1, MYL3, MYH7, TPM3, TNNI1,
MYH1 (fiber type), KDM5D, DDX3Y (Y-linked: sex) and FKBP5, PDK4
(stress/fasting response). That is composition, sex and agonal state, exactly
the skew problem above, **not** lethality.

**Validation in muscle (2026-10-10): new_clg_idx does not identify dosage-sensitive
genes, and on matched controls it points the wrong way.** On 49,434 genes where
both indices exist, 1:1 matched on `mean` (caliper 0.1, matched expression AUC
0.50), AUC = P(positive reads more truncated), 95% bootstrap CI:

| positives vs negatives | n pairs | old `clg_idx` | `clg_missing` |
|---|---|---|---|
| OMIM over-expression (51) vs pTriplo ≤ 0.10 | 49 | 0.558 [0.48–0.63] | 0.464 [0.38–0.54] |
| pTriplo ≥ 0.94 vs pTriplo ≤ 0.10 | 551 | 0.505 [0.49–0.52] | **0.455 [0.43–0.48]** |
| pTriplo ≥ 0.94 vs duplication-tolerant | 323 | 0.511 [0.49–0.53] | **0.413 [0.38–0.44]** |
| DECIPHER vs duplication-tolerant | 112 | 0.500 [0.46–0.54] | 0.437 [0.39–0.49] |

Unmatched, both look predictive (`clg_missing` up to 0.74), but only because the
positives are more highly expressed (expression alone: AUC 0.73–0.85). After
matching, old `clg_idx` is at chance and `clg_missing` is **below** it, because
tolerant genes are slightly *more* left-skewed than matched sensitive ones
(left-skew AUC 0.46–0.48), and `clg_missing` is mostly a left-skew detector.
Partial Spearman with continuous pTriplo, controlling for expression: old +0.01,
new −0.03. The canonical duplication-syndrome genes (PMP22, LMNB1, SNCA, PLP1,
MECP2, APP, DYRK1A, RAI1) all read ≤ 0.009.

**Removing donor covariates does not uncover a signal (2026-10-10).** Per gene,
OLS on detected donors removed sex, age, Hardy scale, RIN, ischemic time and
exonic rate (GTEx v11 `SampleAttributesDS` / `SubjectPhenotypesDS`), then
optionally the top 10 expression PCs; both indices were refit. Censored donors
stayed at −1, which approximates their shifted censoring point. The adjustment
works: fiber-type genes leave the top of `clg_missing`, and its correlation with
expression falls from +0.26 to +0.14 (known covariates) and +0.07 (+PCs). But
on matched controls `clg_missing` moves further **below** chance (pTriplo ≥ 0.94
vs duplication-tolerant: 0.413 → 0.378 → 0.377), and old `clg_idx` drifts below too
with PCs (0.475). Partial correlation with pTriplo controlling for expression:
`clg_missing` −0.03 → −0.05 → −0.08. The new top hits are pseudogenes
(RPS28P7, GPX1P1, UQCRFS1P1) and Y-linked genes detected only in males
(TXLNGY), i.e. mapping and censoring artifacts. In muscle, neither index carries
a dosage-sensitivity signal, with or without covariate adjustment. Analysis
scripts were run from a session scratchpad and are not in the repo.

### `idk_flr_idx` (`idk_flr_idx/`, `compute_idk_flr_idx.py`) -- all 54 tissues

```bash
cd fourparam
python compute_idk_flr_idx.py --all            # 54 excluded tables, ~25 s, nothing refit
```

The old 4-parameter flr_idx, **forced to 0 where the gene's left edge is the
detection floor**: smallest detected value (`min` in the excluded table)
≤ −0.75, which is TPM ≤ 0.19, the same `FLOOR` as `normality.py`. Otherwise it
equals `flr_idx`, **copied as text** so it is byte-identical to the table; a failed
fit is blank. Not part of the tail model and independent of `usable`.

`idk_flr_idx/v11_log2_<tissue>_idk_flr_idx_excluded_at_or_below_-1.csv` is `gene,idk_flr_idx`
for every gene of every excluded table, ~85 MB in all. Across the 54 tissues:
3,032,717 defined, **2,106,146 (69.4%) forced to 0** by the rule, 386,026
non-zero.

Muscle: 61,172 defined. The floor rule covers **49,308 (80.6%)**; another 2,813
already had `flr_idx` exactly 0 (the shared clg_idx/flr_idx baseline), so 52,121 read 0 in
total and 9,051 are non-zero. The cut sits on a plateau (72.7% at −0.9, 80.6% at
−0.75, 84.1% at −0.5), but
zeroing is itself expression-dependent: median mean expression is −0.86 for
zeroed genes vs 2.24 for kept. So score `idk_flr_idx` on expression-matched controls
only. A marginal comparison rewards the rule. Genes just above the cut
(min ≈ −0.7, mostly small RNAs and pseudogenes) still carry `flr_idx` = 1.

**Worm** (`python compute_idk_flr_idx.py --worm` →
`idk_flr_idx/worm_idk_flr_idx_excluded_at_or_below_-1.csv`, per transcript, same rule):
25,819 defined, 8,807 forced to 0 by the floor rule, 19,960 read 0 in all
(11,153 already had `flr_idx` = 0), 5,859 non-zero. The cut is **not** on a
plateau there (31.8% of transcripts at −0.9, 41.4% at −0.75, 48.9% at −0.5).
Unlike human, old `flr_idx` falls with expression in worm (Spearman with `mean`
−0.71); idk_flr_idx is +0.15. The browser's Worm tab computes it from the row on
load (same `IDK_FLOOR`, text-identical to the side-car on all 25,849 rows) and
shows it as **flr_idx** beside old_flr_idx; the worm CSV export renames headers like the
human ones (`flr_idx` → `old_flr_idx`, appended idk_flr_idx → `flr_idx`, last column).

### In the browser

**idk_flr_idx** is shown for **every tissue** and needs no file: the page computes
it from the loaded row's own `min` and `flr_idx` (`idkFlrIdxText()`, cut-off
`IDK_FLOOR`), which both load routes carry. It yields the same text as
`idk_flr_idx/` -- verified against all 1,389 rows of a tissue-major thyroid load and
a gene-major load across three tissues, zero mismatches -- and
`tests/test_idk_flr_idx.py` fails if `IDK_FLOOR` and `compute_idk_flr_idx.FLOOR_CUT` ever
drift apart.

**new_clg_idx / new_flr_idx** come from `build_tailmodel.py`, which writes
`docs/tailmodel/<stem>.txt`: two `%7.5f` fields per gene (`clg_missing`,
`flr_missing`), 14 characters, in `genes.tsv` order, plus a `manifest.tailmodel`
block (`build_gui_data.py` carries it over via `PATCHED_BLOCKS`). Both are
blanked unless `usable`. They are virtual columns (`TAIL_COLS`, joined by gene
index exactly like R²) that appear only when a loaded tissue has a tailmodel
file, and show "—" with a reason for any other row.

Both CSV exports append `clg_missing,flr_missing,idk_flr_idx` (then `gene_type`, then `n_excluded`) after `r_squared`, so
every earlier column keeps its position.

## Donor-level right truncation (`d_clg_idx/`, `d_clg_idx_*.py`)

An attempt at the best possible right-truncation score, using every tissue
at once. Full design in `d_clg_idx/PLAN.md` (locked before the benchmark), outcome
in `d_clg_idx/RESULTS.md`.

Truncation acts on a donor's shared latent level, and one tissue sees that
level through heavy tissue-specific noise (median ICC 0.13). A 10% latent cut
is detected in 2% of genes from one tissue and 50% from the donor mean. So
d_clg_idx scores the donor-level mean / BLUP / factor of residual expression
(covariates + 10 PCs removed) with tail statistics, calibrated by kNN on
(expression, ICC, donor count), and is chosen on spike-ins in 3,897 real
genes with no dosage labels.

**Result (2026-10-14): no candidate is admissible.** Truncation is detectable
(AUC 0.62–0.70 for a 5–10% cut, 0.91–0.99 for a hard ceiling), and
calibration removes the level/reliability confound (|ρ| ≤ 0.03). But every
statistic reads natural left skew as truncation, even at realistic strength
(AUC 0.62–0.90). Measurement noise turns a ceiling into a smoothly compressed
tail, which is what skew is. The closest candidate, `blup.xi_pwm`, ignores
composition, outliers and donor loss but not skew. The final scoring and
biology test were therefore not run.

```bash
cd fourparam
python d_clg_idx_prep.py --meta <GTEx v11 annotations dir> --out <dir> --no-raw   # ~900 MB
python d_clg_idx_bench.py --prep <dir>                  # 4 workers, checkpointed, ~1.5 h
python d_clg_idx_bench.py --prep <dir> --realistic      # realistic-strength confounds
```

Memory: use ≤ 4 workers on a 16 GB machine. A 10-worker run was killed by
the OS memory guard.

## Worm data (`worm/`, `stage_worm_table.py`)

A second organism, not a 55th tissue. One *C. elegans* fourparam table,
25,849 transcripts, `n_obs` up to 207 (exactly 207 on 16,723), produced by the same
4-parameter fit over the same 40 bins — so every statistic column means exactly
what it means for a GTEx tissue.

```bash
cd fourparam
python stage_worm_table.py --source <the table as handed over>   # -> worm/
```

**It lives in `worm/`, deliberately not in `outputs/`.** Every script in the
tissue pipeline globs `outputs/` for `*_fourparam*.csv`; dropping a second
organism in there would sweep it into `build_gene_major.py`, the manifest's
`tissues` list and `append_r2_column.py --all` as though it were a tissue.

**Its schema differs by one column.** `gene` is a per-transcript id
(`w233_K04G2.8a.1`), and an extra `wormbasegeneid` (`WBGene00000156`) sits
between `gene` and `genename`. `genename` is *not* unique — 9,755 rows share a
name with another, because isoforms of one gene carry it.

**Gene subsets** (`genelists/worm_*.txt`, `manifest.worm.genesets`). The tab
carries one button per curated subset — the 51 worm orthologs of human HSA21
genes from the notebook's `genes_of_interest.json`, split by phenotype (mcOE
any / dev / behavior, LOF any / dev / behavior, no phenotype). **The worm gene
box works like the v11 one** (`wormSelected`, `renderWormChips`,
`addWormGeneList`): type-ahead chips, a pasted or typed list, and subset
buttons that each **add** to the genes already chosen, exactly like the human
control sets. An empty box means every gene. One chip is one transcript (one
row). Matching is exact and case-insensitive against `gene`,
`wormbasegeneid` or `genename` (`wormIdIndex`), so a gene name or WormBase id
adds every isoform and a transcript id exactly one row; unrecognized tokens
are reported in `wormGeneWarn`. There is no Load button: the whole table is
already fetched, so every change applies at once, and the column filters,
summary strip, sort and CSV export all follow the selection. The
published sets are transcript ids, because that is what the curated list chose.
`build_gui_data.py` copies them into `docs/genelists/` and publishes each set's
row count; to add one, drop a file in `genelists/` and add it to
`WORM_GENESETS`. Two transcripts appear twice in `worm_hsa21_all` (one worm
gene, two human orthologs), so it is 103 lines and 93 rows.

**Excel had eaten eleven gene names.** `mar-1` … `mar-6`, `apr-1`, `jun-1`,
`sep-1`, `oct-1`, `oct-2` are month abbreviations, and the table arrived with
them as `2025-04-01 00:00:00` — 24 rows across those 11 names. `stage_worm_table.py`
reverses it on the way in (month number → abbreviation, day → suffix, which is
unambiguous) and prints every rewrite. Only `genename` is touched, so each one
is checkable against the untouched `wormbasegeneid`: `WBGene00000156` is
`apr-1`, `WBGene00004775` is `sep-1`. **Do not re-export this table through a
spreadsheet** — it will happen again, and `apr-1` is not a gene to lose
silently.

**`r_squared` is the table's last column.** The matrix is not in this repo; it
is `bhuvanfitter/data/worm.csv` on the lab machine (25,849 transcripts by 207
strains, id column `strain`, same `log2(TPM+1)-1` scale).

```bash
cd fourparam
python compute_r2.py --worm <worm.csv> --verify   # -> worm/worm_r2_excluded_at_or_below_-1.csv
python append_r2_column.py --worm                 # -> r_squared column in the table
```

Nothing is refit. `--verify` reproduced every stored `sumsquarevalue` (max
relative error 5.4e-14, zero `n_obs` mismatches). 25,838 transcripts have an R²,
exactly the `fit_success` rows; the other 11 are blank. Median **0.776**, p5
0.41, p95 0.95, 8 below zero. That sits where the per-n rule predicts for 207
strains (`1 − R² ≈ 1.1 × 40/207`, so ~0.79), so read it within the worm table,
never against a GTEx tissue's raw R². The browser needed no change:
`wormStatCols()` adds an `R²` column because the header has one, and the summary
strip gains a median. **Re-running `stage_worm_table.py` drops the column**,
since its source predates it; run `append_r2_column.py --worm` again afterward.

## Migrating a table to the clg_idx/flr_idx schema (`migrate_clg_idx_flr_idx.py`)

The tables were generated before flr_idx existed. `migrate_clg_idx_flr_idx.py` rewrites them
in place **without refitting**:

```bash
cd fourparam
python migrate_clg_idx_flr_idx.py --all --verify      # rewrite every table in outputs/
python migrate_clg_idx_flr_idx.py --all --recheck     # audit tables already migrated
python migrate_clg_idx_flr_idx.py --input ../worm/worm_fourparam_excluded_at_or_below_-1.csv
```

It renames `ti_fourparam_sigma_dist` -> `clg_z` and `truncationindex`
-> `clg_idx`, derives `flr_z`, `flr_idx`, `left` and `leftheight` from the
stored `y0, A, x0, w, min, max`, and reorders into the schema. It is re-runnable
and skips a table that already has `clg_idx`.

**Nothing is refit and no carried-over value is re-serialised.** Every field
that already existed is copied as text, which is what keeps the byte-identity
guarantee with `extract_genes.py` alive -- parsing a float and writing it back
silently shortens it (`0.012596832467784065` -> `0.012596832467784`).

**The curve grid must be built with `np.linspace`, not `lo + (hi-lo)*t`.** They
are mathematically identical and numerically are not, and `BhuvanFitter` uses
`np.linspace`. For a collapsed fit (`w ~ 1e-6`) a one-ulp shift in x moves the
curve height by percent, and the stored heights stop reproducing.

**Errors are measured as a fraction of the curve's height, never of the value
being checked.** A ceiling far out in the tail leaves `rightheight` at ~5e-17 on
a curve ~1e3 tall -- a floating-point zero both sides agree on. Dividing by that
value reports a 100% error and condemns a migration that is exactly right.

**An extra column keeps the position it had**, anchored to the column it
followed rather than to an absolute index: the schema gained four columns, so
`r_squared` at old index 22 is not at new index 22. That is also what keeps the
worm table's `wormbasegeneid` between `gene` and `genename`.

## Fit quality (`r2/`, `compute_r2.py`, `build_r2.py`)

`r_squared` for **every** gene in all 54 excluded tables, joined on `gene`.

```bash
cd fourparam
python compute_r2.py --all --jobs 6 --verify     # -> r2/*.csv
python build_r2.py                               # -> docs/r2/*.txt + manifest
python append_r2_column.py --all                 # -> r_squared column in outputs/
```

### Why this exists at all

`sumsquarevalue` is an **unnormalised** residual sum of squares. Across the 54
excluded tables, Spearman(median `sumsquarevalue`, median `n_obs`) = **0.99** —
the column is very nearly a restatement of how many donors the tissue has, and
it cannot rank two genes, let alone two tissues. `r_squared` divides it by the
total sum of squares, which makes it comparable *within* a tissue. It is **not**
comparable across tissues of different size: at 40 fixed bins the ceiling a
perfect Gaussian can reach is itself a function of n (`1 − R² ≈ 1.1 × bins/n`,
so R² ≈ 0.9 needs ~11 observations per bin), and across the 54 excluded tables
Spearman(median `n_obs`, median R²) = 0.97. Rank within a tissue, or against the
per-n floor — never one tissue's raw R² against another's. **Use `r_squared` for any
comparison of fits; `sumsquarevalue` is only meaningful within one gene.**

### Nothing is refit

`R² = 1 − SSR/TSS`, and SSR is already in the table as `sumsquarevalue`. Only
`TSS = Σ(count − mean_count)²` over the 40 bins was never stored, and it is
**not** recoverable from the published columns — `hist` is quantised to 1/63 of
peak (it was in only 2 of the 54 excluded tables when this was written). So `compute_r2.py` re-bins
each gene from the source matrix (the cheap half of the pipeline) and reuses the
stored `y0, A, x0, w` untouched. No `curve_fit` call happens.

`--verify` proves the re-binning reproduces the histogram that was fit, by
recomputing SSR from the fresh bins and comparing against the stored
`sumsquarevalue`. Measured on kidney cortex: **max relative error 1.7e-13, zero
`n_obs` disagreements**, and the resulting column is **bit-identical to the
`r_squared` already in `qc/`** on all 49,136 genes with a fit. If a tissue ever
fails that check its histogram is not the one that was fit, and its R² would be
quietly wrong — the run says so loudly.

`compute_r2.py` imports `normality.r_squared` rather than reimplementing the
formula, which is what keeps `r2/` and `qc/` from ever drifting apart.

### It is deliberately not a column of `outputs/`

Same reasoning as the QC tables, and it is the load-bearing decision here:
`outputs/` is mirrored into 4,665 gene_major shards, pinned by four hardcoded
column lists, and carries a byte-identity guarantee with `extract_genes.py`.
Adding a real column means rewriting ~981 MB of excluded tables plus the 2.4 GB
mirror, updating all four column lists, and a very large push. A side-car joined
on `gene` costs ~24 MB and none of that.

### The published encoding

`append_r2_column.py` additionally appends `r_squared` as the **last column of
each excluded table in `outputs/`**, so a CSV downloaded straight from the repo
is complete without a manual join. Same numbers, same file, nothing refit; it is
appended rather than slotted beside `sumsquarevalue` so every column to its left
keeps the position `extract_genes.py`, `indexTable` and the shard builders index
by. It is re-runnable and skips a table that already has the column. The
gene-major mirror in `gene_major/` was **not** rebuilt, which is why the browser
still reads the join and `r_squared` stays out of `manifest.columns`.

`docs/r2/*.txt` is **one `%6.3f` field per gene in `genes.tsv` order** — the same
trade as `build_qc_class.py` and the `hist` column, one field wider because R² is
a number rather than a class. ~437 KB per tissue, and the browser reads gene `gi`
as `text.substr(gi * width, width)`, with no join and nothing to parse.

- **Three decimals** is far finer than the column is ever read to.
- **The sign slot is load-bearing.** R² below zero means the fit is worse than a
  flat line at the mean count — a real verdict, and it must not be clipped to 0.
- Values outside **±9.999** are clamped so the field width holds; `--strict`
  refuses instead. One narrow or wide field shifts every gene after it, which no
  fixed-offset read can detect. `tests/test_r2_sidecar.py` pins the geometry,
  the round-trip, and the manifest contract.
- A gene with no R² is **six spaces**, which reads as blank rather than as a
  number belonging to some other gene.

### What the values look like

Kidney cortex, excluded: median **0.599**, p5 0.19, p95 0.92, and 49,136 of
74,628 genes have one at all (the rest have no converged fit). Across all 54
excluded tables the median is **0.816**, and it is almost entirely a function of
donor count — see the table under "QC gates" and `r2_histograms/` below.

### Seeing the distribution (`r2_histograms/`, `make_r2_diagrams.py`)

```bash
cd fourparam
python make_r2_diagrams.py                       # 54 sheets + one overview
python make_r2_diagrams.py --tissues liver --force
python make_r2_diagrams.py --no-overview
```

One histogram per tissue (excluded set only — that is all `r2/` holds), plus
`_overview_r2_by_tissue.png` putting all 54 on shared axes. Styling matches
`make_diagrams.py` so the sheets read as siblings.

**The overview is ordered by donor count, not alphabetically, because the
gradient is the finding.** Read down it and the shape marches from
`kidney_medulla` (n=11, mass piled near 0, visibly combed — 11 donors in 40 bins
can only produce a handful of distinct R² values) through `kidney_cortex`
(n=104, a broad hump at 0.6) to `muscle_skeletal` (n=818, everything crushed
against 1.0). None of that is one tissue fitting better than another. Sorting
these panels alphabetically hides the single most important thing about the
column.

The per-tissue sheets carry `n`, median, IQR and the fraction below zero — that
last one is the honest fit-failure rate, and it tracks donor count too
(`kidney_medulla` 4.40%, `muscle_skeletal` 0.07%). Values outside `[0, 1]` are
counted on the sheet rather than drawn, so one R² of −9 cannot flatten the axis.

## The browser GUI (`docs/`, GitHub Pages)

`docs/index.html` is a self-contained page published at
<https://bhuvankanna.github.io/bhuvanlab/>. It has two tabs and, behind them, a
per-gene page:

**Column guide tab** (`panelGuide`): plain-language definitions of every
column, in screen order (default view, then what *All columns* adds, then the
CSV-only columns). It is static HTML, so **update it whenever a column is
added, removed, renamed or reordered.**

### Which columns the tables show (`COMPACT_COLS`, `HIDDEN_COLS`)

All three tables (v11 browser, working set, worm) follow one rule:

- **Default view:** `clg_idx`, `flr_idx` (the floor-zeroed one), `clg_z`,
  `mean`, `std`, `n_excluded`, then R², `clg_pct` / `flr_pct` where computed,
  `qc`, the tail-model columns where loaded, and gene group. *All columns* also
  adds `chr` / `start` at the far right once positions have loaded.
- **All columns:** the same block first, then every other column in the
  table's order. The **old measures** (`old_flr_idx`, `old_flr_z`, i.e. the
  4-parameter `flr_idx` / `flr_z`) appear **only here**.
- **Never shown** (`HIDDEN_COLS`): `left` / `right` (they repeat `min` / `max`
  on every fitted row), `maxheight` / `rightheight` / `leftheight` (intermediate
  geometry), `hist` / `hist_max`. They stay in every CSV export, which mirrors
  the source table rather than the screen.
- **`class` (`dist_class`) is not shown or filterable** for now; the QC
  classes are still loaded and `qc/` is unchanged.
- **Sorting:** the first click on a number column sorts **high to low**
  (`firstSortDir()`); names and categories (gene, tissue, group, gene type,
  fit) sort A–Z.

**`n_excluded`** is how many of the tissue's donors the excluded table dropped,
i.e. samples at TPM = 0: `manifest.donors[tissue] − n_obs`. `manifest.donors`
is written by `build_gui_data.py` (`donor_counts()`), which reads each raw
table's `n_obs`. That is constant per tissue (11–818) because the raw tables
keep every value, and the script refuses a tissue where it is not. The worm
uses `manifest.worm.n_strains` (207, the largest `n_obs`, since the worm
matrix is not in this repo). All three CSV exports append `n_excluded` as the
last column.

The computed columns R², `flr_idx`, `n_excluded`, `clg_pct`, `flr_pct`, `qc`,
`chr` and `start` are **virtual**: not in
the fourparam tables, joined by gene index (R²) or derived from the row. None
reaches `statCols()`, so every column left of them in the CSV export stays
byte-identical to `extract_genes.py`.

- **Gene selection** — type-ahead multi-select over genes *and* tissues (both
  boxes work the same way; tissue matching is underscore-insensitive so "whole
  blood" finds `whole_blood`) and an explicit **Load tables** button. There is no
  table-kind toggle: every table the page serves is the excluded ≤ −1 one. The gene box also takes a **pasted or typed list** —
  see "Pasting a gene list" below. Results are one row per gene × tissue, each carrying a
  checkbox and **two views of that gene's fitted curve** — one in real log2
  units, one on a fixed sigma axis (see "The two shape columns" below).
- **Working set** — rows ticked on the first tab, accumulated across any number
  of separate queries, filterable, and exported as one CSV.
- **Worm data** — the *C. elegans* table on its own tab: no tissue or gene
  selection to make, so the whole 8 MB table is fetched on first open, then
  filtered, sorted and exported in the page. It reuses `fittedCurveCell`,
  `shapeCell`, `fmt` and `COMPACT_COLS` unchanged, and shares nothing else —
  WormBase ids are not in `genes.tsv`, so there is no working set (its key is
  `tissue|kind|ensembl-id`) and no gene page (every panel there is "this gene
  across the other tissues"). Its R² is read from the table's own `r_squared`
  column, not the `r2/` join, since there is no gene-major mirror to keep in
  step. It has the same **column filters** as the v11 browser: the one
  `renderFilters(ctx)` widget, driven by `WORM_FILTERS` instead of
  `HUMAN_FILTERS`, over the worm's own columns, applied after the subset and
  the text box. The summary strip, sort and CSV export all follow the
  filtered rows. **The page turns green while this tab is open** — `data-view="worm"` on
  `<html>` moves `--accent` and `--curve`, which is why the sparklines change
  colour too. The block has to be repeated for all three theme states, and sits
  after the theme blocks so equal-specificity selectors go the worm's way.

### Data Flowchart tab (`#panelFlow`)

A static prose tab walking the pipeline from the GTEx download to a row on
screen: what one row means at each stage, what is dropped, and what is labeled
instead. Its row counts (n_obs = 0, 1–9, fit failed, fitted, clg/flr_idx > 0,
floor ≤ −0.75, fitted with n_obs ≥ 30) are **hand-written**, measured on
2026-11-08 over all 54 excluded tables. Re-measure them after any regeneration;
nothing updates them automatically.

### Gene type: protein-coding vs non-coding (`docs/genetype/`, `build_gene_type.py`)

```bash
cd fourparam
python build_gene_type.py                     # downloads GENCODE v47 (~59 MB)
python build_gene_type.py --gtf gencode.v47.annotation.gtf.gz
```

GTEx v11 is annotated with **GENCODE v47**: all 74,628 versioned ids in
`genes.tsv` match a v47 `gene` record exactly. `docs/genetype/gencode_v47.txt`
is one character per gene in `genes.tsv` order (~75 KB, one file for every
tissue), and `manifest.gene_type` maps each character to its `gene_type` and
each type to a coarse group. `build_gui_data.py` carries the block over via
`PATCHED_BLOCKS`, but re-run this whenever `genes.tsv` is rebuilt.

| group | gene types | genes |
|---|---|---|
| `protein_coding` | `protein_coding` | 19,355 |
| `lncRNA` | `lncRNA` | 33,964 |
| `pseudogene` | every `*pseudogene`, including IG/TR ones | 13,754 |
| `small_ncRNA` | miRNA, misc_RNA, snRNA, snoRNA, scaRNA, rRNA, Mt_tRNA, Mt_rRNA, ribozyme, vault_RNA, sRNA, scRNA | 6,180 |
| `other` | TEC, artifact | 968 |
| `IG_TR` | IG/TR gene segments | 407 |

The browser shows `group` in the compact columns and the raw `gene type`
under *All columns*. Both are categorical filters, and *Protein-coding only*
/ *Non-coding only* set `group is / is not protein_coding`. Both CSV exports
append `gene_type` as the last column, after `idk_flr_idx`.
`tests/test_gene_type_sidecar.py` pins the geometry.

### Combining filters with AND / OR

Every filter rule carries a group id `g`. `matchFilterGroups()` reads them one
of two ways, set by the button drawn between groups (`filterJoin`, and
`wormFilterJoin` on the worm tab, which shares the `renderFilters(ctx)`
widget):

- **AND** (default): every group must hold; rules inside a group are ORed —
  `(clg_idx > 0.2 OR skew < -1) AND n_obs >= 100`.
- **OR**: any group is enough; rules inside a group are ANDed —
  `(a AND b) OR c`.

*Add a filter* always starts a new group, so with one rule per group AND is
exactly the old all-AND behavior. *+ or condition* adds a rule to that group.
The share link writes `col~op~value` as before, plus a fourth `~group` field
only when some group holds two or more rules, and `fjoin=or` only in OR mode,
so a plain view writes the same link it always did and old links open
unchanged. The *Protein-coding only*, *Non-coding only* and *Analysis-ready
only* shortcuts each replace their own rule and add it as a new group.

### Gene x tissue matrix and heat map (`buildMatrix()`, `renderHeat()`)

The matrix bar under the v11 results pivots `filteredRows()` (in the table's
current sort) to one row per gene and one column per loaded tissue, in manifest
order, for one metric from `MATRIX_METRICS`. A missing gene x tissue pair is
blank, never 0. *Download matrix* writes `gene,genename,<tissue...>` with the
tables' own text for table columns (`matrixCellText()`), so nothing is
re-rounded. *Heat map* swaps the table for a canvas: one-hue teal ramp (light
to dark; reversed in dark mode), fixed 0-1 domain for the indices and R2, 0-99 for
the percentiles, 2nd-98th percentile for the rest. Wheel zoom about the
pointer, drag to pan, -/+/Fit buttons, hover tooltip, click opens the gene
page. Gene and tissue labels draw only once cells are 8-9 px or more.

### The worm table header

The worm table reuses `table.t-sel`, which pins `col-gene` at `left: 38px` to
clear the checkbox column. The worm table has no checkbox column, so it carries
`t-nocheck`, which pins it at 0; without that the gene column slid over the
first 38 px of *Fitted curve*. `.legend[hidden]` is also needed: the legend's
`display: flex` otherwise beats the hidden attribute.

### `qc` and Analysis-ready only

`qc` is a virtual categorical column computed in the page from columns both
load routes carry (`qcVerdict()`): `pass`, or the first failing step 12 gate in
the order `no_fit`, `n_lt_30`, `x0_outside`, `sigma_narrow`, `sigma_wide`,
`floor_20`. The first four reproduce `normality.qc_gates()` exactly (checked
against `qc/` on kidney cortex, muscle and whole blood: identical counts). The
floor gate differs on purpose: `qc/`'s `frac_at_floor` needs the raw values, so
the page uses donors **not detected** (`n_excluded / donors >= 0.20`). That is
a lower bound on the raw-table `frac_at_floor` (which also counts detected
values <= -0.75), so the page's gate is a little more lenient: it agrees with
the raw `qc/` gate on 88-92% of genes in the four tissues checked. *Analysis-ready
only* sets `qc is pass`. Every CSV export appends `qc`.

### Gene position and region search (`docs/genepos/`, `build_gene_pos.py`)

```bash
gsutil cp gs://adult-gtex/references/v11/reference-tables/gencode.v47.genes.gtf .
cd fourparam
python build_gene_pos.py --gtf ../../gencode.v47.genes.gtf
```

GTEx's own GENCODE v47 gene GTF (the one the v11 matrices were quantified
against; all 74,628 ids match). `docs/genepos/gencode_v47_pos.tsv` is one line
per gene in genes.tsv order, `chr<TAB>start<TAB>end`, `chr` prefix dropped,
1-based (~1.5 MB). The page fetches it in the background after boot
(`loadGenePos()`), shows `chr` / `start` under *All columns* (sortable;
`chr` sorts 1..22, X, Y, M, then by start), and the gene box takes a region —
`chr21`, `chr21:30,000,000-40,000,000` or `21:30000000-40000000` — and adds
every gene that overlaps it, in genomic order (`parseRegion()`,
`addRegion()`). A bare `21` stays a gene-name search. No cytoband file is
published yet, so bands like `21q22` are not accepted.

### Expression-matched percentiles (`docs/matched/`, `build_matched_pct.py`)

```bash
cd fourparam
python build_matched_pct.py                 # all 54 tissues, ~16 MB
```

`clg_pct` / `flr_pct`: within one tissue, the fitted rows (fit_success True,
finite `mean`) are split into 20 equal-count bins by `mean`, and each row's
clg_idx / flr_idx (the idk_flr_idx, as on screen) is scored as the share of
its own bin it beats strictly, `100 * below / n`, floored to 0-99. An index of 0
beats nobody and reads 0. QC gates are not applied to the reference set.
Fixed width like `tailmodel/`: per gene two 2-char fields in genes.tsv order,
keyed by tissue, blank where the gene has no fitted row. Shown in the compact
view after R²; both CSV exports append them. Re-run after any regeneration.
`tests/test_gene_pos_matched_sidecars.py` pins both files' geometry.

### Pasting a gene list

The gene box accepts a whole roster at once, not just one type-ahead pick at a
time. Paste it, or type it and press Enter; separators are commas, semicolons,
pipes, tabs and newlines, so a spreadsheet column pastes as-is. Surrounding
quotes are stripped.

**Matching follows `extract_genes.py` exactly**, which is the point — the same
token must resolve to the same gene in the browser and at the CLI. Symbol first,
then Ensembl id, case-insensitive, and **the version suffix is always stripped**
so a list written against an older annotation (`ENSG00000142192.20`) still
resolves against these tables (`.22`).

**Globs are deliberately not expanded here**, unlike `extract_genes.py`. A pasted
list is meant to be an exact roster, and `ALDH*` quietly becoming 27 chips is
precisely the surprise the warning exists to prevent — it is reported as
unrecognised instead.

**Nothing is silently dropped.** Recognised genes are added even when some tokens
fail, so 200 genes with 3 typos gives you 197 plus a warning naming the 3. The
warning sits under the gene box and reports unrecognised tokens (first 12, then
`+N more`), how many duplicates were folded, and how many were actually added.
Tokens are escaped before display — they are untrusted text pasted by the user.

A single token with no separator is left entirely alone and still goes through
the type-ahead, so the old one-at-a-time flow is unchanged.

### Control-set buttons (`docs/genelists/`, `manifest.genesets`)

A **Control sets** row under the gene box carries one button per published
roster, the four sets the control-gene analysis scores against:

| button | polarity | genes in GTEx v11 |
|---|---|---|
| pTriplo > 0.94 | positive | 1,385 of 1,412 tokens |
| DECIPHER dominant | positive | 146 of 147 |
| Duplication-tolerant | negative | 630 of 676 |
| Olfactory receptors | negative | 384 of 392 |

**A click is exactly a paste.** The file is fetched and handed to
`addGeneList()`, the same function the paste box uses, so a set resolves
identically in the browser, in `extract_genes.py` and in
`control_gene_analysis/`, and it reports unrecognised tokens the same way. The
sets need no resolution code of their own, and there is no second place for the
matching rules to drift.

**They add rather than replace**, because the query that matters is usually two
sets at once — positives against negatives — and *Clear genes* is right there
when you want to start over. This is where it differs from *Load the ADH / ALDH
set*, which replaces the selection and expands `ALDH*` against the live index at
runtime. That is also why `adh_aldh_plus.txt` is **not** published as a button:
as a literal roster it resolves to 12 genes instead of 38.

**Source of truth is `genelists/`**, and `build_gui_data.py` copies each set
into `docs/genelists/` (GitHub Pages only serves what is under `docs/`),
stripping `#` comments on the way so the published file is clean
one-token-per-line. It also resolves every token against the gene index and
publishes the count, so a button can state its size before anyone clicks it and
a set that quietly stops resolving is loud on the next rebuild.

To add a set: drop the file in `genelists/`, add an entry to `GENESETS` in
`build_gui_data.py`, re-run it. The page builds the row from
`manifest.genesets` and needs no edit.

**Files are fetched on click, not at boot** — the four are ~17 KB together and
most sessions never touch them — then cached for the session.

> One consequence worth knowing: the hash carries the full gene list, so
> clicking pTriplo makes *Copy link to this view* produce a ~22 KB URL. It is
> valid and it restores exactly, but it is not pasteable anywhere pretty. The
> fix, if it ever matters, is to carry `sets=<id>` in the hash and expand it on
> boot rather than listing 1,385 ids.

### The gene page

Clicking a gene name in **either** table opens one gene, everywhere it was
measured. It is not a third tab: it replaces the tab bar, and Back (the button,
`Escape`, or the browser's own Back — they are the same history entry) returns
to whichever tab you came from with its table intact.

| panel | source | notes |
|---|---|---|
| Distribution in the focus tissue | `hist` / `hist_max` decoded against `min`/`max`, plus `R²` from `r2/` | 40 real bars plus toggleable overlays: the 4-param fit, a moment-matched normal from `mean`/`std`, `y0`, `x0`, `x_max`, `min`, ±1σ/±2σ. The stat strip carries `R²` next to `fit`, so "the fit converged" and "the fit is any good" are never confused |
| `mean` across all 54 tissues | gene-major shard | zero-anchored bars + a ranking sentence |
| `clg_idx` / `flr_idx` / `clg_z` / `flr_z` across all 54 tissues | gene-major shard | same, with a four-way metric toggle |
| What this gene is | **mygene.info**, live | name, summary, aliases, locus |
| Associated phenotypes | `docs/overexpression_phenotypes.tsv` + **Ensembl**, live | curated over-expression drivers first, then every Ensembl association |

Four things about it are load-bearing:

1. **The whole across-tissue half is one fetch.** A gene-major shard already
   holds 16 genes × 54 tissues × both filters in ~220 KB, so the page costs one
   request, not 54. Do not make it walk `outputs/`.
2. **The histogram is one 40-character string, and it is fetched as one.**
   Clicking a gene names the gene, the tissue and the filter, so exactly which
   histogram is needed is already known. `hist` lives only in the tissue-major
   tables, though, and reaching into one costs ~8 MB to read 43 bytes — so the
   two columns are mirrored into `hist_major/` (see below) and the page fetches
   a **~84 KB shard**, in parallel with the gene-major shard rather than after
   it. There is no large download anywhere in this path and nothing to press.

   A tissue whose table has no `hist` yet says so and offers a one-click jump to
   one that does; a failed fetch leaves a retry. Neither is an error state. If
   a whole tissue table happens to be cached from a Load on the selection tab,
   its own `hist` is used instead — the two carry the identical string, which
   `build_hist_major.py --verify` pins.
3. **The description and the general phenotype list are fetched live from
   mygene.info and rest.ensembl.org** and are the only things on the page not
   from this repository. Both are optional — a blocked, offline or slow request
   (9 s timeout) leaves that panel saying so and changes nothing else. They are
   labelled as external wherever they appear.
4. **Ties are named, not hidden.** `clg_idx` is exactly 0 for most genes
   in most tissues, so "25th of 54" is usually a 30-way draw; the ranking
   sentence says how many tissues share the value rather than implying a
   position. The σ-distance bars clip to ±6σ (degenerate fits reach 10⁵) and
   clipped bars carry a caret — the printed number is never clipped.

### `hist_major/` — the histograms on their own

```bash
cd fourparam
python build_hist_major.py            # 4,665 shards, ~400 MB, ~20 s
python build_hist_major.py --verify   # re-reads a sample against outputs/
```

`shard_NNNN.csv` is `tissue,table,gene,hist,hist_max`, sharded with **the same
rule and the same shard numbers** as `gene_major/`, so `docs/genes.tsv`'s third
column addresses both and the browser needs no second index. Only tables that
actually carry `hist` contribute rows, so the sidecar is sized by what has been
generated rather than by the gene set — all 54 excluded tables now: 3,891,737
rows, ~400 MB, ~84 KB per shard.
Genes with `n_obs = 0` have no histogram and are simply absent.

**Why a sidecar and not two more columns on `gene_major/`:** that directory is
2.46 GB and every shard would be rewritten to carry columns that were then empty
for 104 of the 108 tables (and are still empty for all 54 raw ones). It would
also mean touching `SHARD_HEADER`, one of the four hardcoded column lists that
must agree and the one underwriting byte-identity with `extract_genes.py`. The
sidecar adds nothing to that contract.

`min` / `max` are deliberately **not** repeated here. They are the histogram's
bin edges, but the gene page already has them from the gene-major row, and a
second copy is a second thing to disagree.

Rebuild it whenever you regenerate a table that carries `hist`, then re-run
`build_gui_data.py` so `manifest.hist.gene_major` counts the shards.

`docs/overexpression_phenotypes.tsv` is a curated 58-row / 51-gene table
(`tier`, `driver_confidence`, `mechanism`, `disorder_name`, `phenotype_mim`,
`cytoband`, `scope`, `evidence_quote`) of OMIM and G2P entries where **too much**
gene product is the named disease mechanism — the exact hypothesis the truncation
index tests, which is why a hit there is shown above the general Ensembl list.

### The two shape columns

Each row draws its fitted 4-parameter Gaussian **twice**, 160 x 44px each. The
two answer different questions and neither replaces the other, which is why both
ship. The headers name the axis rather than leaving it to the legend.

| column | axis | answers |
|---|---|---|
| **Fitted curve** | real log2 units, `[min, max]` + 12% right pad | what shape was fit to this gene, on the scale the `x0` / `w` / `min` / `max` columns are printed in |
| **Curve coverage** | fixed −4σ … +4σ, same for every gene | how much of that curve the data actually spans, and where the ceiling sits |

Shared ink: solid + filled is observed, dashed is censored past the ceiling,
rust vertical is the ceiling `x_max`. Coverage adds a dotted curve below `min`
(modelled, never observed) and a muted dashed line at the data floor `min`.

**Fitted curve** — `fittedCurveCell()`, reads `y0`, `A`, `x0`, `w`, `min`,
`max`, `right`.

- **The pad is 12% past `max`, on the right only.** `x_max` *is* the data max,
  so without it the ceiling lands exactly on the frame border and carries no
  information. The asymmetry is the message: the cap is on the right. Do not
  tidy it into symmetric padding.
- **y is anchored at zero; only the top is data-derived.** `outputs/` carries no
  count axis to borrow, so some self-scaling is unavoidable — anchoring at zero
  is what stops a near-flat fit from being stretched to fill the cell.
- **Both scales are per-gene**, so two of these cells side by side are *not*
  comparable. That is the honest cost of real units, and precisely what the
  column next to it exists to fix.

**Curve coverage** — `shapeCell()`, reads `clg_z`, `w`, `x0`,
`min`.

- **The bell is universal; only the window is per-gene.** `((x − x0)/w)²` is
  exactly `z²/2` for `z = (x − x0)/σ`, `σ = w/√2`. So in z units every gene's
  fitted curve is the same `exp(−z²/2)` once `y0` and `A` divide out — there is
  no per-gene shape to draw. The content is `z_min = (min − x0)/σ` to
  `z_max = (max − x0)/σ`, and `z_max` **is** `clg_z`. The left edge
  `z_min` is `flr_z` negated.
- **Marking `z_min` is what makes a degenerate fit visible, and is the whole
  reason this is not just a canonical bell with a cut.** APP in kidney cortex
  fits `w = 22.7` (σ = 16.0) to a 3.95-unit data span, so its entire observed
  range is a **0.25σ sliver** at the apex. `clg_z` reads
  0.124 — apparently maximal truncation — and `clg_idx` reads 0, and
  neither means anything. Here that row is a thin spike, not a plausible bell.
- **The axis is fixed and never data-derived**, so cells are comparable by
  construction and nothing is rescaled to its own range. Both edges clamp to the
  frame: a gene at 40σ and one at 4σ both read as "no visible truncation", which
  is exactly true at this scale.
- **A window is only drawn when it is one.** An inverted or non-finite `z_min`
  (`w <= 0`, or a table lacking `min`/`x0`) degrades to the bare cut rather than
  inventing an extent.

Neither cell keys off `fit_success` — a converged-but-degenerate fit is exactly
what these pictures are for. Each falls back to `—` only when its own inputs are
missing or non-finite.

> Two earlier designs and why they went:
>
> - A **synthetic sparkline** over the peak's own ±3.4σ, which never showed the
>   data. For APP that window is [−52, 66], rendering the ceiling at 99% of full
>   height while `clg_idx` is 0 — table and picture normalising over
>   windows ~30× apart. See `specs/2026-08-05-histogram-thumbnail-design.md`.
> - The **real 40-bin histogram** from `hist` / `hist_max` with the curve
>   overlaid on the count axis. Correct in principle, but `outputs/` does not
>   carry those two columns, so in production the cell rendered a dash for every
>   row. `hist` and `hist_max` are now in the skip set in `visibleStatCols()` —
>   nothing draws them and an encoded 40-char blob is not a readable table
>   column. They remain in the CSV export, which mirrors the source table rather
>   than this view.

Three things about it are load-bearing and easy to undo by accident:

1. **Loading is explicit, and picks an orientation.** The same numbers exist
   twice — see "Two orientations" below. The page prices the query before
   running it, fetches sequentially, and can be cancelled mid-run (keeping the
   rows already gathered). Do not make it auto-fetch on selection change: the
   tissue-major route is still chosen for many-genes-in-one-tissue queries, and
   there it is the half-gigabyte accident this design exists to prevent.
2. **The working set stores values, not references.** Each entry keeps all 18
   statistic columns, so it survives a reload without re-fetching. It is keyed
   `tissue|kind|unversioned-id`, which is why the same gene can appear for many
   tissues at once. `kind` is now always `excluded`, but it stays in the key so
   entries saved before the raw tables were withdrawn still load. It is persisted to
   `localStorage` under `tb-working-set-v1`; if the quota is exceeded the page
   falls back to memory-only and says so rather than failing silently.
3. **Its CSV matches `extract_genes.py`'s through the last table column** —
   header `tissue, table, gene, genename` then the table's own columns in
   `manifest.json` order, with values passed through as text, and then one
   appended column `r_squared`. R² is joined from `r2/` by gene index rather
   than stored in the tables, so it is appended last rather than placed beside
   `sumsquarevalue`: everything left of it stays byte-identical, and it is blank
   for a gene with no R². Both exports always carry the full statistic set
   regardless of the compact/all column toggle, and the selection export covers
   every loaded row rather than the rendered subset (rendering is capped at 800
   rows). Keep these in sync if columns change.

   > The working set snapshots R² at tick time (`wsAdd`), since the r2 text is
   > cached per tissue and not carried on the row. Entries persisted before that
   > field existed export a blank `r_squared`.

   > This is only true because **nothing re-serialises a float**. `extract_genes.py`
   > reads with `dtype=str, keep_default_na=False`; `build_gene_major.py` builds
   > rows by string concatenation. Parsing to float64 and writing back is *not*
   > lossless: pandas' CSV writer emits ~16 significant digits rather than the
   > shortest round-tripping repr, which silently turned `0.012596832467784065`
   > into `0.012596832467784`. If you make either tool go through floats, this
   > guarantee quietly dies.

**It stores no copy of the tables.** It fetches the real CSV from
`raw.githubusercontent.com` at runtime, so it cannot drift out of sync with
`outputs/`. `raw.githubusercontent.com` serves `Access-Control-Allow-Origin: *`,
so the cross-origin fetch works.

### Two orientations: `outputs/` and `gene_major/`

The same 8,059,824 rows are published twice, because the two shapes answer
opposite questions and a browser query is nearly always the second kind:

| | file | one fetch gets you | cost |
|---|---|---|---|
| tissue-major | `outputs/v11_log2_<tissue>_fourparam*.csv` | every gene, **one** tissue | ~8 MB |
| gene-major | `gene_major/shard_NNNN.csv` | 16 genes, **every** tissue and both filters | ~220 KB |

`shard_NNNN.csv` carries the `tissue,table,` prefix columns that `outputs/` rows
lack — that is exactly the `extract_genes.py` header, so a shard and a CLI
extract concatenate without reconciling anything. The GUI strips those two
fields on read so both routes produce identical row objects downstream.

**Genes are sharded in symbol order, not id order.** That is deliberate: a family
lands in adjacent shards, so all 27 `ALDH*` cost 2 fetches rather than 27. The
whole `adh_aldh_plus` list (38 genes × 54 tissues × 2 = 2,052 rows) is 8 shards,
~1.8 MB, against 432 MB tissue-major.

`docs/genes.tsv` is `id \t symbol \t shard`; the third column is that map. The
GUI picks whichever route fetches fewer bytes, counting only what is not already
cached, and labels the choice in the status line. Rebuild after regenerating any
table:

```bash
cd fourparam
python build_gene_major.py            # ~80 s, 4,665 shards, 2.46 GB
python build_gene_major.py --verify   # byte-compares shards against outputs/
```

Line endings matter here. `build_gene_major.py` copies row text verbatim, so it
normalises CRLF on read; the writers now pin `lineterminator="\n"`. The eight
tables for thyroid/uterus/vagina/whole_blood were written with CRLF by an earlier
run and have been normalised in place.

Pages publishes **only `docs/`** (branch `main`, folder `/docs`). That matters:
the Pages site size limit is 1 GB and `outputs/` alone is 2.05 GB, so publishing
the whole repo would fail.

Regenerate its static inputs after adding tissues or changing columns:

```bash
cd fourparam
python build_gui_data.py --reference uterus
# writes ../../docs/manifest.json, ../../docs/genes.tsv and ../../docs/genelists/
```

**Pass `--reference` a tissue whose table actually carries every column.**
`manifest.columns` is read off one reference table, and the default is the
alphabetically first (`adipose_subcutaneous`), which does not have `hist` /
`hist_max` yet. Rebuilding without `--reference` silently publishes a 20-column
manifest and the gene page loses its histogram. `tests/test_column_lists_agree.py`
catches it.

`genes.tsv` is built from a single table because the gene set is byte-identical
across all 108; `build_gui_data.py` verifies that and aborts if it ever stops
being true.

It also writes two blocks the gene page depends on: `manifest.hist`, which lists
per filter the tissues whose table carries `hist`/`hist_max` (read from the
header of each of the 108 tables, one line apiece), and `manifest.phenotypes`,
which points at `docs/overexpression_phenotypes.tsv` if it is there. It also
writes `manifest.donors` (donors per tissue, from the raw tables' `n_obs`) and
`manifest.worm.n_strains`, which the browser's `n_excluded` column needs.

**It rewrites `manifest.json` wholesale but now carries the `qc` block over**
from whatever is already on disk, because that block is owned by
`build_qc_class.py`. Before, rebuilding the manifest silently deleted the
published QC index, and the only repair — re-running `build_qc_class.py` — is
unsafe while a `compute_qc.py` run is live, since `qc/` then holds half-written
tables.

**`--reference <tissue>` picks the table that supplies `manifest.columns`.**
It defaults to the alphabetically first raw table, which is wrong mid-migration:
if you have added a column and regenerated only some tissues, the default table
may not carry it yet and you publish a manifest that silently omits it. The
manifest drives the browser's CSV export, so an omitted column is an export that
quietly loses data.

### Four places hardcode the column list — they must agree

| where | what it is |
|---|---|
| `generate_fourparam.COLUMNS` | what gets written to `outputs/` |
| `build_gene_major.SHARD_HEADER` | what the gene-major mirror expects **and** emits |
| `extract_genes.STAT_COLUMNS` | what the CLI extract emits |
| `docs/manifest.json` `"columns"` | what the browser's CSV export follows |

**`SHARD_HEADER` is the schema *minus* `hist`/`hist_max`** — see `SHARD_EXCLUDED`.
The mirror deliberately does not carry the histogram (that is what `hist_major/`
is for). When `hist` was
added to `COLUMNS` it was also added to `SHARD_HEADER`, which made **every** table
fail the header check and the mirror silently unbuildable — it stayed that way
until the clg_idx/flr_idx migration, and the published shards were a schema behind
(their header ends at `fit_success`, with no `r_squared` either).

`build_gene_major.py` therefore accepts a header that *starts* with
`TABLE_HEADER` and drops whatever a table carries past it — `hist`/`hist_max`,
`r_squared`, both or neither. The drop is a string slice at the Nth comma (no
field may contain a comma), so nothing is re-serialised. A header that differs
any other way is still refused, and `tests/test_column_lists_agree.py` checks
all 108 real tables actually start with that prefix.

> Note the asymmetry this creates and keep it in mind when changing columns:
> `manifest.columns` (26) is the **table** schema and includes `hist`; the shard
> body (24) does not. The browser's CSV export follows the manifest, so a
> gene-major-routed export carries no `hist` column while a tissue-major one
> does.

Drift is silent and expensive: `build_gene_major.py` rejects every table with
"unexpected header" (it fails safe, but the whole run dies), or the browser
export loses columns, or the byte-identity guarantee with `extract_genes.py`
quietly stops holding. `tests/test_column_lists_agree.py` pins all four —
run `python -m pytest tests/ -q` after changing any column.

## Keep this file current

If you change the code, columns, filters, or layout, update this file in the same
change so it always describes the repo accurately.

## Push changes to GitHub as we work

This folder is the `fourparamsacrosstissues/` subdirectory of the GitHub repo
**`BhuvanKanna/bhuvanlab`**. The git root is the **parent** directory
(`bhuvanlab-main/bhuvanlab-main/`), not this folder — run git from there, or with
`git -C ..`.

**After completing any change to files here, commit and push it** without waiting
to be asked:

```bash
cd ..                      # the git root
git add -A                 # stages only altered/new files
git commit -m "<what changed and why>"
git push origin main
```

Write a real commit message describing the change. Batch one logical change per
commit rather than committing every intermediate edit. If a task is still
in progress and the tree is in a broken state, finish it first, then push.

### Things that will bite you if you don't know them

- **The `hist` column must never contain a comma or a quote.** The browser parses
  these CSVs with a plain `split(",")` and has no quoted-field handling, so a
  single comma there silently shifts every column index after it. That is exactly
  why the histogram is one character per bin rather than comma-separated counts.
- **`hist` is quantised and lossy.** It is a rendering aid for the browser
  thumbnail, never a source of truth for counts. `n_obs` and `hist_max` are exact;
  use those.
- **Always write `df["hist"]`, never `df.hist`.** `DataFrame.hist` is pandas' own
  histogram-plotting method, so attribute access silently returns a bound method
  instead of the column and fails somewhere later with a confusing error. The
  generator is unaffected (it builds rows as dicts keyed by `COLUMNS`), but any
  analysis code reading these tables will hit this.
- **`data/*.csv.gz` are Git LFS pointers, not real files.** The repo is
  configured `--skip-smudge` with `lfs.fetchexclude=*`, so those 134-byte
  pointers are correct and must stay that way. ~5.7 GB of LFS payload is
  deliberately not downloaded. Never "fix" them. To get one on purpose:
  `git lfs pull --include="fourparamsacrosstissues/data/v11_log2_liver.csv.gz"`.
  `download_data.py` recognises pointers and leaves them alone; without that
  guard its gzip-integrity resume check would call every pointer corrupt and
  re-download the lot.
- **This is a blobless partial clone** (`--filter=blob:none`), so `.git` is a few
  hundred KB rather than 813 MB. Old file contents are fetched on demand; that is
  intended. `git fetch --refetch origin main` backfills if ever needed.
- **`outputs/` is plain git, not LFS, on purpose.** These CSVs compress 2.46× in
  git (2.05 GB → ~852 MB); LFS stores blobs uncompressed and would cost more.
- **A full 108-table regeneration is a ~852 MB push.** That is slow on a home
  connection and permanently adds that much to repo history. Before pushing a
  regeneration of many tissues, say so and confirm — don't push it silently. A
  single-tissue regeneration (~8 MB compressed) is fine to push normally.
- **Never commit while a generation run is still writing** — a partially written
  CSV looks like a valid file. Wait for the run to finish.
