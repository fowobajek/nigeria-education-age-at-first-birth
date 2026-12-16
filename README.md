# Schooling and the changing timing of first births across Nigeria’s six geopolitical zones, 1990–2024

**Reproducible analysis for the revised study**  
Nigeria Demographic and Health Surveys (DHS) · 16 December 2026

This standalone repository contains the revised analysis. Run the scripts from its root. The [archived version](https://github.com/fowobajek/nigeria-education-age-at-first-birth/tree/58a77833413cd913cdedc6e159c1597cdfda6a9b) preserves the six original files in the commit history. It used different sampling strata and an incomplete resampling frame. Use the current code for the revised study.

The study asks whether a lower proportion of first births by age 15 also meant fewer first births by ages 18 and 20. It compares women who had reached the same milestones, examines differences across six zones and separates changes in the distribution of schooling from changes in first-birth timing within groups. A second analysis asks how the decomposition of a restricted mean age changes when the reference cohort changes.

These are comparisons of repeated cross-sectional birth histories. Education was recorded at interview and could have changed after a first birth. The results cannot identify the effect of an education intervention. The survey dates in the title refer to fieldwork. The cohort labels refer to birth years.

The [100,000-draw precision check](#reproduce-the-100000-draw-precision-check) can be run separately from the original analysis. The [previous revision](https://github.com/fowobajek/nigeria-education-age-at-first-birth/tree/6b9fc4b92cc48ec8f971551d61a6c78efd3f4167) preserves the primary workflow before this check. The revised table labels make the two grouping orders explicit.

## Start here

1. Obtain authorised access to the individual (IR) and household (HR) recodes from [The DHS Program](https://dhsprogram.com/data/available-datasets.cfm). Download the SPSS versions for Nigeria. Do not send files, login credentials or excerpts to this repository.
2. Keep the unzipped files outside the source tree. Set `DHS_DIR` to the directory holding the six year subdirectories in the table below. The program searches recursively within each year and checks the file names and MD5 hashes against [input_checksums.csv](input_checksums.csv).
3. From this directory, install the R dependencies and run the quick analysis or the full workflow. A successful quick run checks the inputs, design, direct estimates and age comparisons. Model intervals require a full run.

### Expected files

| Directory | Women’s individual recode | Household recode |
|---|---|---|
| 1990 | NGIR21FL.SAV | NGHR21FL.SAV |
| 2003 | NGIR4BFL.SAV | NGHR4BFL.SAV |
| 2008 | NGIR53FL.SAV | NGHR53FL.SAV |
| 2013 | NGIR6AFL.SAV | NGHR6AFL.SAV |
| 2018 | NGIR7BFL.SAV | NGHR7BFL.SAV |
| 2024 | NGIR8BFL.sav | NGHR8BFL.sav |

The 2024 directory holds the 2023–24 survey. Only one IR and one HR SPSS file may match within each year. Names are matched without regard to case. Household files check the responding sampling frame. They do not supply a second sample of women. Shapefiles, GPS coordinates, birth recodes and children's files are unnecessary.

### Software

The reference run used R 4.6.1 on Apple silicon with the default BLAS, single-threaded numerical libraries and R’s parallel package. Direct dependencies and versions used in that run appear in [software.csv](software.csv). Install the following packages into a separate R library if desired. Base and recommended packages may already be available.

```r
install.packages(c("data.table", "digest", "haven", "Matrix", "nnet",
                   "rstpm2", "survival", "tidyselect"),
                 repos = "https://cloud.r-project.org")
```

An installation from a current mirror may provide different versions. Match the reference versions for close replication and use a new output directory when changing an input, R version, model or package. Small optimiser differences are possible across operating systems.

### Commands on macOS and Linux

Replace the example data path with a protected directory on the local machine. Clone the repository and change into its root directory.

```sh
git clone https://github.com/fowobajek/nigeria-education-age-at-first-birth.git
cd nigeria-education-age-at-first-birth
export DHS_DIR="/secure/Nigeria/unpacked"
export JBS_OUT="$PWD/output"
export CORES=2
mkdir -p logs
STAGE=describe Rscript --vanilla run_all.R > logs/describe.log 2>&1
STAGE=all Rscript --vanilla run_all.R > logs/full.log 2>&1
```

The full R command can be run without a separate descriptive run. It reads all recodes, estimates the models, runs the checks and writes the aggregate outputs. It is computationally intensive. Use `tail -f logs/full.log` to monitor it. A nonzero exit status means a step failed. Running the same command with the same environment resumes completed checkpoints. Do not mix results from different checkouts.

### Windows or an interactive R session

Start R in this directory, replace the path, and run the following. On Windows the driver uses one worker.

```r
Sys.setenv(DHS_DIR = "D:/secure/Nigeria/unpacked",
           JBS_OUT = "output", STAGE = "all", CORES = "1")
source("run_all.R")
```

### Reproduce the 100,000-draw precision check

This post hoc check measures the sensitivity of interval endpoints to the number of resamples. It uses the same survey records, primary sampling units, weights, strata and estimators as the direct comparisons. The additional draws leave the sample size and point estimates unchanged. The historical models and all plotted intervals retain their original 1,000 draws.

With the recodes and R dependencies described above, the following command runs the direct checks alone. It does not need saved model fits or Python.

```sh
Rscript --vanilla run_precision.R
```

The `all` and `final` stages of [run_all.R](run_all.R) run the same check and also verify the estimates and simultaneous limits against `changes.csv` and `between_zones.csv`. The two drivers use the same default output directory. If existing precision files disagree, use a fresh `JBS_OUT` and investigate the difference. A standalone rerun with a new directory can be made without touching any earlier results.

| Series | Seeds | Use |
|---|---|---|
| Reference | 20261020 | Reconstruct the original 1,000 draws for the direct estimates. |
| Exploratory | 20261021 to 20261040 | Pool 20 sets of 1,000 to check the simultaneous limits. |
| Confirmation | 1000001 to 1000100 | Pool 100 fresh sets of 1,000 and recalculate both simultaneous and direct pointwise limits. |

The confirmation excludes the reference and exploratory draws. For each of the two comparison families, the code first recomputes each standard error across all 100,000 draws, then calculates the critical value from the draw-specific maxima. It never averages the limits from separate sets. The pointwise limits use the pooled percentiles. Historical model uncertainty, recall error, selection of comparisons and limited overlap remain separate issues.

Six aggregate CSV files are written to `precision/` under `JBS_OUT`.

| File | Rows | Interpretation |
|---|---:|---|
| `reference_1000.csv` | 88 | All 28 changes and 60 direct differences of changes, with the original simultaneous limits. |
| `pilot_intervals.csv` | 88 | Reference and 20,000-draw simultaneous limits. |
| `confirmation_intervals.csv` | 88 | Reference and 100,000-draw simultaneous limits. This file supplies the numerical precision check in the Results. |
| `pilot_SW_NW_by20.csv` | 20 | Lower and upper limits for the South-West minus North-West contrast by 20 in each exploratory set. |
| `confirmation_SW_NW_by20.csv` | 100 | The same contrast for each fresh set. |
| `displayed_pointwise.csv` | 103 | Direct pointwise intervals in Tables 3 and 4, the observed column of Table 6, Figure 3 and the three age or month checks in the text. Repeated entries are retained. Levels are percentages, changes are percentage points and Table 6 uses years. |

For a focused check in R after the run, read the comparison file and display the two regional contrasts discussed in the paper.

```r
path <- file.path(Sys.getenv("JBS_OUT", "output"), "precision")
x <- read.csv(file.path(path, "confirmation_intervals.csv"))
subset(x, family == "pairs" & outcome == "by20" &
         area %in% c("South East minus North West", "South West minus North West"),
       select = c(area, estimate, original_lower, original_upper,
                  diagnostic_lower, diagnostic_upper, changed))
table(x$family, x$changed)
```

In the `pairs` rows, the second zone’s cohort change is subtracted from the first zone’s change. The field `changed` indicates a switch in whether the interval contains zero. `sets_excluding_zero` counts the smaller sets whose intervals exclude zero. This count measures sensitivity to the resampling draws and does not give the probability that a real difference exists. Use the reference series to reproduce the displays and the separate confirmation series to assess precision.

### Optional publication tables and vector graphics

R supplies all estimates. Python reads aggregate CSV files only. The reference graphics used Python 3.12.16 and the versions in [requirements.txt](requirements.txt). Supply locally licensed TrueType text fonts. Font files are not included. The defaults use Arial and Arial Bold in the macOS supplemental fonts folder. A different font with suitable Unicode coverage, such as Liberation Sans, can be supplied as follows. Check the actual filenames on the local machine.

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
export PLOT_FONT_DIR="/usr/share/fonts/truetype/liberation2"
export PLOT_REGULAR="LiberationSans-Regular.ttf"
export PLOT_BOLD="LiberationSans-Bold.ttf"
python paper/tables.py
python paper/figures.py
```

Alternatively set `PAPER_EXPORT=1` and `PYTHON_BIN` to the path to the Python interpreter before running `STAGE=all` or `STAGE=final`. The driver exports the displays after the R checks. The public scripts reproduce the six numerical tables, their notes and the three figures. They do not generate a manuscript, author page or correspondence.

## Run stages and recovery

| STAGE | Scope |
|---|---|
| `describe` | Reconstruct the sampling frame and generate all descriptive results, including the composition and matched-age analyses. No survival-model refits. |
| `models` | Full-data and 1,000 replicate fits of the seven core specifications, with checkpointing. |
| `shape` | Additional cohort-specific time-spline sensitivity using the same resamples. |
| `final` | Recompute descriptive outputs, read both completed sets of checkpoints, verify intervals and export all summaries and diagnostics. |
| `all` | Run the full sequence. This is the default. |

`CORES` sets the number of forked workers on Unix-like systems. The default is two. The random draws are generated before work is split between processes. `JBS_OUT` defaults to `output`. Keep it private. Do not commit logs, checkpoints or derived files. Avoid running two writers for the same stage in a shared output directory.

* **Missing, duplicate or changed files.** Obtain the matching release or check the year directories. Do not edit the manifest simply to silence a mismatch. A later DHS release requires a documented new analysis.
* **Interrupted run.** Correct the cause and restart the same stage with the original settings. The program validates the recorded code, package and randomisation information and skips existing draws. Failed fits remain in the attempt log.
* **Checkpoint mismatch.** Use a fresh `JBS_OUT`. Keep the previous run separately for audit. Avoid deleting or editing selected failed draws.
* **Failure threshold.** Each specification needs at least 950 successful attempts out of 1,000. Paired comparisons also require at least 950 common draws. Inspect status and warnings before interpretation. A stopped run is incomplete.
* **Fonts or export errors.** The R summaries can be inspected without Python. Correct the font paths or install the pinned packages, then rerun the two Python scripts.

## How the analysis works

The working plan selected the six survey rounds listed above. The 1999 survey was outside this series. The survey dates refer to the full study, while the two cohort comparisons use different subsets of rounds.

### Samples, time and education

The data contain women aged 15–49 at interview. The historical description groups respondents by decade of birth. The recent comparison includes complete cases born in 1980–89 and 1990–99 who were at least 20 at interview. The earlier working-plan comparison uses 1950–59 and 1990–99, including those interviewed before 20. Those samples overlap. They must not be added together.

* First live birth is dated with `V211` and `V011` when `V201` indicates a birth. Otherwise follow-up ends at interview (`V008`). Age is the difference of century-month codes divided by 12. The primary percentages include the indicated birthday month. Separate calculations count only earlier months.
* Education meets the study threshold if `V133` is at least seven valid years or `V106` is secondary or higher. Values of `V133` above 30 are treated as unknown. A positive category can establish the threshold even if years are missing. A lower category with unknown years is unclassified. The analysis uses complete cases for schooling and religion, with explicit counts. A sensitivity drops this filter for observed first births.
* Zone is the survey residence at interview. In 1990 historical state names are mapped to approximate later zones. Time-varying residence histories cannot be inferred. No mapping files are used. Religion is grouped as Christian, Muslim or other/none. A joint model also records evidence of first union before 18 from `V511`. Unknown union age is grouped with no recorded early union.
* The survival calculation uses age 10 as the time origin and 30 as the upper limit. Observations at or below 10 are floored to 10.01 to allow positive log time. The observed milestone comparisons use the reported months. A sensitivity excludes records below this floor.

### Sampling and uncertainty

Each round retains its original normalised individual weights (`V005 / 1,000,000`). These pooled survey weights define the sample mixture. They do not reconstruct the size of the population in each survey year. Interview-age bands, equal weighting of shared surveys and a single-survey comparison show sensitivity to this choice.

The resampling frame is assembled before restricting age, cohort or completeness. Primary sampling unit (PSU) identifiers are nested in survey. IR and HR assignments must agree. The 2008 strata are the 36 states and the Federal Capital Territory crossed with urban or rural residence. Other rounds use `V022`. The four source strata containing one responding PSU are combined by geography for variance estimation. The 1990 combinations were 41 with 40, and 91 with 80, within state and residence. The 2013 combination was 60 with 59 in the same state across residences. Point weights are unchanged.

The code draws one fewer PSU than the stratum size with replacement using integer indices. Each selection count is multiplied by the number of PSUs divided by one less than that number. This Rao–Wu rescaled bootstrap approximates first-stage sampling with replacement. It preserves empty domains and does not apply a finite population correction. Generation uses `L'Ecuyer-CMRG` with seed `20261020` and 1,000 common replicates. The same multipliers enter model fitting, standardisation, direct comparisons and partitions.

Pointwise limits are the empirical 2.5th and 97.5th percentiles with linear interpolation (R type 7). The principal age comparisons also report simultaneous limits. The critical value is the 95th percentile of each draw’s largest absolute departure from the point estimate divided by the bootstrap standard error for that contrast. Families contain 28 within-area changes or 60 differences of changes for each cohort pair. These bounds cannot undo selection of a post hoc question.

### Direct comparisons and composition

The four indicators are first live birth by ages 15, 18 and 20 and first birth after 15 through 20. The last measure subtracts the percentages by 15 from those by 20 in the same denominator. It is not conditional on being birth-free at 15. All cohort differences subtract the earlier estimate from the later one. Pairwise contrasts subtract the change in the second zone from the change in the first.

The symmetric two-factor decomposition follows [Kitagawa (1955)](https://doi.org/10.1080/01621459.1955.10501299). For each zone, multiply the change in the zone’s weight share by the mean of its two rates. Sum these products to obtain the composition term. Multiply each change in rate by the mean weight share and sum to obtain the within-zone term. Repeat within zones by education. Reversing the nesting order provides a second description of the same overall change. Shares and rates are recomputed under every draw.

The matched-age comparison uses 2008 and 2018. Each completed age from 20 to 27 receives one eighth of each cohort’s mass. The common zone distribution is estimated separately within age. This controls the distribution of interview age within the selected range. Period, cohort membership, recall and migration can still differ.

### Fitted restricted means

A weighted logit models the binary schooling indicator. A multinomial version models schooling and recorded early union jointly. The outcome model is a log cumulative hazard model with a natural spline in log time, a cohort-by-schooling interaction and adjustment for zone, religion, urban residence and survey round. Full-fit spline knots remain fixed within each specification. The main model uses four degrees of freedom. The zone model includes interactions with zone. Additional fits vary the schooling definition, omit 1990 or change the degrees of freedom. The later-cohort restriction to 2008 onward is redundant and is verified in code.

For each profile of the adjustment variables, calculate ten years plus the integrated birth-free survival probability over the next twenty years. `Q(a,b)` averages those predictions using the fitted first-birth pattern for cohort `a` and the fitted schooling distribution for cohort `b`. The pooled covariate distribution stays fixed within each draw. Zero denotes the 1950s, one the 1990s.

| Quantity | Calculation |
|---|---|
| Total fitted difference | Q(1,1) − Q(0,0) |
| Schooling component with the later pattern | Q(1,1) − Q(1,0) |
| Corresponding remainder | Q(1,0) − Q(0,0) |
| Schooling component with the earlier pattern | Q(0,1) − Q(0,0) |
| Corresponding remainder | Q(1,1) − Q(0,1) |
| Difference between the two orders | Later-pattern component minus earlier-pattern component |

The ratio in the national model is a unitless diagnostic. The program suppresses it if the total contrast’s interval includes zero or a denominator is too small to compute it reliably. The sum of the two components is fixed for a given fit. The components themselves depend on the order. The joint model cannot isolate the contribution of union timing. The alternative curve model allows different age patterns by cohort and was added after checking agreement of the original model with the observed milestone percentages.

**Interpretation matters.** The two historical cohorts share only one survey and have widely different ages at interview in that round. Many combinations of covariates require extrapolation. Stronger in-sample agreement cannot repair those limitations. The [change record](ANALYSIS_CHANGES.md) distinguishes working-plan analyses from additions prompted by earlier results. It is not a prospective registration.

## File guide

| Code | Purpose |
|---|---|
| [run_all.R](run_all.R) | Load the inputs, generate the resampling matrix, select stages and manage checkpoints |
| [run_precision.R](run_precision.R) | Run just the precision checks from the authorised recodes |
| [09_precision.R](R/09_precision.R) | Generate and check the reference, pilot and confirmation limits for the direct comparisons |
| [00_intervals.R](R/00_intervals.R) | Check percentile calculations with independently interpolated order statistics |
| [01_data.R](R/01_data.R) | Verify recodes, harmonise records, build the complete frame and generate rescaled PSU weights |
| [02_models.R](R/02_models.R) | Fit the seven core specifications and calculate both orders of the model-based contrasts |
| [03_describe.R](R/03_describe.R) | Sample flow, support, Kaplan–Meier estimates, direct differences, schooling strata and zone pairs |
| [03b_composition.R](R/03b_composition.R) | Within-zone and compositional comparisons in both nesting orders |
| [03c_aligned.R](R/03c_aligned.R) | Matched completed interview ages in two surveys a decade apart |
| [04_export.R](R/04_export.R) | Fit status, components, coefficients and paired intervals |
| [05_validate.R](R/05_validate.R) | Independent weighted tabulations, Taylor standard errors, direct survival predictions and identity checks |
| [06_diagnostics.R](R/06_diagnostics.R) | Integration precision, fitted milestone percentages and sensitivity of percentile endpoints to the draw subset and fitting warnings |
| [07_shape.R](R/07_shape.R) and [08_shape_export.R](R/08_shape_export.R) | Post hoc cohort-specific time curves, matched refits and paired comparison with the original model |
| [paper/estimates.py](paper/estimates.py) | Unique-key lookups and display precision |
| [paper/tables.py](paper/tables.py) and [paper/figures.py](paper/figures.py) | Manuscript table CSVs and notes, vector PDFs, local previews and source traces |

### Where the paper’s results come from

Paths below are relative to `JBS_OUT`. Each aggregate file has a header row. `est` is the full-data value, `lo` and `hi` are the pointwise endpoints and `se` is the bootstrap standard error. Where present, `sim_lo` and `sim_hi` are the simultaneous endpoints. `NA` means the field does not apply or was unavailable. The row labelled `Nigeria` is the weighted national estimate. The matched-age row `Nigeria_fixed_zone` also holds zone composition common within completed age.

| Display | Main output files |
|---|---|
| Table 1 | `round_flow.csv`, `flow.csv`, `cohort_survey.csv`, `main_composition.csv` |
| Table 2 | `observed.csv`, `denominators.csv` |
| Table 3 | `composition.csv`, `zone_partition.csv`, `cell_rates.csv` |
| Table 4 | `composition.csv`, `band_support.csv`, `matched_ages.csv`, `matched_cells.csv` |
| Table 5 | `model_components.csv`, `shape_components.csv`, `shape_minus_original.csv` |
| Table 6 | `zone_support.csv`, `model_components.csv`, `observed.csv`, `changes.csv` |
| Figure 1 | `changes.csv`, earlier decade 1980, sample `reached20`, simultaneous intervals |
| Precision check | `precision/confirmation_intervals.csv`, all 88 simultaneous intervals and both age-20 contrasts in the text |
| Figure 2 | `between_zones.csv`, earlier decade 1980, outcome `by20`, original 1,000-draw simultaneous intervals |
| Figure 3 | `schooling.csv` and `cell_rates.csv`, sample `reached20`, pointwise intervals |

For Table 1, missing religion is counted after the schooling exclusions. In Table 3, the two within-cell terms use different orders of grouping. For Table 6 the directly observed restricted mean also uses the 10.01-year minimum. In the joint model, an unrecorded union age does not establish that a respondent had no early union, especially if she had yet to reach 18. The `no_union_age` field of `cohort_profile.csv` counts all absent ages, including inapplicable cases.

The analysis also writes `km.csv`, `age_support.csv`, `overlap.csv`, `ranks.csv`, `cohort_profile.csv`, `coefficients.csv` and `model_differences.csv`. The file `sap3_primary_estimand.csv` preserves the original working-plan focus on restricted means and absolute components. The optional displays are in `tables/` and `figures/`. Source traces in `provenance/` record the input rows used to construct the displays.

### Review before using results

1. Inspect `design.csv` and `resampling_checks.csv`. The frame should contain 5,211 responding PSUs and 611 final variance strata. A draw samples 4,600 indices before rescaling. No PSU should be permanently omitted from the resampling matrix.
2. Check `fit_counts.csv`, `fit_status.csv`, `joint_completion.csv`, `shape_checks.csv` and `shape_status.csv`. Draw 0 is the point fit. Core intervals use common successful replicates across the seven specifications. Differences between model shapes use the paired intersection.
3. Examine `descriptive_validation.csv`, `taylor_check.csv`, `explicit_grid_check.csv` and `integration_check.csv`. The grid calculation verifies the computational shortcut, not the scientific assumptions. Review `milestone_fit.csv` and `shape_fit.csv` for absolute discrepancies against observed data. These are in-sample checks.
4. Save the settings and session information with the private analysis. `bootstrap_settings.csv` includes the random seed and a digest of the complete multiplier matrix. `R_session_final.txt` records the computational environment. Keep the log, checkpoints and outputs in protected storage.

### How to interpret fitting warnings

Fits are retained when the optimisers return success, the required parameters and predictions are finite and the model checks pass. A warning can still signal a sparse combination of predictors. Review the saved messages by specification and replicate, especially in the zone interaction model and the model without 1990. Convergence alone cannot show that the coefficients are well estimated.

The post hoc check in [06_diagnostics.R](R/06_diagnostics.R) repeats the component intervals on a common subset. It removes the entire paired draw if any of the seven core specifications raised a warning. The file `warning_sensitivity.csv` gives original and alternative endpoints, numbers excluded and retained, and the largest absolute endpoint change for each quantity. Each row uses its own units. If fewer than 950 draws remain, the alternative endpoints are left missing. This check assesses numerical sensitivity and does not replace the primary intervals or remove the limitations of extrapolation.

## Data governance and citation

The repository provides code and input fingerprints only. No survey microdata or individual-level derived records are distributed. The [DHS data portal](https://dhsprogram.com/data/) describes current access arrangements. The [2023–24 survey catalogue](https://microdata.worldbank.org/catalog/8029/study-description) also documents the access conditions for that round. The repository confers no permission to redistribute them. Never attach restricted files to a public issue.

Cite the associated study by its title above, with final publication details when available. To identify a specific code version, use the GitHub commit permalink and record its full revision identifier. Cite the applicable Nigeria DHS final reports for data provenance. The design-based resampling follows the approach of [Rao and Wu (1988)](https://doi.org/10.1080/01621459.1988.10478591). The outcome model follows [Royston and Parmar (2002)](https://doi.org/10.1002/sim.1203).

OpenAI Codex (GPT-6) assisted with the revised analysis scripts, quality checks, figure and table code and documentation. R computes all survey estimates and intervals from the authorised data.

