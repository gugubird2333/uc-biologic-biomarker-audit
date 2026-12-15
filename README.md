# UC biologic biomarker audit

Research snapshot of the v1.0.0 analysis freeze. We examine cohort independence, cell composition and treatment interactions in ulcerative colitis. Expression matches are putative overlaps. They do not establish identity. An association with nonresponse does not show differential treatment benefit.

## Regenerate all figures

From the repository root use Python 3 and R (tested with R 4.5.2 on Windows, Arial, Cairo support and the R packages cowplot, ggplot2 and ragg). See environment/ for session records. Set RSCRIPT to the executable if Rscript is outside PATH. Set R_LIBS_USER if needed.

    python redraw.py redrawn

Choose a new destination. The script stages the frozen plotting inputs in a temporary directory and produces six main and three supplementary figures in PNG and PDF. Fonts and graphics libraries can affect rendering. The two plot_only files contain unlinked gene values ordered separately within groups for Figure 6. Never pair their rows across genes, visits or samples or use them to fit models.

## Evidence map

Paths below are under outputs/ unless specified. The original analysis scripts include exploratory stages. Do not run them alphabetically or against a frozen working directory. Use a separate workspace for upstream work.

|Display|Analysis scripts or folders|Plot inputs and rendering|
|---|---|---|
|1, Table 1|scripts/01_audit.R, 02_bulk.R, Overlap/01_core.R through 03_controls.R|UC_5fig/data pairs, summary and control draws, UC_5fig/figures.R|
|2, S1 table|Bias/01_pool.R, 02_leak.R, 03_checks.R|pool, leakage, transfer, disjoint via UC_5fig/figures.R|
|3, S1 figure, S2 table|scripts/03_cells.R, 04_scissor.R, Phase1B/scripts, Freeze, Phase56/perm.R and summary5.R|correlations, null1000, reliability1000 via UC_5fig/figures.R|
|4, Table 2, S3 and S4 tables|Phase4/01_models.R and 02_cv.R, work/rev/precision at repository root|joint via UC_5fig/figures.R|
|5, S3 figure, S5 table|Phase56/reference.R, experiment.R, full.R, budget.R, final6.R and Calibration/full.R, summary.R|Calibration/plot.R and UC_5fig/supp.R|
|6, S6 and S7 tables|IG_pair_v3/extract.R, rematch.R, discovery.R, effects.R and audit/threshold*.R|IG_pair_v3/plot.R|
|S2 figure|West/run.R and related scripts|West/plot.R|

## Data and limits

* audit/GEO.csv links the source series. audit/raw_hashes.csv identifies local source file versions. audit/Table*.csv contains the frozen tables. See Phase56/design.csv under outputs for simulation settings.
* audit/baseline_putative.csv and audit/followup_putative.csv use public GEO identifiers. Follow-up matches are indexed by baseline identifiers. Drop17 uses longitudinal concordance and Drop21 uses baseline matching. Use each side only in its respective dataset. No re-identification is intended.
* The public reproduction target is figure rendering from derived inputs. Raw matrices, individual clinical ledgers, model objects, local R libraries and permutation caches are excluded. Historical scripts depend on these local files, working directories and intermediate outputs. Some relative work paths have been normalized for distribution. The threshold scripts require the historical work/fa staging layout. verify_cache.R requires the original outputs/Final_Audit and work caches. A fresh end-to-end model fit was not tested.
* The four Scissor models each have one observed fit and 1,000 fixed-parameter permutations. Tuning was outside the permutation loop. Simulation calibration includes early stops. Treat incomplete runs as bounds. Consult the frozen tables for endpoint-specific analyses. West is an extension.
