# Analyses of the revised manuscript

All analyses run from `data/qc_measurements_2026-01_2026-07.csv` (70 948 results for the 18 measurands; nucleated red blood cells excluded). Each folder holds `scripts/` and the `results/` they produced. Paths below are relative to this folder; `<repo>` is the repository root. Python 3.12+ with numpy, pandas, scipy and statsmodels; R 4.3.3 with lme4 1.1-35; Node 18+ for the tool checks; LibreOffice for the spreadsheet check.

Table numbers in script comments follow the working numbering: "Table 2" is manuscript Table 1 (rules) and "Table 3" is manuscript Table 2 (retrospective application).

| Folder | Content | Manuscript |
|---|---|---|
| `validation/` | Calculation engine of the tool (HTML and JSX), `analysis/hier2.py` and the spreadsheet compared with an exact SciPy reference over 3 450 conditions, Monte Carlo simulation (10^6 runs per condition, seed 20261211), published power functions and the study panel; multirule (1-3s/2-2s/R-4s) sensitivity analysis for the final rules (`multirule_final.py`; `multirule_sensitivity.py` is the earlier run on the initial-derivation rules) | Table S1, Table S2 |
| `variance_components/` | Nested ANOVA variance components (analyser, analyser x lot, day, within-day), reproducibility CV with Satterthwaite CIs, REML check in R, rules under each imprecision estimate | Table S3, Table S4 |
| `tea_clinical/` | Biological variation tiers (optimal, desirable, minimum) per measurand and the allowable total error chosen by clinical need; rule selection | Table 1, Table S8 |
| `ped_p2/` | Error detection under an equal proportional shift, per level, with the shift at one level only, against the biological allowable bias and with the reproducibility CV at its 95% limits; retrospective application with Wilson CIs | Table 1, Table 2, Tables S5-S7, Table S9 |
| `normality_and_figures/` | Normality of control results, analyser deviation recalculated on the 70 948 results, revised figures | Figures 1-3, Figures S1-S2 |

## Run order

    # 1. software validation
    node validation/scripts/tool_eval.js <repo>/tool/iqc-rule-designer.jsx <repo>/tool/iqc-rule-designer.html out/tool_grid.csv
    python3 validation/scripts/reference.py <repo>
    python3 validation/scripts/excel_eval.py <repo>/excel/Kontrolregler_v1.1_template.xlsx
    node validation/scripts/anchors_and_panel.js <repo>/tool/iqc-rule-designer.html <repo>/results/final_TEa_and_rules.csv out
    python3 validation/scripts/multirule_sensitivity.py
    # after step 4 (ped_p2): multirule for the final rules (Table S2)
    python3 -I validation/scripts/multirule_final.py ped_p2/results/table2_eqshift.csv variance_components/results/variance_components.csv out/multirule_final.csv

    # 2. variance components
    python3 -I variance_components/scripts/vc_analysis.py <repo>/data/qc_measurements_2026-01_2026-07.csv out
    Rscript variance_components/scripts/reml_check.R <repo>/data/qc_measurements_2026-01_2026-07.csv out/variance_components.csv out/reml_check.csv

    # 3. allowable total error by clinical need and rule selection
    python3 -I tea_clinical/scripts/tiers.py variance_components/results/variance_components.csv out/tiers.csv
    python3 -I tea_clinical/scripts/table2_clinical.py variance_components/results/variance_components.csv <repo>/results/final_TEa_and_rules.csv out/tiers.csv A out/table2_final.csv tea_clinical/results/manuscript_rules.csv lab

    # 4. error detection, final rules and retrospective application
    python3 -I ped_p2/scripts/ped_analysis.py tea_clinical/results/table2_final.csv variance_components/results/variance_components.csv tea_clinical/results/tiers.csv out
    python3 -I ped_p2/scripts/retro_new.py <repo>/data/qc_measurements_2026-01_2026-07.csv variance_components/results/variance_components.csv ped_p2/results/rules_eqshift.csv out/retro_eqshift.csv

    # 5. normality and figures
    python3 -I normality_and_figures/scripts/normality.py <repo>/data/qc_measurements_2026-01_2026-07.csv out
    python3 -I normality_and_figures/scripts/deviation_rerun.py <repo>/data/qc_measurements_2026-01_2026-07.csv out

Each script prints its usage line when run without arguments. The final rule table is `ped_p2/results/table2_eqshift.csv` and the retrospective table `ped_p2/results/table3_retro_wilson.csv`.

## Supporting Information

`supplement/make_supp.py` assembles Tables S1–S10 from the result files above into Markdown (`python3 -I supplement/make_supp.py <repo> out/supp.md`); `pandoc` and `supplement/post_supp.py` turn it into the Word file.
