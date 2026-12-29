# Liver fat, BMI and left ventricular mass: analysis code

Code, harmonised inputs and reference results for the paper

> **Hepatic steatosis, obesity and cardiac remodelling: left ventricular mass follows body mass index rather than liver fat**

The study applies multivariable Mendelian randomisation to published GWAS summary statistics. Liver proton density fat fraction (PDFF) and body mass index (BMI) enter the same model. The primary outcome is absolute left ventricular (LV) mass in grams. The repository contains summary-level data only.

## Run

Use Python 3.12. Once the packages are installed, everything runs offline.

```bash
python3 -m pip install -r requirements.txt
python3 reproduce.py --workers 2
```

This takes about two minutes on two cores. The script checks the SHA-256 of every file in `analysis/`, repeats the selection of instruments and all model fits in a new folder `runs/MR_*`, and compares 23 result tables with `reference/`. It ends with `PASS`; `checks.csv` lists each comparison.

| Command | Purpose |
|---|---|
| `python3 reproduce.py --quick` | Skip the 8 × 10,000 bootstrap samples |
| `python3 reproduce.py --lvmi-hc3-only` | Repeat only the indexed LV mass and HC3 analyses (Tables S4a–S4d and S5, Data S6) |
| `python3 reproduce.py --r` | Also repeat the R checks of the IVW models (needs R with MVMR 0.4.9). Without it, the stored R results are used |
| `python3 -B -m unittest discover -s tests -v` | Independent checks of the reference tables and of the values drawn in Figure 2 |
| `Rscript LVM_116.R` | Refit the primary model in base R, with the 116 variants embedded in the script |

Three input tables serve more than one step. They are stored once and `reproduce.py` copies them into place, so run the steps through `reproduce.py` rather than one by one.

Figures 1 and 2 were drawn with Python 3.13 and Matplotlib 3.11.

```bash
python3 -m pip install matplotlib==3.11.2
python3 figures/make_figures_1_2.py
```

## Where the results are

| Paper | File in `reference/` | Code in `analysis/` |
|---|---|---|
| Table 2 | `PDFF_overview.csv`; BMI estimates in `core/MVMR/results/summary.csv` (model B) and `extended/results/coefficients.csv` (models S, T, ST) | `core/MVMR`, `extended` |
| Table 3 | `liver/estimates.csv`, `liver/exclusion.csv` | `liver_control.py`, `liver_sensitivity.py` |
| Table S1 | counts from `core/MVMR/results/selection.csv` (`model` = `primary`) | `core/MVMR/run.py` |
| Tables S2a, S2b | `core/univariable/output/summary.csv`, `core/MVMR/results/liver_only.csv` | `core/univariable`, `core/MVMR` |
| Tables S3a, S3b | `extended/results/conditional_F.csv`, `extended/results/heterogeneity.csv`; model B in `core/MVMR/results/summary.csv` and `mechanics/results/strain_checks.csv` | `extended`, `core/MVMR`, `mechanics` |
| Tables S3c, S7 | `extended/results/coefficients.csv`, `mechanics/results/strain_checks.csv` | `extended`, `mechanics` |
| Tables S4a–S4d, S5 | `lvmi_hc3/Table_S4a.csv` to `lvmi_hc3/Table_S5.csv` | `core/MVMR/lvmi.py`, `core/MVMR/lvmi_hc3.py` |
| Table S6 | `pleiotropy/results/sensitivity.csv` | `pleiotropy` |
| Data S1 | `core/MVMR/results/instruments.csv` (`model` = `primary`) | `core/MVMR` |
| Data S2 | not stored here; each run writes it to `runs/MR_*/extended/results/fits/` | `extended` |
| Data S3 | `core/MVMR/results/selection.csv`, `extended/results/selection.csv` | `core/MVMR`, `extended` |
| Data S4 | `core/MVMR/results/leave_one_out.csv` | `core/MVMR` |
| Data S5 | `liver/harmonisation.csv` | `liver_control.py` |
| Data S6 | `lvmi_hc3/Data_S6_LVMI.csv` | `core/MVMR/lvmi.py` |
| Figure 2 | values from the tables above | `figures/make_figures_1_2.py` |

Files named `R_*.csv` hold the R results. Columns ending in `_HC3` hold leverage-adjusted estimates; interval and P value columns without that suffix use multiplicative random effects.

## Models

| Model | Exposures | Variants for LV mass |
|---|---|---|
| B (primary) | PDFF, BMI | 116 of 220 candidates: 8 selected for PDFF, 108 for BMI |
| S | PDFF, BMI, systolic blood pressure | 189 |
| T | PDFF, BMI, genetic liability to type 2 diabetes | 161 |
| ST | all four | 206 |

All models are inverse-variance weighted regressions without an intercept, with multiplicative random effects; HC3 standard errors are reported alongside. The primary test is PDFF on LV mass in model B. The 18 extended-model tests are Bonferroni-corrected within outcome tiers (3, 6 and 9 tests).

Indexed LV mass (LVMI) uses the 116 model B variants without reselection. `lvmi.py` matches them by rsID, position and alleles in the GRCh37 file and confirms the aligned values against the GRCh38 file. LVMI comes from the same participants as LV mass, so it is not a replication.

## Data

| Data | Source | Details |
|---|---|---|
| PDFF | [GCST90446650](https://www.ebi.ac.uk/gwas/studies/GCST90446650) | UK Biobank, European ancestry, n = 36,394, not adjusted for BMI. Effects are per 1 transformed SD, which does not equal one percentage point of liver fat. Covariates come from the original GRCh37 metadata; the rows were extracted from the harmonised GRCh38 file of the same study. |
| BMI | [GCST90624699](https://www.ebi.ac.uk/gwas/studies/GCST90624699) | Estonian Biobank, n = 204,747, inverse-normal transformed. |
| SBP | [UK Biobank field 4080](https://biobank.ndph.ox.ac.uk/showcase/field.cgi?id=4080) · [Neale Lab](https://github.com/Nealelab/UK_Biobank_GWAS) | Round 2 results, 4080_raw, both sexes, n = 340,159. Adjusted for 20 principal components, sex, age, age squared and the interactions of sex with age and age squared; not adjusted for BMI. Automated readings in mmHg, which should not be read as untreated blood pressure. |
| T2D | [FinnGen R12 methods](https://finngen.gitbook.io/documentation/r12/methods/phewas) · [endpoint](https://r12.risteys.finngen.fi/endpoints/T2D) | Standard T2D endpoint, 82,878 cases and 403,489 controls in the GWAS manifest. Adjusted for sex, age, 10 principal components, genotyping chip and batch; not adjusted for BMI. Log odds, reflecting genetic liability. |
| Primary outcome: LVM | [GCST90244711](https://www.ebi.ac.uk/gwas/studies/GCST90244711) | Absolute LV mass, g. n = 43,230, several ancestry groups, predominantly European. |
| Sensitivity analysis: LVMI | [GCST90244710](https://www.ebi.ac.uk/gwas/studies/GCST90244710) · [Khurshid et al.](https://doi.org/10.1038/s41467-023-37173-w) | Same study and same 43,230 participants as LVM. LV mass divided by body surface area (Du Bois formula), g/m². Model B only; the BMI coefficient is kept for checking. GRCh37 is the input and GRCh38 the cross-check. |
| Secondary outcome: LVEDV | [Pirruccello et al.](https://doi.org/10.1038/s41467-020-15823-7) · [summary statistics](https://personal.broadinstitute.org/ryank/MRI_lvedv_filtered.zip) | Unindexed LV end-diastolic volume, transformed SD. ALLELE1 is the effect allele. The paper reports 36,041 participants; the N column of the file gives 36,042. |
| Secondary outcome: WT | [Tadros et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC11906354/) | GCST90435264, mean end-diastolic wall thickness over 16 LV segments. The GWAS adjusted for body surface area and mean arterial pressure, so only the PDFF estimate is reported. |
| Exploratory outcomes: PDSR_L, PDSR_R | [Thanaj et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC7612636/) | GCST90019013 and GCST90019014, longitudinal and radial peak early-diastolic strain rate, on the effect scale of the GRCh37 files. The discovery sample size in the catalogue is not a per-variant sample size. |
| Exploratory outcome: MVR | [Nicholls et al.](https://doi.org/10.1038/s41467-026-69982-0) | GCST90797579, LV mass-to-volume ratio, transformed SD. The GWAS adjusted for height and weight, so only the PDFF estimate is reported. |
| Positive control | [FinnGen R12 manifest](https://storage.googleapis.com/finngen-public-data-r12/summary_stats/finngen_R12_manifest.tsv) | K11_FIBROCHIRLIV, liver fibrosis and cirrhosis, 2,653 cases and 485,213 controls. GRCh38; ALT is the effect allele and beta is a log odds ratio. |
| Sensitivity analysis: BMI-adjusted PDFF | [GCST90994130](https://www.ebi.ac.uk/gwas/studies/GCST90994130) | n = 71,488. Used only for alternative instrument definitions. |
| Sensitivity analysis: GIANT BMI | [Locke et al.](https://doi.org/10.1038/nature14177) | 77 lead variants, used for selection alone or for both selection and estimation. |
| LD reference | [1000 Genomes Phase 3](https://zenodo.org/records/7768714) | 489 European individuals for the multivariable analyses and 503 for the univariable analyses. |

The rows in `analysis/` were extracted from these releases: candidate and genome-wide significant variants, their outcome associations, LD pairs, and background variants used to estimate the PDFF–SBP error correlation. The extraction itself is not part of this repository. `run.py` selects the BMI lead variants again from all genome-wide significant Estonian Biobank associations; the SBP and T2D lead variants are supplied as selected.

Most GWAS Catalog files are available under CC0 or the EMBL-EBI terms of use; the study page of each accession states its terms. The Neale Lab results may be used without restriction. The LVEDV results are openly available for download, and their source paper states no licence. We thank the participants and investigators of UK Biobank, the Estonian Biobank and FinnGen, and the authors of the contributing studies.

## Licence

The code is released under the MIT licence (see [LICENSE](LICENSE)). The GWAS extracts remain under the terms of their original sources.
