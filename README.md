# bNMF-Weighted-PRS

Cluster-specific polygenic risk scores (PRS) for heart failure (HF), evaluated in the **All of Us (AoU) Research Program**. Prior Bayesian non-negative matrix factorization (bNMF) identified four clusters: **Reduced LVEF**, **Cardiac remodeling**, **Atherosclerosis**, and **Obesity**. Each variant has a cluster-specific weight, which is used to weight its contribution to that cluster's PRS. LVEF denotes left ventricular ejection fraction.

This repository starts with the exported variant weights. It provides notebooks to calculate PRS, test associations with twelve recorded diseases, and compare associations with sixteen continuous traits. The upstream bNMF fitting, cluster interpretation, variant selection, genotype preparation, and participant-covariate preparation are not implemented here.

**Reproduction scope:** the instructions below describe how to rerun the downstream analysis in an appropriately configured AoU workspace. The repository contains weights and aggregate results, but does not contain participant genotypes, participant PRS, covariates, or EHR records. Exact numerical reproduction also requires the original input datasets and preprocessing choices.

## Repository contents

| Path | Purpose |
| --- | --- |
| [weight_files/](weight_files/) | Compressed variant-weight tables; four main clusters and three single-variant residual scores. |
| [LS.03.calculate_PRS_v9_BNMF_WEIGHTS.ipynb](scripts/LS.03.calculate_PRS_v9_BNMF_WEIGHTS.ipynb) | Align weights to chromosome-level PLINK 2 files, score participants, sum across chromosomes, and assemble a PRS matrix. |
| [LS.07.cluster_to_disease_associations_forest_plots.ipynb](scripts/LS.07.cluster_to_disease_associations_forest_plots.ipynb) | Define disease outcomes from OMOP diagnoses, fit logistic models, and draw the forest plot. |
| [LS.07.hf_radar_chart_multiancestry_with_renin.ipynb](scripts/LS.07.hf_radar_chart_multiancestry_with_renin.ipynb) | Extract continuous phenotypes, fit linear models, and draw the radar charts. |
| [results/](results/) | The two PNG figures and their full association tables as TSV files. |

Some notebook titles, comments, and paths retain `CAD`, `megan_lvedv_5_clusters`, or other names from earlier analyses. For the results described here, use the four HF cluster scores listed above and configure paths explicitly.

## Methodology

### Constructing the cluster scores

For participant `i` and cluster `k`, the raw score is:

```text
PRS(i, k) = sum over matched variants v of [cluster_weight(v, k) × risk-allele dosage(i, v)]
```

The scoring coefficient is the nonnegative **`cluster_weight`**. The counted allele is **`risk_allele`**, which may differ from `effect_allele`. The GWAS `beta` column is retained in the weight files but is not multiplied into the score.

The scoring notebook matches variants by `chromosome` and `base_pair_location`, checks the reported allele pair against PLINK REF/ALT, and scores the aligned risk allele. It accepts direct and swapped allele pairs; optional strand complementation is disabled by default. Rows with invalid weights or risk alleles, unmatched positions, or incompatible allele pairs are excluded. Repeated matched variant IDs are reduced to the row with the largest weight.

PLINK 2 calculates scores separately for autosomes 1–22. The notebook sums chromosome-level **score sums**, rather than score averages, to produce a genome-wide score for each cluster. It leaves PLINK's default missing-genotype mean imputation enabled; see the [PLINK 2 scoring documentation](https://www.cog-genomics.org/plink/2.0/score).

The bundled input sizes are:

| Weight file | Variant rows before genotype matching |
| --- | ---: |
| `Reduced LVEF.tsv.gz` | 12 |
| `Cardiac remodeling.tsv.gz` | 14 |
| `Atherosclerosis.tsv.gz` | 13 |
| `Obesity.tsv.gz` | 19 |
| `ABO residual.tsv.gz` | 1 |
| `ATXN2 residual.tsv.gz` | 1 |
| `LPA residual.tsv.gz` | 1 |

The three residual scores are not included in the reported four-cluster figures or testing families. Row counts above describe the supplied files, not confirmed numbers of variants successfully scored. Variant selection and any cluster-weight cutoff have already been applied upstream; the scoring notebook does not choose a new cutoff or perform LD clumping.

### Cohort and association models

Both association notebooks pool all ancestries. They join the participant PRS matrix to complete covariates, retain EHR-linked participants, and apply a supplied QC/relatedness exclusion list. There is no restriction to HF cases. Each score is standardized using its mean and sample standard deviation in the eligible base cohort, before outcome-specific complete-case selection.

Each model includes **one cluster PRS**, age at recruitment, binary-coded sex, and ten ancestry principal components (`PC1`–`PC10`). Models do not jointly adjust for the other cluster scores, an overall PRS, or diagnosed CAD/HF. Reported effects therefore represent associations per one standard deviation higher cluster PRS under this model specification.

- **Disease associations:** binomial logistic regression, reported as odds ratios (ORs) and nominal 95% confidence intervals. Cases require at least one qualifying dated diagnosis by default, using an OMOP seed concept and its valid standard descendants. Controls have no qualifying evidence; insufficient or undated-only evidence is excluded. All available diagnosis history is used, with no default date restriction. Outcomes can overlap and represent recorded diagnosis presence, rather than incident events or a validated multi-source phenotype.
- **Continuous-trait associations:** ordinary least-squares regression, using trait-specific complete cases. Measurements are selected within ±365 days of primary consent, with same-day medians and the nearest eligible date; ties favor on/after consent. Raw trait effects and confidence intervals are saved. The radar charts display signed `beta / SE`, which depends on both association magnitude and sample size.
- **Multiple testing:** Bonferroni correction at adjusted `P < 0.05`, separately across 48 disease tests (4 scores × 12 outcomes) and 64 continuous-trait tests (4 × 16). Skipped/failed models remain in the planned testing family. The forest plot's 95% confidence intervals are not multiplicity-adjusted.

Continuous phenotypes use explicit concept, unit, source, and plausibility filters in `MEASUREMENTS`. Lipids require same-day total cholesterol (TC), HDL-C, and triglycerides (TG); LDL-C is retained only on that selected panel date. Participants with a qualifying lipid-lowering drug **start** in the preceding 365 days through that date are excluded, without selecting a replacement panel. Non-HDL-C is `TC − HDL-C`, and the lipid ratio is `ln(TG / HDL-C)`.

BMI requires same-day height and weight. Blood pressure requires same-day SBP > DBP. A qualifying antihypertensive drug start in the same 365-day lookback adds 15 mmHg to SBP and 10 mmHg to DBP; pulse pressure is then adjusted SBP minus adjusted DBP. These rules use recorded drug starts, not confirmed adherence or exposure overlap. Waist circumference, potassium, LVEF, sodium, aldosterone, ACE activity, and plasma renin activity are selected independently without medication correction. Ingredient lists and measurement definitions are embedded in the radar notebook and saved table.

## Results

The saved analyses use AoU v9 inputs and record CDR dataset `wb-silky-artichoke-2408.C2025Q4R6`. The radar table records 530,192 participants initially, 525,407 after EHR linkage, and **482,525 after QC/relatedness exclusions**. All 48 disease models use 482,525 participants. Continuous-trait sample sizes vary with measurement availability and phenotype rules.

### Disease associations

![Forest plot of four cluster PRS associations with twelve diseases](results/disease_associations_forest_plot.png)

Points represent ORs per one-SD higher cluster PRS, with nominal 95% confidence intervals. The dashed line marks OR = 1; stars indicate Bonferroni-adjusted significance across 48 tests. Arrows indicate estimates or confidence intervals outside the displayed range of 0.90–1.15. All 48 saved models have status `ok`; **36 pass the adjusted significance threshold**.

Selected associations illustrate the cluster profiles:

| Cluster PRS | Outcome | OR (95% CI) | Adjusted P |
| --- | --- | --- | ---: |
| Reduced LVEF | Systolic HF | 1.144 (1.123–1.165) | 5.77e-46 |
| Reduced LVEF | Dilated cardiomyopathy | 1.271 (1.226–1.318) | 3.12e-37 |
| Reduced LVEF | Hypertrophic cardiomyopathy | 0.792 (0.756–0.830) | 1.43e-20 |
| Cardiac remodeling | Diastolic HF | 1.060 (1.043–1.077) | 8.06e-11 |
| Cardiac remodeling | Atrial fibrillation | 1.045 (1.032–1.058) | 3.14e-10 |
| Atherosclerosis | Coronary atherosclerosis | 1.092 (1.080–1.103) | 5.36e-60 |
| Atherosclerosis | Myocardial infarction | 1.079 (1.063–1.096) | 5.55e-22 |
| Obesity | Type 2 diabetes | 1.096 (1.086–1.105) | 6.64e-97 |
| Obesity | Diastolic HF | 1.104 (1.086–1.122) | 1.65e-30 |

All four scores are positively associated with broad HF after correction. The Reduced LVEF score has a distinct pattern of higher odds of dilated cardiomyopathy and lower odds of hypertrophic cardiomyopathy. The Atherosclerosis score shows prominent coronary and peripheral vascular associations, while the Obesity score is associated with diabetes and a broad range of cardiovascular outcomes. These patterns describe associations; differences between clusters have not been formally tested here.

Full estimates, case/control counts, diagnosis concept sets, model status, PRS scaling, and input provenance are in [disease_associations_forest_plot.tsv](results/disease_associations_forest_plot.tsv).

### Continuous-trait profiles

![Radar charts of four cluster PRS associations with sixteen continuous traits](results/hf_radar_chart.png)

The black ring marks `beta / SE = 0`: outward values are positive associations and inward values are negative. All panels share a signed scale from −25 to +25, with values outside it clipped for display. In particular, the Obesity score's BMI and waist statistics exceed +25; use the table for their full values. Stars indicate Bonferroni-adjusted significance across 64 tests. All 64 saved models have status `ok`; **21 pass the adjusted threshold**.

- **Reduced LVEF:** lower measured LVEF (−0.899 percentage points per SD of PRS; `n = 4,996`) and greater waist circumference.
- **Cardiac remodeling:** higher SBP (+0.653 mmHg per SD; `n = 440,880`), pulse pressure, BMI, and waist circumference; lower potassium, TC, and non-HDL-C.
- **Atherosclerosis:** higher LDL-C (+1.421 mg/dL per SD; `n = 56,655`), TC, non-HDL-C, SBP, and pulse pressure.
- **Obesity:** higher BMI (+0.644 kg/m² per SD; `n = 431,012`), waist circumference (+1.450 cm per SD; `n = 363,698`), SBP, pulse pressure, and ln(TG/HDL-C); lower HDL-C and TC.

Sodium, aldosterone, ACE activity, and renin activity do not pass correction for any cluster. Availability differs substantially: sodium has 208,042 observations, aldosterone 1,390, ACE 811, and renin activity 1,240. The sodium outcome has an unusually large saved SD (approximately 24,512 mmol/L); its current nonnegative-only bounds retain extreme values. Its estimates need measurement/outlier review before substantive interpretation. Revising the bounds constitutes a new analysis and may change the results.

Full coefficients, standard errors, signed statistics, sample sizes, adjusted P values, phenotype definitions, and cohort flow are in [hf_radar_chart.tsv](results/hf_radar_chart.tsv). Radar area is not a measure of overall risk, and signed statistics should not be compared as if they were standardized trait effect sizes.

## Reproducing the analysis

### 1. Prepare an AoU workspace and software

Use a Jupyter environment in the [AoU Researcher Workbench](https://www.researchallofus.org/data-tools/workbench/) with Controlled Tier genomic-data access, access to the relevant CDR, and a workspace bucket. Bring this repository into that workspace. Participant-level inputs and scoring outputs are used inside the Workbench.

The notebooks require Python with `numpy`, `pandas`, `matplotlib`, `statsmodels`, `google-cloud-bigquery`, and `IPython`; the scoring notebook also imports `plotnine`. BigQuery-to-pandas conversion requires `db-dtypes`; `pyarrow` and `google-cloud-bigquery-storage` can support the conversion path. Jupyter is needed for the notebook magic commands. For missing packages, an example notebook installation cell is:

```python
%pip install numpy pandas matplotlib statsmodels plotnine google-cloud-bigquery db-dtypes pyarrow google-cloud-bigquery-storage
```

Restart the kernel after installation if necessary. Install or make available **PLINK 2**, **`gsutil`**, and **`gcloud`** on the runtime's PATH. The association notebooks use `gsutil` for `gs://` reads/writes; the scoring notebook's final upload uses `gcloud storage cp`. Verify them from a Workbench terminal:

```bash
plink2 --version
gsutil version
gcloud version
```

Notebook metadata records Python 3.12.14, but package versions and the original PLINK build are not pinned. Record the actual runtime versions, repository revision, and configurations with a rerun; the commands above do not recreate an exact original software environment.

### 2. Prepare the required inputs

| Input | Required format/content |
| --- | --- |
| QC-prepared genotypes | A matching `.pgen`, `.pvar`, and `.psam` triple for each relevant autosome, with the same participant IDs across chromosomes. The current PVAR reader expects uncompressed, tab-separated `CHROM POS ID REF ALT` data columns in that order; extra PVAR data columns or compressed PVAR files require adapting the reader. |
| Variant weights | Bundled `.tsv.gz` files, or equivalent tables with the columns described below. |
| Participant covariates | A TSV, optionally gzip-compressed, with one row per `person_id`, `age_at_recruitment`, `sex_binary` coded 0/1, and `PC1`–`PC10`. The radar notebook additionally requires a parseable `primary_consent_date`. |
| QC/relatedness exclusions | A headered TSV/TSV.GZ identifying participants to remove. The notebooks consume this list; they do not derive QC or relatedness thresholds. |
| EHR-linked participants | A headered TSV/TSV.GZ identifying eligible participants with EHR linkage. An EHR-unlinked list is optional and, if supplied, must not overlap. |
| CDR tables | `concept`, `concept_ancestor`, `condition_occurrence`, `measurement`, and `drug_exposure` in the selected BigQuery dataset. |

Weight tables require `chromosome`, integer `base_pair_location`, `effect_allele`, `other_allele`, `risk_allele`, and finite, nonnegative `cluster_weight`. Other columns in the supplied tables, including `beta`, `rs_id`, and `variant_id`, are not used as scoring coefficients or position-matching keys.

**Confirm the genome build before scoring.** The weight tables do not explicitly declare it, and some `variant_id` strings contain positions different from `base_pair_location`. The notebook uses `base_pair_location`; do not infer coordinates from `variant_id`. Match the genotype reference build to those coordinates, or obtain a verified coordinate conversion before running. The coordinate-conversion workflow is not included.

PRS `IID` values must correspond to the same AoU `person_id` values used by the covariates and EHR. Association notebooks normalize IDs to integers and require one row per participant. ID-list readers recognize `person_id`, `PERSON_ID`, `IID`, `iid`, `FID`, or `fid`; otherwise set `ID_LIST_COL`. These preparation files and the notebooks that originally generated them are external prerequisites.

### 3. Replace the environment setup calls

All three notebooks call an author-specific setup notebook, `Setting_Env_Variables.ipynb`, which is not included here. Replace or remove those `%run` cells before running from a fresh kernel. Either use your own setup notebook or set the variables in an early cell, for example:

```python
import os

os.environ["WORKSPACE_BUCKET"] = "gs://YOUR_WORKSPACE_BUCKET"
os.environ["WORKSPACE_CDR"] = "YOUR_PROJECT.YOUR_CDR_DATASET"
```

Use the actual bucket and CDR for your workspace; these are placeholders. Configure all genotype, covariate, QC, linkage, and CDR inputs to the same intended data release. The saved tables contain original workspace paths as provenance, not portable public download locations.

### 4. Calculate the four cluster PRS

Open `scripts/LS.03.calculate_PRS_v9_BNMF_WEIGHTS.ipynb`. Update its **Block 1: CONFIG** before running subsequent cells:

```python
from pathlib import Path
import os

REPO_DIR = Path("/home/jupyter/workspace/bNMF-Weighted-PRS")  # actual checkout
PFILE_DIR = "/path/to/local/qc_prepared_pgen_files"
PFILE_PREF = "snpqc.chr{chrom}"  # e.g. snpqc.chr1.pgen/.pvar/.psam
WEIGHTS_DIR = str(REPO_DIR / "weight_files")
OUT_DIR = "/home/jupyter/workspace/prs_out_hf_4_clusters"
BUCKET_OUT_DIR = os.environ["WORKSPACE_BUCKET"] + "/hf_4_clusters/prs_run"
CHROMS = list(range(1, 23))
PLINK2_BIN = "plink2"
THREADS = 16  # adjust to the runtime
WRITE_LIST_VARIANTS = True  # useful for auditing matched variants
ALLOW_STRAND_FLIP = False
Path(OUT_DIR).mkdir(parents=True, exist_ok=True)
```

The default discovery cell selects **every** `.tsv.gz` file, including the residual scores. To score only the four reported clusters, replace the `weight_files` assignment in **Block 2: SETUP & SANITY** with:

```python
CLUSTERS = ["Reduced LVEF", "Cardiac remodeling", "Atherosclerosis", "Obesity"]
weight_files = [str(Path(WEIGHTS_DIR) / f"{name}.tsv.gz") for name in CLUSTERS]
assert all(Path(path).is_file() for path in weight_files)
```

Run scoring, aggregation, and the wide-matrix cells in order. Review the allele-match counts and PLINK logs before using the scores. Missing PVAR files, unusable variants, PLINK failures, and missing score parts can be skipped by the notebook, so completion alone does not establish a complete score. Check every chromosome represented in each weight file and each generated manifest.

Aggregation expects `FID`/`#FID` and `IID` columns plus `SCORE_SUM` or `SCORE1_SUM` in each `.sscore`. If PLINK emits only `#IID`, adapt the aggregation's header normalization and ID handling consistently before proceeding. A missing FID must be handled consistently across all chromosome and trait tables. Do not proceed with warnings that parts were skipped because of incompatible headers.

Expected local outputs include:

```text
OUT_DIR/
  <cluster>.chr<chrom>.score.tsv
  <cluster>.chr<chrom>.scored.sscore
  <cluster>.chr<chrom>.scored.log
  <cluster>.sscore.parts.txt
  prs_merged/
    <cluster>.genomewide.sscore.tsv
    prs_matrix_ALL_TRAITS.tsv
```

The final matrix has `FID`, `IID`, and one column per cluster named exactly as the weight-file stem. Existing chromosome scores are reused automatically, and the wide-matrix step reads all existing genome-wide trait tables in `prs_merged`. Use a fresh `OUT_DIR` after changing weights, participants, genotype files, or scoring settings to avoid mixing runs. Aggregation outer-joins participants and sums available chromosome values; verify completeness before accepting that sum.

The final upload cell recursively copies `OUT_DIR` into `BUCKET_OUT_DIR`. After upload, verify the actual object location and use its `prs_merged/prs_matrix_ALL_TRAITS.tsv` path in the downstream notebooks. Alternatively, both association notebooks can read the local matrix path within the Workbench runtime.

### 5. Configure both association notebooks

In the main configuration cell of **each** LS.07 notebook, replace all author-specific paths and explicitly select the four scores:

```python
WORKSPACE_CDR = os.environ["WORKSPACE_CDR"]
BUCKET = os.environ["WORKSPACE_BUCKET"]
PRS_MATRIX_PATH = "/home/jupyter/workspace/prs_out_hf_4_clusters/prs_merged/prs_matrix_ALL_TRAITS.tsv"
COVAR_PATH = f"{BUCKET}/YOUR_INPUTS/covariates.tsv.gz"
QC_EXCLUSION_PATH = f"{BUCKET}/YOUR_INPUTS/exclude_fid_iid.tsv"
EHR_LINKED_PATH = f"{BUCKET}/YOUR_INPUTS/ehr_linked_person_id.tsv.gz"
EHR_UNLINKED_PATH = None  # or a prepared, disjoint ID list
PRS_COLUMNS = ["Reduced LVEF", "Cardiac remodeling", "Atherosclerosis", "Obesity"]
COVAR_ID_COL = "person_id"
PRS_ID_COL = "IID"
AGE_COL = "age_at_recruitment"
SEX_COL = "sex_binary"
PC_COLS = [f"PC{i}" for i in range(1, 11)]
ALPHA = 0.05
CORRECTION = "bonferroni"
```

Explicit `PRS_COLUMNS` prevents residual scores or other numeric matrix columns from entering the testing family. Setting this list only in a later plotting cell is insufficient: models and multiple-testing correction have already been computed by then.

Set `RESULTS_DIR`, `FIGURE_DIR`, and `OUTPUT_PREFIX` separately for each analysis. For filenames matching this repository, use:

```python
RESULTS_DIR = f"{BUCKET}/hf_4_clusters/reproduction_results"
FIGURE_DIR = RESULTS_DIR
OUTPUT_PREFIX = "disease_associations_forest_plot"  # disease notebook
# OUTPUT_PREFIX = "hf_radar_chart"                # radar notebook instead
FIGURE_FORMATS = ["png"]
OVERWRITE_FINAL_OUTPUTS = True
```

Local output directories also work. Stable filenames overwrite prior outputs by default; change the destination/prefix or set `OVERWRITE_FINAL_OUTPUTS = False` to retain an earlier run. Adjust `BQ_ID_BATCH_SIZE`, `BQ_LOCATION`, and optionally `BQ_MAXIMUM_BYTES_BILLED` for the workspace. The default batch size is 20,000; radar measurement extraction caps its batches at 5,000.

### 6. Run the disease analysis

Run `LS.07.cluster_to_disease_associations_forest_plots.ipynb` in order. Review seed concept names and resolved descendants in the selected CDR. Defaults are:

| Outcome | OMOP seed concept |
| --- | ---: |
| Type 2 diabetes | 201826 |
| Chronic kidney disease | 46271022 |
| Peripheral artery disease | 3654996 |
| Heart failure | 316139 |
| Diastolic heart failure | 443587 |
| Systolic heart failure | 443580 |
| Coronary atherosclerosis | 40481919 |
| Atrial fibrillation | 313217 |
| Cardiomyopathy | 321319 |
| Dilated cardiomyopathy | 4163710 |
| Hypertrophic cardiomyopathy | 4124693 |
| Myocardial infarction | 4329847 |

Keep `INCLUDE_DESCENDANTS = True`, `MIN_DIAGNOSIS_DATES = 1`, and both diagnosis date bounds `None` for the reported definition. Defaults require at least 100 participants, 20 cases, and 20 controls per model. Changing concepts, thresholds, date windows, or score columns changes the analysis.

Plot settings also occur **after** the main configuration: the notebook resets `PRS_COLORS` and `prs_cols`, then defines `OR_LOWER`, `OR_UPPER`, `panel_order`, and `ncols`. The current code arranges four columns by three rows; the bundled PNG uses three columns by four rows. To match that PNG's panel order, set `ncols = 3` and use:

```python
panel_order = [
    "heart_failure", "diastolic_heart_failure", "systolic_heart_failure",
    "cardiomyopathy", "hypertrophic_cardiomyopathy", "dilated_cardiomyopathy",
    "coronary_atherosclerosis", "myocardial_infarction", "atrial_fibrillation",
    "pad", "t2d", "ckd",
]
```

Adjust `FIGSIZE` for that layout. Keep OR bounds at 0.90–1.15 for the saved display range. These layout changes affect appearance, not model estimates.

### 7. Run the continuous-trait/radar analysis

Run `LS.07.hf_radar_chart_multiancestry_with_renin.ipynb` in order after configuring the same PRS and cohort inputs. Retain `CONSENT_DATE_COL = "primary_consent_date"`, the 365-day measurement and medication windows, the medication increments, and the sixteen `OUTCOMES` for the reported analysis.

Review the displayed concept/unit audit and measurement-retention counts before interpreting models. The notebook uses exact measurement concepts, without measurement-descendant expansion. LVEF is resolved from LOINC `10230-1`, and potassium from `2823-3`. Sodium, aldosterone, ACE activity, and plasma renin activity use OMOP concepts `3019550`, `3011337`, `3034780`, and `3007808`, respectively. Unknown or missing units are excluded. Edit `MEASUREMENTS` for verified unit conversions, source restrictions, or revised plausibility bounds; retain the original settings when comparing directly with the supplied results.

The plotting cell resets `prs_cols` to the four named clusters and uses `max_abs = 25.0` to clip the signed statistic display. Update that cell too if changing the score set. `PANELS_PER_ROW`, `PANEL_SIZE`, label formatting, and `PRS_COLORS` control appearance. The default minimum model size is 100; unavailable outcomes remain missing/failed models rather than being plotted as zero.

### 8. Check the outputs and preserve provenance

With the settings above, the association notebooks save `disease_associations_forest_plot.tsv/.png` and `hf_radar_chart.tsv/.png` to the configured destinations. Participant-level intermediates in these two notebooks remain in memory; the scoring notebook separately writes participant-level scores to its configured output directory.

Check that the disease table has **48 rows** and the radar table **64 rows**, each with the intended four PRS names. Review `status`, `detail`, `n`, disease case/control counts, `prs_scaling_n`, and `n_planned_tests`; also review the radar table's `cohort_flow` and phenotype metadata. For the original inputs, the shared scaling cohort is 482,525 participants, but a different release or input preparation can produce different counts and estimates.

Preserve the input-file versions, genome build and any coordinate conversions, genotype/QC and relatedness rules, upstream bNMF/variant-selection details, software versions, edited notebook configuration, PLINK logs, and matched-variant lists. The saved TSVs retain substantial analysis provenance, but the absent upstream workflows, unpinned environment, and unspecified coordinate-build history limit exact end-to-end reproduction from this repository alone.
