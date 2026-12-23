# UKBAnalytica: Scalable Phenotyping and Statistical Pipeline for UK Biobank RAP Data Analysis

<!-- badges: start -->
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
[![GitHub stars](https://img.shields.io/github/stars/Hinna0818/UKBAnalytica?style=flat)](https://github.com/Hinna0818/UKBAnalytica/stargazers)
[![GitHub last commit](https://img.shields.io/github/last-commit/Hinna0818/UKBAnalytica)](https://github.com/Hinna0818/UKBAnalytica/commits/main)
[![Visits](https://hits.sh/github.com/Hinna0818/UKBAnalytica.svg)](https://hits.sh/github.com/Hinna0818/UKBAnalytica/)
<!-- badges: end -->

<img src="man/figures/logo.png" align="right" height="139" alt="UKBAnalytica logo" />

**UKBAnalytica** is an integrated and user-friendly R package for working with UK Biobank
Research Analysis Platform (RAP) data inside approved RAP projects. It mainly focuses on standardized phenotyping, building up survival datasets, and  miscellaneous downstream epidemiology and omics analysis.

**Attention**
The package **does not ship UK Biobank participant-level source records**; examples
use field IDs, runtime-generated fully synthetic toy data, or user-provided
tables that remain within RAP-controlled storage.

**For details, please visit**: [Full documentation for UKBAnalytica](https://hinna0818.github.io/UKBAnalytica/)

![](docs/assets/workflow.png)


## Installation
`UKBAnalytica` is now available on CRAN, which is stable:
```r
install.packages("UKBAnalytica")
```

You can also install the development version of `UKBAnalytica` from GitHub, which is **more recommended**:

```r
# install.packages("devtools")
devtools::install_github("Hinna0818/UKBAnalytica")
```

## Citation

If you use UKBAnalytica in your study, please cite:

> N He, K Mo, G Yu, F He. UKBAnalytica: an integrated R package for scalable phenotyping and reproducible epidemiological analysis within the UK Biobank Research Analysis Platform. medRxiv. 2026.06.19.26356057. doi: https://doi.org/10.64898/2026.06.19.26356057


## Quick start

```r
library(UKBAnalytica)

## Runtime-generated fully synthetic toy data for examples
## In RAP, replace this with your approved project table
ukb_raw <- ukb_demo(n = 200, seed = 42)

## Retrieve a predefined disease definition.
copd_def <- get_predefined_diseases()["COPD"]

## Build a prospective, survival-ready cohort.
surv_dt <- build_survival_dataset(
  dt = ukb_raw,
  disease_definitions = copd_def,
  prevalent_sources = "ICD10",
  outcome_sources = "ICD10",
  primary_disease = "COPD",
  baseline_col = "p53_i0",
  censor_date = as.Date("2023-10-31"), # replace your censor date
  show_flow = TRUE
)

table(surv_dt$outcome_status, useNA = "ifany")
attr(surv_dt, "participant_flow")

## Build several independent survival endpoints in one pass.
multi_defs <- get_predefined_diseases()[
  c("Hypertension", "T2DM", "Dementia")
]
multi_surv <- build_survival_dataset(
  dt = ukb_raw,
  disease_definitions = multi_defs,
  primary_disease = names(multi_defs),
  show_flow = FALSE
)

## Multi-endpoint output uses disease-specific columns such as
## Hypertension_status / Hypertension_surv_time.
```

## Disease Definition Sources

UKBAnalytica builds disease phenotypes by taking the earliest valid evidence
from multiple UK Biobank sources. Predefined disease definitions are available
through `get_predefined_diseases()`, and custom definitions can be created with
`create_disease_definition()`.

Supported sources include:

- `ICD10`: hospital inpatient diagnosis codes.
- `ICD9`: historical hospital inpatient diagnosis codes.
- `Self-report`: touchscreen/verbal interview illness codes.
- `Death`: primary or contributory death-cause ICD-10 codes.
- `OPCS4`: hospital operative procedure codes.
- `CancerRegistry`: cancer registry diagnosis dates and ICD-10 morphology information.
- `FirstOccurrence`: UKB first-occurrence date fields derived from linked health records.
- `Algorithm`: UKB algorithmically-defined outcomes, such as myocardial infarction, stroke, dementia, asthma, COPD, and Parkinson's disease.

If a selected source is not defined for a disease, it is ignored automatically.
For example, cancer registry evidence is used only when the disease definition
has a `cancer_icd10_pattern`; procedure evidence is used only when
`opcs4_pattern` is defined.

## Minimal RAP Extraction Workflow

Run the following inside a UK Biobank RAP R session. Participant-level data
should remain inside approved RAP projects and RAP-controlled storage.

```r
library(UKBAnalytica)

dataset <- rap_find_dataset()
fields <- rap_list_fields()

meta <- ukb_metadata_setup(fields_df = fields)

ids <- get_variable_set("clinical_core", output = "field_id")

dt <- ukb_extract_fields(
  field_id = ids,
  metadata = meta,
  mode = "sync",
  strip_entity_prefix = FALSE
)

dt <- ukb_decode(dt, metadata = meta)
dt <- ukb_clean_missing(dt, action = "na")

ukb_snapshot(dt, "Clinical core extracted and cleaned")
```

## Analysis workflows

| Task | R functions |
|---|---|
| Check the RAP environment and extract fields | `ukb_check_rap_env()`, `ukb_extract_fields()` |
| Prepare baseline variables and summarize the cohort | `preprocess_baseline()`, `create_baseline_table()` |
| Define outcomes and assemble a prospective cohort | `get_predefined_diseases()`, `build_survival_dataset()` |
| Query primary care records | `run_gp_workflow()` |
| Fit regression models and run sensitivity analyses | `run_regression()`, `ukb_sensitivity_suite()` |
| Train prediction models | `ukb_ml_flow()`, `ukb_ml_survival()` |
| Identify communities in protein interaction networks | `run_protein_ppi_clustering()` |
| Visualize effect estimates | `plot_forest()` |

Keep participant-level data and individual predictions within your approved RAP project.


## Reuse an R environment on RAP

RStudio workers on UKB-RAP are temporary, so packages installed only on the
worker are removed when the instance is terminated. To reuse an existing
project and its installed R packages, initialize an `renv` project and back up
the complete project directory to persistent RAP project storage.

After installing the required packages, create or update the dependency
snapshot:

```r
install.packages("renv")
renv::init()      # run once for a new project
install.packages("UKBAnalytica")
renv::snapshot()  # run again after changing package dependencies
```

In the RStudio Terminal, move into the project directory and create the
backup:

```bash
cd ~/ukbanalytica_project
dx-backup-folder -d /.Backups/ukbanalytica_environment.tar.gz
```

The archive is uploaded to the `.Backups` folder in the current RAP project,
not retained only on the temporary worker. It therefore remains available
after the RStudio instance is terminated. Its presence can be checked with:

```bash
dx ls -a /.Backups/
```

After starting a new RStudio instance, restore the project from RAP storage:

```bash
dx-restore-folder \
  /.Backups/ukbanalytica_environment.tar.gz \
  ~/ukbanalytica_project
```

Then activate the restored environment in R:

```r
setwd("~/ukbanalytica_project")
renv::activate()
renv::restore()
library(UKBAnalytica)
```

The backup should contain project-local R package libraries, configuration
files, and analysis scripts only. System-level dependencies installed with
tools such as `apt` are not captured reliably and should instead be packaged
in a Docker image. UK Biobank participant-level data should remain in approved
RAP-controlled data locations and should not be included in an environment
archive.

## Supplementary Materials
Here we provide some learning materials for UK Biobank in which you may be interested:
- [UK Biobank database browser](https://biobank.ndph.ox.ac.uk/ukb/index.cgi)
- [UK Biobank RAP platform](https://ukbiobank.dnanexus.com/landing)
- [UK Biobank GitHub resources](https://github.com/UK-Biobank)
- [UK Biobank RAP platform user guide](https://dnanexus.gitbook.io/uk-biobank-rap)
- [UK Biobank GP description](https://biobank.ndph.ox.ac.uk/showcase/showcase/docs/primary_care_data.pdf)
- [UK Biobank learning guides supported by our team](https://hinna0818.github.io/Bioinfo-SMU/Epidemiology/UK_Biobank/) 
