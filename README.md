# Personalized Nutrition Recommendations Using a Bayesian Mixture Model of Concentration Constraints and Intake Preferences

## Supporting code for applying the proposed methodology

This repository provides the supporting computer code required to **apply the methodology proposed in the accompanying manuscript**, published in *Statistics in Medicine*, to new datasets and study settings.

The core contribution of the manuscript is a Bayesian framework for personalized nutrition recommendations based on hierarchical mixture modeling of biochemical concentration constraints and dietary intake preferences. The code included here enables readers to:

-   specify and fit the proposed hierarchical Bayesian models to new data,
-   extract population-level and individual-level effects,
-   construct personalized constraint-aware dietary recommendations, and
-   generate posterior simulations for decision support.

This repository contains the code and data required to **execute the Bayesian inference and recommendation workflow proposed in the manuscript**, presented as worked examples. The included analyses demonstrate how the methodology can be applied in practice and can be adapted directly to new patient groups or study cohorts by replacing the input data and data descriptions.

------------------------------------------------------------------------

## Repository snapshot and maintenance

This supplemental material represents a **snapshot of the repository** corresponding to the version used at the time of manuscript acceptance.

The corresponding author maintains the repository at:

> <https://github.com/turkiaj/personalized-nutrition>

The snapshot provided is a **stripped, self-contained version** that contains all code and data required to execute the proposed methodology.

Importantly, this snapshot does not include large Stan MCMC estimation outputs due to their size and computational cost. These model fits can be fully reproduced using the data, R code, and Stan models provided. Pre-estimated Stan model objects corresponding to the manuscript analyses can also be requested from the corresponding author.

A small number of personal graphical model outputs are retained in the snapshot as illustrative examples of the method’s outputs.

------------------------------------------------------------------------

## Entry points and worked examples

While the methodology can be applied programmatically using the shared R and Stan code, two RMarkdown notebooks are included as **worked examples** demonstrating end-to-end application of the method:

-   **`dialysis-diet-inference.Rmd`**\
    Application of the method to a dialysis patient cohort

-   **`sysdimet-diet-inference.Rmd`**\
    Application of the method to a pre-diabetic (Sysdimet) cohort

These notebooks illustrate: - data preparation, - model specification, - posterior inference, - personalization, - and recommendation generation.

They can be adapted to new datasets by replacing the input data and data description files.

------------------------------------------------------------------------

## Core methodology implementation

### Stan models

-   **`diet/recommendation_model.stan`**\
    Stan model used for posterior simulation and personalized diet recommendation\
    (also provided as Supplemental Listing S3 in the manuscript)

-   **`mebn/BLMM_gamma_single_mv_published.stan`**\
    Hierarchical single-level multivariate Gamma model\
    (Sysdimet cohort; Supplemental Listing S1)

-   **`mebn/BLMM_gamma_two_level_grouping_published.stan`**\
    Hierarchical two-level multivariate Gamma model\
    (dialysis cohort; Supplemental Listing S2)

These models correspond exactly to those described in the Methods section of the manuscript and can be reused without modification for new datasets with compatible structure.

------------------------------------------------------------------------

### Shared R function library

-   **`mebn/v3/MEBNv3.r`**

This file implements the core Mixed-Effect Bayesian Network (MEBN) framework, including:

-   construction of hierarchical design matrices,
-   parameter preparation for Stan,
-   posterior extraction and summarization,
-   personalization and subject-level effect decomposition,
-   formulation of constrained recommendation problems,
-   and posterior simulation for decision support.

Users applying the methodology to new data are expected to interact primarily with this file, together with the Stan models.

------------------------------------------------------------------------

## Data and auxiliary outputs (examples)

The repository includes example data and outputs to demonstrate usage:

-   **`data/`**\
    Example observational datasets and data descriptions

-   **`models/`**\
    Optional cache directory for fitted Stan models (`.rds`)

-   **`diagnostics/`**, **`model_diagnostics.Rmd`**\
    Tools and outputs for model diagnostics and posterior predictive checks

-   **`graphs/`**, **`patient_summary/`**\
    Example graphical model representations and personalized summaries

-   **`figures/`**, **`tables/`**\
    Outputs generated by the example notebooks

These components are illustrative and not required for applying the method to new datasets.

------------------------------------------------------------------------

## Software requirements

The methodology is implemented in **R (version 4.5)** and **Stan (version 2.37.0)**\
<https://cran.r-project.org/>

The following R packages are required to run the example notebooks and apply the method:

-   **rstan** — <https://mc-stan.org/users/interfaces/rstan>\
-   **dplyr** — <https://cran.r-project.org/package=dplyr>\
-   **tidyr** — <https://cran.r-project.org/package=tidyr>\
-   **purrr** — <https://cran.r-project.org/package=purrr>\
-   **tibble** — <https://cran.r-project.org/package=tibble>\
-   **ggplot2** — <https://cran.r-project.org/package=ggplot2>\
-   **viridis** — <https://cran.r-project.org/package=viridis>\
-   **gridExtra** — <https://cran.r-project.org/package=gridExtra>\
-   **igraph** — <https://igraph.org/r>\
-   **knitr** — <https://cran.r-project.org/package=knitr>\
-   **kableExtra** — <https://cran.r-project.org/package=kableExtra>\
-   **stringr** — <https://cran.r-project.org/package=stringr>

Base R packages (e.g. `stats`) are not listed explicitly.

------------------------------------------------------------------------

## Notes for users applying the method to new data

-   The methodology is fully general and can be applied to new cohorts with comparable longitudinal or cross-sectional data.
-   Model fitting times depend on dataset size and hardware; hierarchical models may require several hours to fit.
-   Due to size and runtime, pre-estimated Stan model objects are not included in the journal snapshot but can be generated using the provided code.

------------------------------------------------------------------------

## Notes on reproducibility

The included RMarkdown notebooks reproduce all figures and tables reported in the manuscript, subject to Monte Carlo variability inherent in Bayesian sampling. Random seeds are set where applicable to promote consistency.
