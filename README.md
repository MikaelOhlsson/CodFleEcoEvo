# Eco-evolutionary dynamics hinder recovery in harvested populations

Code, data, and manuscript for **Eco-evolutionary dynamics hinder recovery in harvested populations**.

Authors: Mikael Ohlsson\*, György Barabás, Max Lindmark, Michele Casini, Viktor Thunell, Valerio Bartolino, Mattias Sköld, and Anna Eklöf

\*Responsible for repository: mikael.ohlsson@liu.se

## Code

The code is in the `code/` folder, as plain R scripts. Each script generates one or more figures and saves them as PDF files in `figures/`. All file paths are relative to the project root, via the [`here`](https://here.r-lib.org/) package. Run the scripts with the project root as working directory (e.g., `Rscript code/fishing-scenarios.R`; in RStudio, opening `cod-flounder-eco-evo.Rproj` sets this up), or regenerate all figures at once with `Rscript code/run-all.R` (this takes a few minutes).

- `code/model.R` defines the eco-evolutionary model: both the simplified model of the main text (with constant flounder density and body size) and the full model with cod-to-flounder feedbacks, along with their default parameter values. It is sourced by the other model scripts and does not produce any output by itself.
- `code/fishing-scenarios.R` creates Figure 1 of the main text (`fig-fishing-scenarios.pdf`), the conceptual figure of the model. It also creates `fig-fishing-intensities.pdf`, showing the rate of change of cod body size under three fishing intensities.
- `code/functional-forms.R` illustrates the functional forms of the model terms and of the selection pressures they generate (`fig-functional-forms.pdf`).
- `code/parameter-sweeps.R` maps how much fishing it takes to tip the system, and whether the tipping is reversible, as a function of the non-size niche overlap and of hypoxia (`fig-sweep-alphaI-kappa.pdf`).
- `code/feedback-model.R` creates the figures of the full model with cod-to-flounder feedbacks: the illustration of trait overlap in two dimensions (`fig-SI-overlap.pdf`) and the bifurcation diagrams with and without feedbacks (`fig-SI-bifurcation.pdf`). *Note:* running this script takes several minutes.
- `code/empirical-data.R` reads in the data from `data/`, runs the analyses, and creates the overview figure of the empirical data (`fig-empirical-overview.pdf`), the first-quarter dietary distance figure of the Supporting Information (`fig-SI-dietary-distance-Q1.pdf`), and two figures summarizing the stomach content data (`fig-stomach-sample-counts.pdf` and `fig-stomach-diet-composition.pdf`).
- `code/ices-map.R` generates the Supplementary map of the stomach content sampling locations for the period 2016-2020 (`fig-SI-map.pdf`).

The code requires the R packages `tidyverse`, `patchwork`, `nleqslv`, `png`, `deSolve`, `ggh4x`, `sf`, `cowplot`, `RColorBrewer`, `abdiv`, and `here`. It has been tested under R 4.3.3 with `tidyverse` 2.0.0.

## Interactive app

The `app/` folder contains an interactive Shiny app for exploring the model: it shows how the equilibria depend on fishing effort, and simulates the dynamics over time, for any choice of the parameters. Launch it from the project root with `shiny::runApp("app")`. Besides `tidyverse` and `deSolve`, it requires the packages `shiny` and `bslib`.

## Data and manuscript

The empirical data are in the `data/` folder, in compressed `.rds` format. To load them, use either the base R function `readRDS`, or the `tidyverse` version `read_rds` (the script `code/empirical-data.R` uses the latter). The files are:

- `cod_fle_index.rds`: annual biomass index estimates of cod and flounder in ICES subdivisions 25–28, for 1993–2019 (from Lindmark et al. 2023). The estimates (`est_t`) and the lower and upper bounds of their 95% confidence intervals (`lwr_t`, `upr_t`) are in tonnes.
- `cod_cpue_length.rds` and `fle_cpue_length.rds`: trawl survey catches of cod and flounder per length class (in cm), from the Baltic International Trawl Survey (via the ICES DATRAS database), 2010–2023. Each row is one length class in one haul, with its position, date, ICES subdivision, and abundance and biomass densities.
- `cod_cpue_length_historical.rds` and `fle_cpue_length_historical.rds`: the same kind of data from historical trawl surveys (Swedish, Latvian, and DATRAS data), 1928–2016.
- `stomachs_CodFlecoevo_v2.rds`: stomach content data, with one row per sampled fish: cod from 1963–2023, flounder from 2015–2022. Columns give the predator's species (`predator_code`), length (in cm), weight, and the date and position of sampling, plus the weight of each of 15 prey groups found in the stomach.
- `data/ICES_areas/` contains GIS shape files for the ICES subdivisions and is solely used for the map figure.

`code/empirical-data.R` uses the historical survey data for 1978–2015 and the recent data from 2016 onwards, mainly from ICES subdivisions 25–28 and to the first and fourth quarters of the year.


The `manuscript/` folder contains the manuscript (main text and supplement) in `.pdf` format.
