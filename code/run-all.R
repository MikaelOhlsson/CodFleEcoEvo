# Regenerate all figures that are produced by code, saving them in figures/.
# Run with the project root as working directory:  Rscript code/run-all.R
# Each script runs in a separate R session, so they do not affect each other.
# Note: feedback-model.R may take several minutes.

library(here) # Paths relative to the project root

scripts <- c(
  "fishing-scenarios.R",
  "functional-forms.R",
  "parameter-sweeps.R",
  "feedback-model.R",
  "empirical-data.R",
  "ices-map.R"
)

for (script in scripts) {
  message("Running ", script, " ...")
  status <- system2(file.path(R.home("bin"), "Rscript"), shQuote(here("code", script)))
  if (status != 0) stop(script, " failed")
}
