# Runs the full reproducible workflow from the repository root:
#   Rscript run_all.R
scripts <- sort(list.files("R", "^0[1-5].*\\.R$", full.names = TRUE))
for (script in scripts) {
  start <- proc.time()[["elapsed"]]
  message("Running ", script)
  source(script, local = new.env(parent = globalenv()))
  elapsed <- proc.time()[["elapsed"]] - start
  message(sprintf("Finished %s (%.1f s)", script, elapsed))
}
dir.create("outputs", showWarnings = FALSE)
writeLines(capture.output(sessionInfo()), "outputs/session_info.txt")
