# Run from RStudio with Source or from the project folder with Rscript --vanilla run.R
# R itself suffices for the numeric analyses. The full run also requires
# lme4 for the fit audit and ggplot2, gridExtra and ragg for the PNG figures.
(function() {
  frames <- lapply(sys.frames(), function(f) f$ofile)
  paths <- as.character(unlist(frames, use.names = FALSE))
  paths <- paths[basename(paths) == "run.R"]
  args <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  here <- if (length(paths)) tail(paths, 1) else if (length(args)) sub("^--file=", "", args[1]) else "run.R"
  old <- setwd(dirname(normalizePath(here, mustWork = TRUE)))
  on.exit(setwd(old), add = TRUE)
  settings <- options(digits = 14, scipen = 20, stringsAsFactors = FALSE)
  on.exit(options(settings), add = TRUE)
  old_rng <- RNGkind()
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) old_seed <- get(".Random.seed", envir = .GlobalEnv)
  on.exit({
    do.call(RNGkind, as.list(old_rng))
    if (had_seed) assign(".Random.seed", old_seed, envir = .GlobalEnv) else
      if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) rm(".Random.seed", envir = .GlobalEnv)
  }, add = TRUE)
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  core_only <- "--core-only" %in% commandArgs(TRUE)
  if (!core_only) {
    if (!"package:ggplot2" %in% search()) {
      on.exit(if ("package:ggplot2" %in% search()) detach("package:ggplot2"), add = TRUE)
    }
    deps <- c("ggplot2", "gridExtra", "ragg", "lme4")
    missing <- deps[!vapply(deps, requireNamespace, quietly = TRUE, FUN.VALUE = TRUE)]
    if (length(missing)) stop("Install these packages or run Rscript run.R --core-only: ",
                              paste(missing, collapse = ", "))
  }
  for (d in c("results", "figures")) dir.create(d, showWarnings = FALSE)
  files <- c("00_model", "01_allocation", "02_pilots", "02b_drift", "03_sampling", "04_validation")
  if (!core_only) files <- c(files, "05_figures")
  for (file in files) {
    message("Running ", file)
    sys.source(file.path("R", paste0(file, ".R")), envir = environment(), keep.source = FALSE)
  }
  if (!core_only) {
    packages <- c("stats", "graphics", "grDevices", "grid", deps)
    versions <- vapply(packages, function(p) as.character(utils::packageVersion(p)), FUN.VALUE = "")
    save_csv(data.frame(package = c("R", packages), version = c(as.character(getRversion()), versions)),
             "software")
    writeLines(capture.output(sessionInfo()), "results/sessionInfo.txt")
  }
  message(if (core_only) "Core tables regenerated. Model audit and graphics skipped." else
                      "Finished. See results/ and figures/.")
})()
