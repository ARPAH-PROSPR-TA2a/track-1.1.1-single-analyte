# Run from the repository root: Rscript --vanilla Examples/generate_example_data.R
# Only public probe names are read. All participants and measurements are simulated.
args <- commandArgs(trailingOnly = TRUE)
check_only <- identical(args, "--check")
if (length(args) && !check_only) stop("Expected no arguments or --check.")

set.seed(20261216, kind = "Mersenne-Twister", normal.kind = "Inversion",
         sample.kind = "Rejection")

# Twelve participants per sex and treatment combination, each with three visits.
n <- 48L
subject <- rep(seq_len(n), each = 3L)
visit <- rep(0:2, times = n)
female <- rep(0:1, each = n / 2)
treated <- rep(0:1, n / 2)
age <- runif(n, 30, 65)
bmi <- runif(n, 21, 33)
pheno <- data.frame(
  SAMPLE_ID = sprintf("SAMPLE_%03d_%s", subject, c("BL", "FU1", "FU2")[visit + 1L]),
  FU = factor(visit),
  SUBJECT_ID = sprintf("SUBJ_%03d", subject),
  FEMALE = factor(female[subject]),
  TREATMENT_GROUP = factor(treated[subject]),
  agebl = age[subject],
  agevis = age[subject] + visit + (visit > 0) * runif(length(visit), -0.15, 0.15),
  ethnic = sample(1:2, n, replace = TRUE)[subject],
  race3 = sample(1:3, n, replace = TRUE)[subject],
  mbmi = bmi[subject] - 0.4 * visit * treated[subject] + rnorm(length(visit), sd = 0.5)
)
stopifnot(!anyNA(pheno), !anyDuplicated(pheno$SAMPLE_ID),
          all(table(pheno$SUBJECT_ID, pheno$FU) == 1L),
          all(table(pheno$FEMALE, pheno$TREATMENT_GROUP, pheno$FU) == 12L))

# Use both probe sets so the example exercises the filtered DNAm analysis.
full <- readRDS("Data/FAST_epicv1_epicv2_probe_list.rds")
filtered <- readRDS("Data/FAST_epicv1_epicv2_sugden_TruD_probe_list.rds")
probes <- c(head(intersect(full, filtered), 30), head(setdiff(full, filtered), 30))

# Simulate directly on the M-value or log2 scale. Each participant has a
# baseline and a shared follow-up shift. Only the first six analytes respond.
make_omics <- function(analytes, center, shift_sd = 0.35) {
  m <- length(analytes)
  stopifnot(m == 60L, !anyNA(analytes), !anyDuplicated(analytes))
  baseline <- matrix(rnorm(m * n, mean = center, sd = 0.8), nrow = m)
  shift <- matrix(rnorm(m * n, sd = shift_sd), nrow = m)
  effects <- c(0.9, -0.8, 0.65, -0.55, 0.4, -0.3, rep(0, m - 6L))
  values <- baseline[, subject]
  followup <- visit > 0L
  values[, followup] <- values[, followup] + shift[, subject[followup]] +
    outer(effects, treated[subject[followup]] * c(1, 1.25)[visit[followup]]) +
    matrix(rnorm(m * sum(followup), sd = 0.25), nrow = m)
  colnames(values) <- pheno$SAMPLE_ID
  data.frame(ANALYTE_NAME = analytes, values, check.names = FALSE)
}

inputs <- list(
  pheno_example = pheno,
  proteomics_log2 = make_omics(sprintf("PROT_%05d", 1:60), 8),
  metabolomics_log2 = make_omics(sprintf("MET_%05d", 1:60), 6, shift_sd = 0.45),
  dnam_mvalues = make_omics(probes, 0)
)
data_dir <- file.path("Examples", "ExampleData")
if (!check_only) dir.create(data_dir, showWarnings = FALSE)
for (name in names(inputs)) {
  path <- file.path(data_dir, paste0(name, ".rds"))
  if (check_only) {
    if (!identical(inputs[[name]], readRDS(path))) stop("Synthetic input mismatch in ", path)
  } else {
    saveRDS(inputs[[name]], path)
  }
}
cat(if (check_only) "Verified" else "Generated", "four synthetic example inputs.\n")
