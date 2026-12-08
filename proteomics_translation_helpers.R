
# Function: get_annotated_treatment_effects()
#
# Purpose:
#   Read treatment effect results from results_full_Proteomics.rds,
#   annotate them with protein naming information from
#   CALERIE_cleaned_protein_translation_table.csv, and return a data frame.
#   ANALYTE_NAME is matched to the SeqId column (e.g., 10000-28).
#
# Parameters:
#   analysis_type:
#     Which analysis result to use.
#     Allowed values: "change", "level"
#     Default: "change"
#
#   group:
#     Which subgroup to use.
#     Allowed values: "all", "male", "female"
#     Default: "all"
#
#   fu:
#     Follow-up timepoint filter.
#     Allowed values: 1, 2, 3, 4, or a vector such as c(1, 3)
#       1 = 12mo
#       2 = 24mo
#       3 = 3mo
#       4 = 6mo
#       (Older results without FU_LABEL: 1 = 3mo, 2 = 6mo, 3 = 12mo, 4 = 24mo.)
#     Default: NULL, which returns all FU timepoints.
#
#   results_rds:
#     Path to the RDS file containing model results.
#     Default: "results_full_Proteomics.rds"
#
#   translation_csv:
#     Path to the protein translation table.
#     Default: "CALERIE_cleaned_protein_translation_table.csv"
#
#   treatment:
#     Optional treatment label; NULL returns every treatment contrast.
#
# Output:
#   A data frame with treatment effects plus protein annotation columns.
#
# Examples:
#   df <- get_annotated_treatment_effects()
#
#   df_12mo <- get_annotated_treatment_effects(fu = 1)
#
#   df_level_female_3mo <- get_annotated_treatment_effects(
#     analysis_type = "level",
#     group = "female",
#     fu = 3
#   )

get_annotated_treatment_effects <- function(
    analysis_type = "change",
    group = "all",
    fu = NULL,
    results_rds = "results_full_Proteomics.rds",
    translation_csv = "CALERIE_cleaned_protein_translation_table.csv",
    treatment = NULL
) {
  analysis_type <- match.arg(
    analysis_type,
    choices = c("change", "level")
  )
  
  group <- match.arg(
    group,
    choices = c("all", "male", "female")
  )
  
  if (!is.null(fu)) {
    fu <- as.integer(fu)
    
    if (any(is.na(fu)) || any(!fu %in% 1:4)) {
      stop("fu must be one or more of 1, 2, 3, 4. Leave fu unspecified to return all FU.")
    }
  }
  
  results <- readRDS(results_rds)
  
  translation <- read.csv(
    translation_csv,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  
  analysis_name <- paste0("analysis_", analysis_type)
  
  treatment_effects <- results[[analysis_name]][[group]]$treatment_effects
  if (!is.null(treatment)) {
    available <- if ("TREATMENT" %in% names(treatment_effects)) {
      unique(as.character(treatment_effects$TREATMENT))
    } else {
      "Treatment"
    }
    if (!is.character(treatment) || length(treatment) != 1L || is.na(treatment) ||
        !treatment %in% available) {
      stop("Unknown treatment. Available treatments: ", paste(available, collapse = ", "))
    }
    if ("TREATMENT" %in% names(treatment_effects)) {
      treatment_effects <- treatment_effects[treatment_effects$TREATMENT == treatment, , drop = FALSE]
    }
  }
  
  fu_labels <- c(
    "1" = "3mo",
    "2" = "6mo",
    "3" = "12mo",
    "4" = "24mo"
  )
  
  # Results run with fu_labels already carry FU_LABEL; keep it.
  if (!"FU_LABEL" %in% names(treatment_effects)) {
    treatment_effects$FU_LABEL <- fu_labels[as.character(treatment_effects$FU)]
  }
  
  if (!is.null(fu)) {
    treatment_effects <- treatment_effects[treatment_effects$FU %in% fu, ]
  }
  
  annotation_cols <- c(
    "SeqId",
    "SomaId",
    "TargetFullName",
    "Target",
    "UniProt",
    "EntrezGeneID",
    "EntrezGeneSymbol",
    "Uniprot_Unique",
    "Symbol_Unique"
  )
  
  annotation <- translation[, annotation_cols]
  
  annotated_df <- merge(
    treatment_effects,
    annotation,
    by.x = "ANALYTE_NAME",
    by.y = "SeqId",
    all.x = TRUE,
    sort = FALSE
  )
  
  output_cols <- c(
    "ANALYTE_NAME",
    "SomaId",
    "TargetFullName",
    "Target",
    "UniProt",
    "EntrezGeneID",
    "EntrezGeneSymbol",
    "Uniprot_Unique",
    "Symbol_Unique",
    "FU",
    "FU_LABEL",
    intersect(c("TREATMENT", "REFERENCE", "CONTRAST", "STATUS"), names(annotated_df)),
    "EFFECT_SIZE",
    "SE",
    "P_VALUE",
    "BH_P_VALUE"
  )
  
  annotated_df <- annotated_df[, output_cols]

  annotated_df
}


# Function: get_translated_results()
#
# Purpose:
#   Add protein naming information from
#   CALERIE_cleaned_protein_translation_table.csv to every coefficients and
#   treatment_effects table of a FAST_omics_WAS() result, keeping the nested
#   structure, row order, and all existing columns.
#   ANALYTE_NAME is matched to the SeqId column (e.g., 10000-28).
#
# Parameters:
#   results:
#     FAST_omics_WAS() result list.
#
#   translation_csv:
#     Path to the protein translation table.
#     Default: "CALERIE_cleaned_protein_translation_table.csv"
#
# Output:
#   The same result list with SomaId, TargetFullName, Target, UniProt,
#   EntrezGeneID, EntrezGeneSymbol, Uniprot_Unique, and Symbol_Unique
#   inserted after ANALYTE_NAME.
#
# Example:
#   translated <- get_translated_results(readRDS("results_full_Proteomics.rds"))

get_translated_results <- function(
    results,
    translation_csv = "CALERIE_cleaned_protein_translation_table.csv"
) {
  translation <- read.csv(
    translation_csv,
    stringsAsFactors = FALSE,
    check.names = FALSE,
    na.strings = c("", "NA")
  )
  stopifnot(!anyDuplicated(translation$SeqId))

  annotation_cols <- c(
    "SomaId",
    "TargetFullName",
    "Target",
    "UniProt",
    "EntrezGeneID",
    "EntrezGeneSymbol",
    "Uniprot_Unique",
    "Symbol_Unique"
  )

  for (analysis_name in c("analysis_change", "analysis_level")) {
    for (group in c("all", "male", "female")) {
      for (table_name in c("coefficients", "treatment_effects")) {
        result_df <- results[[analysis_name]][[group]][[table_name]]
        if (is.null(result_df)) next

        annotation <- translation[
          match(result_df$ANALYTE_NAME, translation$SeqId),
          annotation_cols
        ]
        translated_df <- cbind(
          result_df["ANALYTE_NAME"],
          annotation,
          result_df[setdiff(names(result_df), "ANALYTE_NAME")]
        )
        rownames(translated_df) <- NULL

        results[[analysis_name]][[group]][[table_name]] <- translated_df
      }
    }
  }

  results
}
