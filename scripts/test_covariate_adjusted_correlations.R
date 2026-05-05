#!/usr/bin/env Rscript

source("Multi_Gene_Correlations_to_Signature.R")

set.seed(47)

n <- 24
samples <- sprintf("S%02d", seq_len(n))
batch_numeric <- rep(c(0, 1), each = n / 2)
site <- rep(c("SiteA", "SiteB"), each = n / 2)

gene_confounded <- 10 + 4 * batch_numeric + rnorm(n, sd = 0.4)
signature_latent <- 8 + 5 * batch_numeric + rnorm(n, sd = 0.4)
gene_direct <- signature_latent + rnorm(n, sd = 0.05)

counts <- data.frame(
    Gene = c("GATM", "GAMT", "PTEN", "SPRY2", "CKM"),
    rbind(
        gene_confounded,
        gene_direct,
        signature_latent + rnorm(n, sd = 0.1),
        signature_latent + rnorm(n, sd = 0.1),
        signature_latent + rnorm(n, sd = 0.1)
    ),
    check.names = FALSE
)
colnames(counts) <- c("Gene", samples)

metadata <- data.frame(
    SampleID = samples,
    Category = "AllSamples",
    batch_numeric = batch_numeric,
    site = site,
    constant_covariate = "constant",
    stringsAsFactors = FALSE
)

run_tool <- function(...) {
    Multi_Gene_Correlations_to_Signature(
        normalized_counts = counts,
        sample_metadata = metadata,
        gene_column = "Gene",
        sample_column = "SampleID",
        genes = c("GATM", "GAMT"),
        category_column = "Category",
        categories = "AllSamples",
        signature_name = "Synthetic Signature",
        signature_genes = c("PTEN", "SPRY2", "CKM"),
        plot_adjusted_results = FALSE,
        ...
    )
}

default_res <- run_tool()
stopifnot(!any(grepl("adjusted_partial_corr", colnames(default_res$pathways))))

adjusted_res <- run_tool(
    run_covariate_adjusted = TRUE,
    covariate_columns = "batch_numeric",
    minimum_adjusted_samples = 5
)
adjusted_table <- adjusted_res$pathways
confounded <- adjusted_table[adjusted_table$gene == "GATM", ]
direct <- adjusted_table[adjusted_table$gene == "GAMT", ]

stopifnot(abs(confounded$AllSamples_corr) > 0.8)
stopifnot(abs(confounded$AllSamples_adjusted_partial_corr) < 0.35)
stopifnot(abs(direct$AllSamples_adjusted_partial_corr) > 0.7)
stopifnot(confounded$AllSamples_adjusted_status == "ok")

constant_res <- run_tool(
    run_covariate_adjusted = TRUE,
    covariate_columns = c("batch_numeric", "constant_covariate"),
    minimum_adjusted_samples = 5
)
constant_row <- constant_res$pathways[constant_res$pathways$gene == "GATM", ]
stopifnot(constant_row$AllSamples_covariates_used == "batch_numeric")

categorical_res <- run_tool(
    run_covariate_adjusted = TRUE,
    covariate_columns = "site",
    minimum_adjusted_samples = 5
)
categorical_row <- categorical_res$pathways[categorical_res$pathways$gene == "GATM", ]
stopifnot(categorical_row$AllSamples_adjusted_status == "ok")
stopifnot(categorical_row$AllSamples_covariates_used == "site")

too_few_res <- run_tool(
    run_covariate_adjusted = TRUE,
    covariate_columns = "batch_numeric",
    minimum_adjusted_samples = 100
)
too_few_row <- too_few_res$pathways[too_few_res$pathways$gene == "GATM", ]
stopifnot(too_few_row$AllSamples_adjusted_status == "too_few_complete_samples")
stopifnot(is.na(too_few_row$AllSamples_adjusted_partial_corr))

missing_error <- tryCatch(
    {
        run_tool(
            run_covariate_adjusted = TRUE,
            covariate_columns = "missing_covariate",
            minimum_adjusted_samples = 5
        )
        FALSE
    },
    error = function(e) grepl("Covariate columns not found", conditionMessage(e), fixed = TRUE)
)
stopifnot(isTRUE(missing_error))

cat("Covariate-adjusted correlation tests passed.\n")
