# Multi-Gene Correlations to Signature [IODC] [Beta] - Version 14
# Extracted from NIDAP template: ri.vector.main.template.363cef88-16c4-433b-a709-58aa605f0958
# Description: Correlate a gene panel against a signature score across user-selected categories and
# visualise both individual bar plots and an aggregate heatmap.

utils::globalVariables(c(
    "annotation",
    "corr",
    "gene",
    "p_value",
    "percorder"
))

#' Multi-Gene Correlations to Signature [IODC] [Beta] (v14)
#'
#' Reimplementation of the NIDAP "Multi-Gene Correlations to Signature" template (version 14).
#' The helper computes Pearson correlations between a user-supplied gene panel and a signature score,
#' generates per-category correlation bar plots, and renders a combined heatmap. Results are returned
#' alongside the generated plots and run metadata so downstream notebooks can reproduce the template output.
#'
#' @param normalized_counts Data frame of normalized counts (genes in rows, samples in columns).
#' @param sample_metadata Data frame of sample metadata containing category assignments.
#' @param gene_column Character string naming the gene identifier column in `normalized_counts`.
#' @param sample_column Character string naming the sample identifier column in `sample_metadata`.
#' @param samples_to_include Character vector of sample identifiers to analyse. Defaults to the
#'   intersection of samples shared by counts and metadata when `NULL`.
#' @param genes Character vector of genes to correlate against the signature.
#' @param category_column Character string naming the metadata column that defines categories.
#' @param categories Character vector of category values to include; add the literal lowercase value `all`
#'   to request aggregate plots/tables spanning every provided category.
#' @param signature_name Character string used in plot titles for the signature.
#' @param signature_genes Character vector of genes defining the signature score (averaged per sample).
#' @param margin_adjust Numeric margin adjustment (cm) for shifting row labels in the heatmap.
#' @param show_row_dendrogram Logical controlling whether to draw the row dendrogram.
#' @param heatmap_width Numeric width (cm) applied to each heatmap column.
#' @param add_text_to_heatmap Logical; when `TRUE`, prints correlation values inside the heatmap cells.
#' @param rename_categories Optional character vector supplying display labels for each category in order.
#' @param sum_duplicates Logical; when `TRUE`, duplicate gene rows are summed, otherwise the maximum row is kept.
#' @param clinical_columns Character vector naming metadata columns to correlate against the signature or gene panel.
#' @param clinical_use_signature Logical; when `TRUE`, correlate the computed signature score with the requested clinical columns.
#' @param clinical_use_genes Logical; when `TRUE`, compute per-gene correlations versus the requested clinical columns.
#' @param clinical_box_colors Optional color vector used for clinical categorical box plots; defaults to a 20-color palette.
#' @param run_covariate_adjusted Logical; when `TRUE`, compute partial Pearson correlations adjusted for metadata covariates.
#' @param covariate_columns Character vector naming metadata columns to adjust for in the partial correlations.
#' @param minimum_adjusted_samples Minimum complete-case samples required for a covariate-adjusted correlation.
#' @param plot_adjusted_results Logical; when `TRUE`, return adjusted bar plots, heatmap, and residual scatter plots.
#'
#' @return List with components `pathways` (merged correlation table), `plots` (per-category bar plots and the
#'   heatmap object), and `run_parameters` (metadata describing the run setup).
#' @export
#'
Multi_Gene_Correlations_to_Signature <- function(
  normalized_counts,
  sample_metadata,
  gene_column,
  sample_column,
  samples_to_include = NULL,
  genes = character(),
  category_column,
  categories = character(),
  signature_name = "Signature",
  signature_genes = character(),
  margin_adjust = 4,
  show_row_dendrogram = FALSE,
  heatmap_width = 6,
  add_text_to_heatmap = TRUE,
  rename_categories = character(),
    sum_duplicates = FALSE,
    clinical_columns = character(),
    clinical_use_signature = TRUE,
    clinical_use_genes = FALSE,
    clinical_box_colors = character(),
    run_covariate_adjusted = FALSE,
    covariate_columns = character(),
    minimum_adjusted_samples = 5,
    plot_adjusted_results = TRUE
) {
    suppressPackageStartupMessages({
        library(dplyr)
        library(tidyr)
        library(stringr)
        library(ggplot2)
        library(ComplexHeatmap)
        library(circlize)
        library(RColorBrewer)
        library(purrr)
        library(grid)
    })

    if (!requireNamespace("l2psupp", quietly = TRUE)) {
        stop("Package 'l2psupp' is required for gene symbol updates.")
    }

    if (!is.data.frame(normalized_counts)) {
        stop("normalized_counts must be a data frame.")
    }
    if (!is.data.frame(sample_metadata)) {
        stop("sample_metadata must be a data frame.")
    }
    if (!gene_column %in% colnames(normalized_counts)) {
        stop("gene_column not found in normalized_counts.")
    }
    if (!sample_column %in% colnames(sample_metadata)) {
        stop("sample_column not found in sample_metadata.")
    }
    if (!category_column %in% colnames(sample_metadata)) {
        stop("category_column not found in sample_metadata.")
    }

    if (length(genes) == 0) {
        stop("genes vector must not be empty.")
    }
    if (length(signature_genes) == 0) {
        stop("signature_genes vector must not be empty.")
    }
    if (length(categories) == 0) {
        stop("categories vector must not be empty.")
    }

    categories <- unique(categories)
    categories_original <- categories
    include_all_category <- any(categories_original == "all")
    categories <- categories_original[categories_original != "all"]
    if (length(categories) == 0) {
        stop("Provide at least one concrete category (excluding the optional 'all' flag).")
    }
    if (length(rename_categories) > 0) {
        valid_lengths <- length(categories)
        if (include_all_category) {
            valid_lengths <- c(valid_lengths, length(categories_original))
        }
        if (!length(rename_categories) %in% valid_lengths) {
            stop("rename_categories must match the number of explicit categories, with an optional extra label for 'all'.")
        }
    }

    if (!is.logical(clinical_use_signature) || length(clinical_use_signature) != 1) {
        stop("clinical_use_signature must be a single logical value.")
    }
    if (!is.logical(clinical_use_genes) || length(clinical_use_genes) != 1) {
        stop("clinical_use_genes must be a single logical value.")
    }
    if (!is.logical(run_covariate_adjusted) || length(run_covariate_adjusted) != 1) {
        stop("run_covariate_adjusted must be a single logical value.")
    }
    if (!is.logical(plot_adjusted_results) || length(plot_adjusted_results) != 1) {
        stop("plot_adjusted_results must be a single logical value.")
    }
    if (!is.numeric(minimum_adjusted_samples) || length(minimum_adjusted_samples) != 1 || is.na(minimum_adjusted_samples) || minimum_adjusted_samples < 3) {
        stop("minimum_adjusted_samples must be a single numeric value of at least 3.")
    }
    clinical_columns <- unique(clinical_columns)
    clinical_columns <- clinical_columns[clinical_columns != ""]
    covariate_columns <- unique(covariate_columns)
    covariate_columns <- covariate_columns[covariate_columns != ""]
        default_clinical_colors <- c(
            "#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd",
            "#8c564b", "#e377c2", "#7f7f7f", "#bcbd22", "#17becf",
            "#393b79", "#8c6d31", "#e6550d", "#31a354", "#756bb1",
            "#636363", "#843c39", "#ad494a", "#637939", "#8c6d31"
        )
        clinical_color_palette <- clinical_box_colors
        if (length(clinical_color_palette) == 0) {
            clinical_color_palette <- default_clinical_colors
        }

    if (length(clinical_columns) > 0) {
        missing_clinical <- setdiff(clinical_columns, colnames(sample_metadata))
        if (length(missing_clinical) > 0) {
            warning(sprintf(
                "Clinical columns not found in metadata and will be ignored: %s",
                paste(missing_clinical, collapse = ", ")
            ))
            clinical_columns <- intersect(clinical_columns, colnames(sample_metadata))
        }
    }
    if (isTRUE(run_covariate_adjusted)) {
        if (length(covariate_columns) == 0) {
            stop("covariate_columns must include at least one metadata column when run_covariate_adjusted is TRUE.")
        }
        missing_covariates <- setdiff(covariate_columns, colnames(sample_metadata))
        if (length(missing_covariates) > 0) {
            stop(sprintf(
                "Covariate columns not found in metadata: %s",
                paste(missing_covariates, collapse = ", ")
            ))
        }
    }

    meta_filtered <- sample_metadata %>%
        filter(.data[[category_column]] %in% categories)
    if (nrow(meta_filtered) == 0) {
        stop("No samples remain after filtering to the requested categories.")
    }

    available_from_counts <- setdiff(colnames(normalized_counts), gene_column)
    if (is.null(samples_to_include) || length(samples_to_include) == 0) {
        samples_to_include <- intersect(meta_filtered[[sample_column]], available_from_counts)
    } else {
        samples_to_include <- intersect(unique(samples_to_include), available_from_counts)
        samples_to_include <- intersect(samples_to_include, meta_filtered[[sample_column]])
    }
    if (length(samples_to_include) == 0) {
        stop("No overlapping samples between counts and metadata after applying selections.")
    }

    missing_samples <- setdiff(meta_filtered[[sample_column]], available_from_counts)
    if (length(missing_samples) > 0) {
        warning(sprintf("%d metadata samples are missing in the counts matrix and will be ignored.", length(missing_samples)))
    }

    meta_filtered <- meta_filtered %>%
        filter(.data[[sample_column]] %in% samples_to_include)

    normalized_counts <- normalized_counts %>%
        select(dplyr::all_of(c(gene_column, samples_to_include)))

    numeric_columns <- setdiff(colnames(normalized_counts), gene_column)
    numeric_columns <- numeric_columns[sapply(normalized_counts[numeric_columns], is.numeric)]
    if (length(numeric_columns) == 0) {
        stop("No numeric sample columns detected in normalized_counts after filtering.")
    }

    update_gene_symbols <- function(gene_vec) {
        if (length(gene_vec) == 0) {
            mapping <- data.frame(old = character(), newname = character(), stringsAsFactors = FALSE)
            return(list(updated = character(), mapping = mapping))
        }
        upd <- l2psupp::updategenes(gene_vec, trust = 1)
        if (is.data.frame(upd) && "newname" %in% colnames(upd)) {
            mapping <- upd
            new_names <- upd$newname
        } else if (is.list(upd) && !is.null(upd$newname)) {
            mapping <- as.data.frame(upd, stringsAsFactors = FALSE)
            new_names <- mapping$newname
        } else {
            new_names <- as.character(upd)
            mapping <- data.frame(
                old = gene_vec,
                newname = new_names,
                stringsAsFactors = FALSE
            )
        }
        if (!"old" %in% colnames(mapping)) {
            mapping$old <- gene_vec
        }
        if (!"newname" %in% colnames(mapping)) {
            mapping$newname <- unname(new_names)
        }
        list(updated = unname(new_names), mapping = mapping)
    }

    extract_mapping_column <- function(mapping, column) {
        if (is.null(mapping) || !column %in% colnames(mapping)) {
            return(character())
        }
        mapping[[column]]
    }

    genes_info <- update_gene_symbols(genes)
    genes_requested_original <- extract_mapping_column(genes_info$mapping, "old")
    genes_requested_new <- extract_mapping_column(genes_info$mapping, "newname")
    genes_requested_original <- genes_requested_original[!is.na(genes_requested_original)]
    genes_requested_new <- genes_requested_new[!is.na(genes_requested_new)]
    genes <- genes_info$updated

    signature_info <- update_gene_symbols(signature_genes)
    signature_requested_original <- extract_mapping_column(signature_info$mapping, "old")
    signature_requested_new <- extract_mapping_column(signature_info$mapping, "newname")
    signature_requested_original <- signature_requested_original[!is.na(signature_requested_original)]
    signature_requested_new <- signature_requested_new[!is.na(signature_requested_new)]
    signature_genes <- signature_info$updated

    if (nrow(genes_info$mapping) > 0) {
        message("Gene name updates (requested → used):")
        apply(genes_info$mapping, 1, function(row) message(sprintf("  %s → %s", row[["old"]], row[["newname"]])))
    }
    if (nrow(signature_info$mapping) > 0) {
        message("Signature gene updates (requested → used):")
        apply(signature_info$mapping, 1, function(row) message(sprintf("  %s → %s", row[["old"]], row[["newname"]])))
    }

    normcounts_filt <- normalized_counts %>%
        filter(.data[[gene_column]] != "---") %>%
        select(dplyr::all_of(c(gene_column, numeric_columns)))

    if (sum_duplicates) {
        normcounts_filt <- normcounts_filt %>%
            group_by(.data[[gene_column]]) %>%
            summarise(across(everything(), ~ sum(.x, na.rm = TRUE)), .groups = "drop")
    } else {
        normcounts_filt <- normcounts_filt %>%
            mutate(.max_row = rowSums(across(-dplyr::all_of(gene_column), ~ replace(.x, is.na(.x), 0)))) %>%
            group_by(.data[[gene_column]]) %>%
            filter(.max_row == max(.max_row, na.rm = TRUE)) %>%
            select(-.max_row) %>%
            ungroup()
    }

    normcounts_matrix <- normcounts_filt %>%
        select(-dplyr::all_of(gene_column)) %>%
        as.matrix()
    rownames(normcounts_matrix) <- normcounts_filt[[gene_column]]

    genes_present <- intersect(genes, rownames(normcounts_matrix))
    if (length(genes_present) == 0) {
        stop("None of the requested genes are present in the normalized counts matrix.")
    }

    signature_present <- intersect(signature_genes, rownames(normcounts_matrix))
    if (length(signature_present) == 0) {
        stop("None of the signature genes are present in the normalized counts matrix.")
    }

    gene_expression <- normcounts_matrix[genes_present, samples_to_include, drop = FALSE]
    signature_counts <- normcounts_matrix[signature_present, samples_to_include, drop = FALSE]
    signature_vector <- colMeans(signature_counts, na.rm = TRUE)

    signature_used_display <- if (length(signature_present) > 0) signature_present else signature_genes
    signature_label <- paste(signature_name, "Signature")
    signature_gene_label <- paste(signature_used_display, collapse = ", ")
    full_signature_title <- sprintf("%s (%s)", signature_label, signature_gene_label)

    rd_bu_colors <- RColorBrewer::brewer.pal(11, "RdBu")

    calc_correlation <- function(df, vec) {
        apply(df, 1, function(row) {
            ok <- complete.cases(row, vec)
            if (sum(ok) >= 3) {
                test_result <- suppressWarnings(stats::cor.test(row[ok], vec[ok], method = "pearson"))
                ci <- test_result$conf.int
                if (is.null(ci) || length(ci) < 2) {
                    ci_vals <- c(NA_real_, NA_real_)
                } else {
                    ci_vals <- ci[1:2]
                }
                list(
                    corr = round(unname(test_result$estimate), 3),
                    pval = test_result$p.value,
                    conf_low = ci_vals[1],
                    conf_high = ci_vals[2]
                )
            } else {
                list(corr = NA_real_, pval = NA_real_, conf_low = NA_real_, conf_high = NA_real_)
            }
        })
    }

    usable_adjustment_covariates <- function(model_df, requested_covariates) {
        requested_covariates[vapply(requested_covariates, function(covariate) {
            values <- model_df[[covariate]]
            if (all(is.na(values))) {
                return(FALSE)
            }
            length(unique(values[!is.na(values)])) > 1
        }, logical(1))]
    }

    residualize_values <- function(values, covariate_df, covariates_used) {
        model_df <- data.frame(value = values, covariate_df[, covariates_used, drop = FALSE], check.names = FALSE)
        formula_text <- paste("value ~", paste(sprintf("`%s`", covariates_used), collapse = " + "))
        stats::residuals(stats::lm(stats::as.formula(formula_text), data = model_df))
    }

    partial_correlation_one <- function(gene_values, signature_values, metadata_df, requested_covariates) {
        model_df <- data.frame(
            gene_expression = as.numeric(gene_values),
            signature_score = as.numeric(signature_values),
            metadata_df[, requested_covariates, drop = FALSE],
            check.names = FALSE
        )
        model_df <- model_df[stats::complete.cases(model_df), , drop = FALSE]
        if (nrow(model_df) < minimum_adjusted_samples) {
            return(list(
                partial_corr = NA_real_,
                p_value = NA_real_,
                conf_low = NA_real_,
                conf_high = NA_real_,
                n = nrow(model_df),
                covariates_used = character(),
                status = "too_few_complete_samples"
            ))
        }

        covariates_used <- usable_adjustment_covariates(model_df, requested_covariates)
        if (length(covariates_used) == 0) {
            return(list(
                partial_corr = NA_real_,
                p_value = NA_real_,
                conf_low = NA_real_,
                conf_high = NA_real_,
                n = nrow(model_df),
                covariates_used = character(),
                status = "no_usable_covariates"
            ))
        }

        gene_residuals <- residualize_values(model_df$gene_expression, model_df, covariates_used)
        signature_residuals <- residualize_values(model_df$signature_score, model_df, covariates_used)
        ok <- stats::complete.cases(gene_residuals, signature_residuals)
        if (sum(ok) < 3 || stats::sd(gene_residuals[ok]) == 0 || stats::sd(signature_residuals[ok]) == 0) {
            return(list(
                partial_corr = NA_real_,
                p_value = NA_real_,
                conf_low = NA_real_,
                conf_high = NA_real_,
                n = sum(ok),
                covariates_used = covariates_used,
                status = "insufficient_residual_variance"
            ))
        }

        test_result <- suppressWarnings(stats::cor.test(gene_residuals[ok], signature_residuals[ok], method = "pearson"))
        ci <- test_result$conf.int
        ci_vals <- if (is.null(ci) || length(ci) < 2) c(NA_real_, NA_real_) else ci[1:2]
        list(
            partial_corr = round(unname(test_result$estimate), 3),
            p_value = test_result$p.value,
            conf_low = ci_vals[1],
            conf_high = ci_vals[2],
            n = sum(ok),
            covariates_used = covariates_used,
            status = "ok"
        )
    }

    calculate_adjusted_correlation <- function(filtcounts, signature_values, category_metadata) {
        if (!isTRUE(run_covariate_adjusted)) {
            return(NULL)
        }
        sample_order <- colnames(filtcounts)
        category_metadata <- category_metadata[match(sample_order, category_metadata[[sample_column]]), , drop = FALSE]
        adjusted_results <- lapply(rownames(filtcounts), function(current_gene) {
            partial_correlation_one(
                gene_values = filtcounts[current_gene, ],
                signature_values = signature_values,
                metadata_df = category_metadata,
                requested_covariates = covariate_columns
            )
        })

        adjusted_table <- data.frame(
            gene = rownames(filtcounts),
            adjusted_partial_corr = vapply(adjusted_results, function(x) x$partial_corr, numeric(1)),
            adjusted_p_value = vapply(adjusted_results, function(x) x$p_value, numeric(1)),
            adjusted_conf_low = vapply(adjusted_results, function(x) x$conf_low, numeric(1)),
            adjusted_conf_high = vapply(adjusted_results, function(x) x$conf_high, numeric(1)),
            adjusted_n = vapply(adjusted_results, function(x) x$n, integer(1)),
            covariates_requested = paste(covariate_columns, collapse = ";"),
            covariates_used = vapply(adjusted_results, function(x) paste(x$covariates_used, collapse = ";"), character(1)),
            adjusted_status = vapply(adjusted_results, function(x) x$status, character(1)),
            stringsAsFactors = FALSE
        )
        adjusted_table$adjusted_p_adj <- stats::p.adjust(adjusted_table$adjusted_p_value, method = "BH")
        adjusted_table
    }

    build_adjusted_barplot <- function(adjusted_table, category_label) {
        if (!isTRUE(plot_adjusted_results) || is.null(adjusted_table) || nrow(adjusted_table) == 0) {
            return(NULL)
        }
        adjusted_plot_table <- adjusted_table %>%
            mutate(
                annotation = dplyr::case_when(
                    is.na(.data$adjusted_p_adj) ~ "",
                    .data$adjusted_p_adj < 0.001 ~ "***",
                    .data$adjusted_p_adj < 0.01 ~ "**",
                    .data$adjusted_p_adj < 0.05 ~ "*",
                    TRUE ~ ""
                ),
                gene = reorder(.data$gene, .data$adjusted_partial_corr, na.rm = TRUE),
                text_hjust = ifelse(.data$adjusted_partial_corr >= 0, -0.4, 1.4)
            )

        max_abs_plot <- max(abs(adjusted_plot_table$adjusted_partial_corr), na.rm = TRUE)
        if (!is.finite(max_abs_plot) || max_abs_plot == 0) {
            max_abs_plot <- 1
        }
        rounding_step_plot <- max(0.1, signif(max_abs_plot / 5, 1))
        max_abs_plot <- ceiling(max_abs_plot / rounding_step_plot) * rounding_step_plot
        mid_plot <- max_abs_plot / 2

        title_text <- sprintf(
            "Adjusted partial correlation to %s in %s",
            full_signature_title,
            category_label
        )
        wrapped_title <- stringr::str_wrap(title_text, width = ifelse(nchar(title_text) > 80, 60, 80))

        ggplot(adjusted_plot_table, aes(x = gene, y = adjusted_partial_corr, fill = adjusted_partial_corr)) +
            geom_bar(stat = "identity") +
            theme_bw() +
            coord_flip() +
            geom_text(aes(label = annotation, hjust = text_hjust), color = "black") +
            scale_fill_gradientn(
                colors = rev(rd_bu_colors),
                na.value = "grey80",
                guide = "colourbar",
                limits = c(-max_abs_plot, max_abs_plot),
                breaks = c(-max_abs_plot, -mid_plot, 0, mid_plot, max_abs_plot)
            ) +
            scale_y_continuous(limits = c(-1, 1)) +
            theme_bw() +
            labs(
                title = wrapped_title,
                subtitle = sprintf("Adjusted for: %s", paste(covariate_columns, collapse = ", ")),
                x = "Gene",
                y = "Partial Correlation Coefficient"
            )
    }

    build_adjusted_residual_scatter <- function(filtcounts, signature_values, category_metadata, adjusted_table, category_label) {
        if (!isTRUE(plot_adjusted_results) || is.null(adjusted_table) || nrow(adjusted_table) == 0 || nrow(filtcounts) > 12) {
            return(NULL)
        }
        sample_order <- colnames(filtcounts)
        category_metadata <- category_metadata[match(sample_order, category_metadata[[sample_column]]), , drop = FALSE]

        scatter_records <- lapply(rownames(filtcounts), function(current_gene) {
            result_row <- adjusted_table[adjusted_table$gene == current_gene, , drop = FALSE]
            if (nrow(result_row) == 0 || result_row$adjusted_status[1] != "ok") {
                return(NULL)
            }
            covariates_used <- strsplit(result_row$covariates_used[1], ";", fixed = TRUE)[[1]]
            covariates_used <- covariates_used[nzchar(covariates_used)]
            model_df <- data.frame(
                gene_expression = as.numeric(filtcounts[current_gene, ]),
                signature_score = as.numeric(signature_values),
                category_metadata[, covariates_used, drop = FALSE],
                check.names = FALSE
            )
            model_df <- model_df[stats::complete.cases(model_df), , drop = FALSE]
            if (nrow(model_df) < minimum_adjusted_samples) {
                return(NULL)
            }
            data.frame(
                gene = current_gene,
                gene_residual = residualize_values(model_df$gene_expression, model_df, covariates_used),
                signature_residual = residualize_values(model_df$signature_score, model_df, covariates_used),
                gene_label = sprintf(
                    "%s (partial r=%.2f, p=%.2g)",
                    current_gene,
                    result_row$adjusted_partial_corr[1],
                    result_row$adjusted_p_value[1]
                ),
                stringsAsFactors = FALSE
            )
        })
        scatter_df <- dplyr::bind_rows(scatter_records)
        if (nrow(scatter_df) == 0) {
            return(NULL)
        }
        ggplot(scatter_df, aes(x = signature_residual, y = gene_residual)) +
            geom_point(alpha = 0.6, size = 1.5, color = "#336699") +
            geom_smooth(method = "lm", se = FALSE, color = "#FF8C00") +
            facet_wrap(~gene_label, scales = "free") +
            theme_bw() +
            labs(
                title = sprintf("Covariate-adjusted %s vs Gene Expression in %s", full_signature_title, category_label),
                subtitle = sprintf("Residualized on: %s", paste(covariate_columns, collapse = ", ")),
                x = sprintf("%s Score Residual", full_signature_title),
                y = "Gene Expression Residual"
            )
    }

    calculate_correlation <- function(filtcounts, signature_values, category_label, category_metadata = NULL) {
        results <- calc_correlation(filtcounts, signature_values)
        correlations <- vapply(results, function(x) x$corr, numeric(1))
        p_values <- vapply(results, function(x) x$pval, numeric(1))
        conf_low <- vapply(results, function(x) x$conf_low, numeric(1))
        conf_high <- vapply(results, function(x) x$conf_high, numeric(1))

        corr_table <- data.frame(
            gene = names(correlations),
            corr = correlations,
            p_value = p_values,
            conf_low = conf_low,
            conf_high = conf_high,
            stringsAsFactors = FALSE
        )
        corr_table$p_adj <- stats::p.adjust(corr_table$p_value, method = "BH")
        corr_table$abs_corr <- abs(corr_table$corr)
        corr_table <- corr_table %>%
            mutate(
                annotation = dplyr::case_when(
                    is.na(.data$p_adj) ~ "",
                    .data$p_adj < 0.001 ~ "***",
                    .data$p_adj < 0.01 ~ "**",
                    .data$p_adj < 0.05 ~ "*",
                    TRUE ~ ""
                ),
                gene = reorder(.data$gene, .data$corr, na.rm = TRUE),
                text_hjust = ifelse(.data$corr >= 0, -0.4, 1.4)
            )

        signature_df <- data.frame(
            sample = names(signature_values),
            signature = as.numeric(signature_values),
            stringsAsFactors = FALSE
        )
        expression_wide <- as.data.frame(t(filtcounts), stringsAsFactors = FALSE)
        expression_wide$sample <- rownames(expression_wide)
        label_df <- corr_table %>%
            mutate(
                gene_label = dplyr::case_when(
                    is.na(.data$corr) ~ as.character(.data$gene),
                    is.na(.data$p_value) ~ sprintf("%s (r=%.2f)", as.character(.data$gene), .data$corr),
                    TRUE ~ sprintf("%s (r=%.2f, p=%.2g)", as.character(.data$gene), .data$corr, .data$p_value)
                ),
                gene_chr = as.character(.data$gene)
            ) %>%
            select(gene_chr, gene_label)

        scatter_df <- expression_wide %>%
            tidyr::pivot_longer(
                cols = -sample,
                names_to = "gene",
                values_to = "expression"
            ) %>%
            left_join(signature_df, by = "sample") %>%
            mutate(
                category = category_label
            ) %>%
            filter(!is.na(.data$expression), !is.na(.data$signature)) %>%
            mutate(gene_chr = as.character(.data$gene)) %>%
            left_join(label_df, by = "gene_chr") %>%
            mutate(gene_label = ifelse(is.na(.data$gene_label), as.character(.data$gene), .data$gene_label)) %>%
            select(-gene_chr)

        title_text <- sprintf(
            "Correlation to %s in %s (n=%d)",
            full_signature_title,
            category_label,
            length(signature_values)
        )
        wrapped_title <- stringr::str_wrap(title_text, width = ifelse(nchar(title_text) > 80, 60, 80))
        title_size <- ifelse(nchar(title_text) > 80, 12, 15)

        max_abs_plot <- max(abs(corr_table$corr), na.rm = TRUE)
        if (!is.finite(max_abs_plot) || max_abs_plot == 0) {
            max_abs_plot <- 1
        }
        rounding_step_plot <- max(0.1, signif(max_abs_plot / 5, 1))
        max_abs_plot <- ceiling(max_abs_plot / rounding_step_plot) * rounding_step_plot
        mid_plot <- max_abs_plot / 2
        fill_breaks <- c(-max_abs_plot, -mid_plot, 0, mid_plot, max_abs_plot)
        fill_labels <- c(
            sprintf("-%0.2f", max_abs_plot),
            sprintf("-%0.2f", mid_plot),
            "0.00",
            sprintf("%0.2f", mid_plot),
            sprintf("%0.2f", max_abs_plot)
        )

        gp <- ggplot(corr_table, aes(x = gene, y = corr, fill = corr)) +
            geom_bar(stat = "identity") +
            theme_bw() +
            coord_flip() +
            geom_text(
                aes(label = annotation, hjust = text_hjust),
                color = "black"
            ) +
            scale_fill_gradientn(
                colors = rev(rd_bu_colors),
                na.value = "grey80",
                guide = "colourbar",
                limits = c(-max_abs_plot, max_abs_plot),
                breaks = fill_breaks,
                labels = fill_labels
            ) +
            scale_y_continuous(limits = c(-1, 1)) +
            theme(
                axis.text.y = element_text(hjust = 1, size = 12),
                axis.text.x = element_text(size = 12),
                axis.title.y = element_text(size = 14, margin = margin(t = 10, b = 10)),
                axis.title.x = element_text(size = 14, margin = margin(t = 10, b = 10)),
                plot.title = element_text(hjust = 0.5, size = title_size)
            ) +
            labs(
                title = wrapped_title,
                x = "Gene",
                y = "Correlation Coefficient"
            )
        print(gp)

        corr_table <- corr_table %>% arrange(.data$corr)
        tidy_table <- corr_table %>%
            as.data.frame() %>%
            select(gene, corr, p_value, p_adj, conf_low, conf_high)

        adjusted_table <- NULL
        adjusted_plot <- NULL
        adjusted_scatter <- NULL
        if (isTRUE(run_covariate_adjusted)) {
            adjusted_table <- calculate_adjusted_correlation(filtcounts, signature_values, category_metadata)
            tidy_table <- dplyr::left_join(tidy_table, adjusted_table, by = "gene")
            adjusted_plot <- build_adjusted_barplot(adjusted_table, category_label)
            adjusted_scatter <- build_adjusted_residual_scatter(
                filtcounts,
                signature_values,
                category_metadata,
                adjusted_table,
                category_label
            )
        }

        colnames(tidy_table)[colnames(tidy_table) == "corr"] <- paste0(category_label, "_corr")
        colnames(tidy_table)[colnames(tidy_table) == "p_value"] <- paste0(category_label, "_p_value")
        colnames(tidy_table)[colnames(tidy_table) == "p_adj"] <- paste0(category_label, "_p_adj")
        colnames(tidy_table)[colnames(tidy_table) == "conf_low"] <- paste0(category_label, "_conf_low")
        colnames(tidy_table)[colnames(tidy_table) == "conf_high"] <- paste0(category_label, "_conf_high")
        colnames(tidy_table)[colnames(tidy_table) == "adjusted_partial_corr"] <- paste0(category_label, "_adjusted_partial_corr")
        colnames(tidy_table)[colnames(tidy_table) == "adjusted_p_value"] <- paste0(category_label, "_adjusted_p_value")
        colnames(tidy_table)[colnames(tidy_table) == "adjusted_p_adj"] <- paste0(category_label, "_adjusted_p_adj")
        colnames(tidy_table)[colnames(tidy_table) == "adjusted_conf_low"] <- paste0(category_label, "_adjusted_conf_low")
        colnames(tidy_table)[colnames(tidy_table) == "adjusted_conf_high"] <- paste0(category_label, "_adjusted_conf_high")
        colnames(tidy_table)[colnames(tidy_table) == "adjusted_n"] <- paste0(category_label, "_adjusted_n")
        colnames(tidy_table)[colnames(tidy_table) == "covariates_requested"] <- paste0(category_label, "_covariates_requested")
        colnames(tidy_table)[colnames(tidy_table) == "covariates_used"] <- paste0(category_label, "_covariates_used")
        colnames(tidy_table)[colnames(tidy_table) == "adjusted_status"] <- paste0(category_label, "_adjusted_status")
        colnames(tidy_table) <- gsub(" ", "", colnames(tidy_table), fixed = TRUE)

        list(
            table = tidy_table,
            plot = gp,
            scatter = scatter_df,
            adjusted_plot = adjusted_plot,
            adjusted_scatter = adjusted_scatter,
            adjusted_table = adjusted_table
        )
    }

    correlate_rows_with_vector <- function(expr_matrix, target_vec, target_label, target_type) {
        if (is.null(expr_matrix) || nrow(expr_matrix) == 0) {
            return(NULL)
        }
        gene_names <- rownames(expr_matrix)
        results <- lapply(seq_along(gene_names), function(idx) {
            row_values <- expr_matrix[idx, ]
            ok <- stats::complete.cases(row_values, target_vec)
            n_ok <- sum(ok)
            if (n_ok < 3) {
                return(data.frame(
                    gene = gene_names[idx],
                    clinical_target = target_label,
                    target_type = target_type,
                    corr = NA_real_,
                    p_value = NA_real_,
                    conf_low = NA_real_,
                    conf_high = NA_real_,
                    n = n_ok,
                    stringsAsFactors = FALSE
                ))
            }
            test_result <- suppressWarnings(stats::cor.test(row_values[ok], target_vec[ok], method = "pearson"))
            ci_vals <- if (!is.null(test_result$conf.int) && length(test_result$conf.int) >= 2) {
                test_result$conf.int[1:2]
            } else {
                c(NA_real_, NA_real_)
            }
            data.frame(
                gene = gene_names[idx],
                clinical_target = target_label,
                target_type = target_type,
                corr = unname(test_result$estimate),
                p_value = test_result$p.value,
                conf_low = ci_vals[1],
                conf_high = ci_vals[2],
                n = n_ok,
                stringsAsFactors = FALSE
            )
        })
        df <- dplyr::bind_rows(results)
        if (nrow(df) == 0) {
            return(NULL)
        }
        df$p_adj <- stats::p.adjust(df$p_value, method = "BH")
        df
    }

    correlate_signature_with_vector <- function(signature_vec, target_vec, target_label, target_type) {
        ok <- stats::complete.cases(signature_vec, target_vec)
        n_ok <- sum(ok)
        if (n_ok < 3) {
            return(NULL)
        }
        test_result <- suppressWarnings(stats::cor.test(signature_vec[ok], target_vec[ok], method = "pearson"))
        ci_vals <- if (!is.null(test_result$conf.int) && length(test_result$conf.int) >= 2) {
            test_result$conf.int[1:2]
        } else {
            c(NA_real_, NA_real_)
        }
        data.frame(
            clinical_target = target_label,
            target_type = target_type,
            corr = unname(test_result$estimate),
            p_value = test_result$p.value,
            conf_low = ci_vals[1],
            conf_high = ci_vals[2],
            n = n_ok,
            stringsAsFactors = FALSE
        )
    }

    build_gene_numeric_scatter <- function(expr_matrix, numeric_vec, target_label, corr_df) {
        if (is.null(expr_matrix) || nrow(expr_matrix) == 0) {
            return(NULL)
        }
        if (is.null(corr_df) || nrow(corr_df) == 0) {
            return(NULL)
        }
        long_df <- as.data.frame(t(expr_matrix), stringsAsFactors = FALSE)
        long_df$sample <- rownames(long_df)
        tidy_df <- long_df %>%
            tidyr::pivot_longer(
                cols = -sample,
                names_to = "gene",
                values_to = "expression"
            ) %>%
            mutate(clinical_value = numeric_vec[match(sample, colnames(expr_matrix))]) %>%
            filter(!is.na(clinical_value), !is.na(expression))
        if (nrow(tidy_df) == 0) {
            return(NULL)
        }
        label_df <- corr_df %>%
            dplyr::select(gene, corr, p_value) %>%
            mutate(
                gene_label = dplyr::case_when(
                    is.na(corr) ~ gene,
                    is.na(p_value) ~ sprintf("%s (r=%.2f)", gene, corr),
                    TRUE ~ sprintf("%s (r=%.2f, p=%.2g)", gene, corr, p_value)
                )
            )
        tidy_df <- tidy_df %>%
            left_join(label_df, by = "gene") %>%
            mutate(gene_label = ifelse(is.na(gene_label), gene, gene_label))
        ggplot(tidy_df, aes(x = clinical_value, y = expression)) +
            geom_point(alpha = 0.7, color = "#336699") +
            geom_smooth(method = "lm", se = FALSE, color = "#FF8C00") +
            facet_wrap(~gene_label, scales = "free_y") +
            theme_bw() +
            labs(
                title = sprintf("Genes vs %s", target_label),
                x = sprintf("%s (clinical)", target_label),
                y = "Gene Expression"
            )
    }

    compute_clinical_correlations <- function(
        clinical_columns,
        metadata,
        sample_column,
        expression_matrix,
        signature_values,
        use_signature,
        use_genes
    ) {
        if (length(clinical_columns) == 0 || (!use_signature && !use_genes)) {
            return(NULL)
        }

        significance_annotation <- function(pvalues) {
            dplyr::case_when(
                is.na(pvalues) ~ "",
                pvalues < 0.001 ~ "***",
                pvalues < 0.01 ~ "**",
                pvalues < 0.05 ~ "*",
                TRUE ~ ""
            )
        }

        add_barplot_scaling <- function(df) {
            max_abs <- max(abs(df$corr), na.rm = TRUE)
            if (!is.finite(max_abs) || max_abs == 0) {
                max_abs <- 1
            }
            rounding_step <- max(0.1, signif(max_abs / 5, 1))
            max_abs <- ceiling(max_abs / rounding_step) * rounding_step
            list(max_abs = max_abs, mid = max_abs / 2)
        }

        build_signature_barplot <- function(df) {
            if (is.null(df) || nrow(df) == 0) {
                return(NULL)
            }
            scaling <- add_barplot_scaling(df)
            df <- df %>%
                mutate(
                    clinical_target = stringr::str_wrap(clinical_target, width = 24),
                    label = significance_annotation(p_value),
                    text_hjust = ifelse(corr >= 0, -0.3, 1.3),
                    clinical_target = reorder(clinical_target, corr, na.rm = TRUE)
                )
            ggplot(df, aes(x = clinical_target, y = corr, fill = corr)) +
                geom_col() +
                coord_flip() +
                theme_bw() +
                geom_text(aes(label = label, hjust = text_hjust), color = "black") +
                scale_fill_gradientn(
                    colors = rev(rd_bu_colors),
                    limits = c(-scaling$max_abs, scaling$max_abs),
                    breaks = c(-scaling$max_abs, -scaling$mid, 0, scaling$mid, scaling$max_abs),
                    labels = sprintf("%.2f", c(-scaling$max_abs, -scaling$mid, 0, scaling$mid, scaling$max_abs)),
                    na.value = "grey85"
                ) +
                scale_y_continuous(limits = c(-1, 1)) +
                labs(
                    title = "Signature vs Clinical Parameters",
                    x = "Clinical Parameter",
                    y = "Correlation"
                ) +
                theme(
                    plot.title = element_text(hjust = 0.5, size = 14),
                    axis.text.y = element_text(size = 11),
                    axis.text.x = element_text(size = 11)
                )
        }

        build_gene_barplots <- function(df) {
            if (is.null(df) || nrow(df) == 0) {
                return(list())
            }
            split(df, df$clinical_target) %>%
                purrr::imap(function(target_df, target_name) {
                    scaling <- add_barplot_scaling(target_df)
                    plot_df <- target_df %>%
                        mutate(
                            label = significance_annotation(p_value),
                            gene = reorder(gene, corr, na.rm = TRUE),
                            text_hjust = ifelse(corr >= 0, -0.3, 1.3)
                        )
                    ggplot(plot_df, aes(x = gene, y = corr, fill = corr)) +
                        geom_col() +
                        coord_flip() +
                        theme_bw() +
                        geom_text(aes(label = label, hjust = text_hjust), color = "black") +
                        scale_fill_gradientn(
                            colors = rev(rd_bu_colors),
                            limits = c(-scaling$max_abs, scaling$max_abs),
                            breaks = c(-scaling$max_abs, -scaling$mid, 0, scaling$mid, scaling$max_abs),
                            labels = sprintf("%.2f", c(-scaling$max_abs, -scaling$mid, 0, scaling$mid, scaling$max_abs)),
                            na.value = "grey85"
                        ) +
                        scale_y_continuous(limits = c(-1, 1)) +
                        labs(
                            title = sprintf("Genes vs %s", target_name),
                            x = "Gene",
                            y = "Correlation"
                        ) +
                        theme(
                            plot.title = element_text(hjust = 0.5, size = 14),
                            axis.text.y = element_text(size = 11),
                            axis.text.x = element_text(size = 11)
                        )
                })
        }

        meta_ready <- metadata %>%
            filter(.data[[sample_column]] %in% colnames(expression_matrix)) %>%
            distinct(.data[[sample_column]], .keep_all = TRUE)

        sample_order <- colnames(expression_matrix)
        meta_ready <- meta_ready %>%
            mutate(.order = match(.data[[sample_column]], sample_order)) %>%
            filter(!is.na(.order)) %>%
            arrange(.order) %>%
            select(-.order)

        if (nrow(meta_ready) == 0) {
            warning("No overlapping metadata rows available for clinical correlations after filtering.")
            return(NULL)
        }

        expression_aligned <- expression_matrix[, meta_ready[[sample_column]], drop = FALSE]
        signature_aligned <- signature_values[meta_ready[[sample_column]]]

        gene_rows <- list()
        signature_rows <- list()
        plot_list <- list()
        signature_axis_title <- sprintf("%s Score", signature_name)

        for (clinical_col in clinical_columns) {
            if (!clinical_col %in% colnames(meta_ready)) {
                warning(sprintf("Clinical column '%s' not found after filtering; skipping.", clinical_col))
                next
            }
            column_values <- meta_ready[[clinical_col]]
            value_type <- if (is.numeric(column_values) || is.integer(column_values) || is.logical(column_values)) {
                "numeric"
            } else {
                "categorical"
            }

            if (value_type == "numeric") {
                numeric_vec <- as.numeric(column_values)
                ok <- which(is.finite(numeric_vec) & is.finite(signature_aligned))
                if (length(ok) < 3) {
                    warning(sprintf("Clinical column '%s' has fewer than 3 overlapping samples; skipping.", clinical_col))
                    next
                }
                if (use_signature) {
                    sig_row <- correlate_signature_with_vector(
                        signature_aligned[ok],
                        numeric_vec[ok],
                        clinical_col,
                        "numeric"
                    )
                    if (!is.null(sig_row)) {
                        signature_rows[[clinical_col]] <- sig_row
                    }

                    x_range <- range(numeric_vec[ok], na.rm = TRUE)
                    y_range <- range(signature_aligned[ok], na.rm = TRUE)
                    dx <- diff(x_range)
                    dy <- diff(y_range)
                    if (!is.finite(dx) || dx == 0) {
                        dx <- max(abs(x_range[1]), 1)
                    }
                    if (!is.finite(dy) || dy == 0) {
                        dy <- max(abs(y_range[2]), 1)
                    }
                    x_label <- x_range[1] + 0.05 * dx
                    y_label <- y_range[2] - 0.05 * dy
                    label_text <- if (!is.null(sig_row)) {
                        sprintf("r = %.2f\np = %.2g", sig_row$corr, sig_row$p_value)
                    } else {
                        "r = NA\np = NA"
                    }

                    numeric_gene_corr <- correlate_rows_with_vector(
                        expression_aligned[, ok, drop = FALSE],
                        numeric_vec[ok],
                        clinical_col,
                        "numeric"
                    )
                    gene_rows[[clinical_col]] <- numeric_gene_corr
                    if (!is.null(numeric_gene_corr) && nrow(numeric_gene_corr) > 0) {
                        plot_list[[paste0("scatter_genes_vs_", clinical_col)]] <- build_gene_numeric_scatter(
                            expression_aligned[, ok, drop = FALSE],
                            numeric_vec[ok],
                            clinical_col,
                            numeric_gene_corr
                        )
                    }

                    plot_list[[paste0("scatter_signature_vs_", clinical_col)]] <- ggplot(
                        data.frame(
                            clinical_value = numeric_vec[ok],
                            signature = signature_aligned[ok]
                        ),
                        aes(x = clinical_value, y = signature)
                    ) +
                        geom_point(alpha = 0.7, color = "#2c7fb8") +
                        geom_smooth(method = "lm", se = FALSE, color = "#f03b20") +
                        annotate(
                            "text",
                            x = x_label,
                            y = y_label,
                            hjust = 0,
                            vjust = 1,
                            label = label_text,
                            size = 4,
                            color = "#333333"
                        ) +
                        theme_bw() +
                        labs(
                            title = sprintf("Signature vs %s", clinical_col),
                            x = clinical_col,
                            y = signature_axis_title
                        )
                }
            } else {
                factor_vec <- as.factor(column_values)
                ok <- which(!is.na(factor_vec) & is.finite(signature_aligned))
                if (length(ok) < 3) {
                    warning(sprintf("Clinical column '%s' lacks sufficient overlapping samples after filtering; skipping.", clinical_col))
                    next
                }
                factor_sub <- droplevels(factor_vec[ok])
                if (nlevels(factor_sub) < 2) {
                    warning(sprintf("Clinical column '%s' requires at least two levels after filtering; skipping.", clinical_col))
                    next
                }
                level_colors <- rep_len(clinical_color_palette, nlevels(factor_sub))
                names(level_colors) <- levels(factor_sub)
                level_stats <- vector("list", length(levels(factor_sub)))
                names(level_stats) <- levels(factor_sub)
                for (lvl in levels(factor_sub)) {
                    indicator <- as.numeric(factor_sub == lvl)
                    if (length(unique(indicator)) < 2) {
                        next
                    }
                    target_label <- sprintf("%s==%s", clinical_col, lvl)
                    if (use_genes) {
                        gene_rows[[paste0(clinical_col, "_", lvl)]] <- correlate_rows_with_vector(
                            expression_aligned[, ok, drop = FALSE],
                            indicator,
                            target_label,
                            "categorical"
                        )
                    }
                    if (use_signature) {
                        sig_row <- correlate_signature_with_vector(signature_aligned[ok], indicator, target_label, "categorical")
                        if (!is.null(sig_row)) {
                            signature_rows[[paste0(clinical_col, "_", lvl)]] <- sig_row
                            level_stats[[lvl]] <- sig_row
                        }
                    }
                }
                if (use_signature) {
                    box_df <- data.frame(
                        group = factor_sub,
                        signature = signature_aligned[ok]
                    )
                    global_range <- range(box_df$signature, na.rm = TRUE)
                    if (!all(is.finite(global_range)) || diff(global_range) == 0) {
                        global_range <- c(min(box_df$signature, na.rm = TRUE) - 0.5, max(box_df$signature, na.rm = TRUE) + 0.5)
                    }
                    global_offset <- 0.05 * diff(global_range)
                    annotation_df <- NULL
                    if (any(!vapply(level_stats, is.null, logical(1)))) {
                        annotation_df <- purrr::imap_dfr(level_stats, function(stat, lvl) {
                            if (is.null(stat)) {
                                return(NULL)
                            }
                            values <- box_df$signature[box_df$group == lvl]
                            y_val <- suppressWarnings(max(values, na.rm = TRUE))
                            if (!is.finite(y_val)) {
                                y_val <- global_range[2]
                            }
                            data.frame(
                                group = factor(lvl, levels = levels(factor_sub)),
                                y = y_val + global_offset,
                                label = sprintf("r = %.2f\np = %.2g", stat$corr, stat$p_value)
                            )
                        })
                    }
                    p <- ggplot(box_df, aes(x = group, y = signature, fill = group)) +
                        geom_boxplot(outlier.alpha = 0.6) +
                        theme_bw() +
                        scale_fill_manual(values = level_colors, guide = "none") +
                        scale_y_continuous(expand = expansion(mult = c(0.02, 0.18))) +
                        labs(
                            title = sprintf("Signature vs %s", clinical_col),
                            x = clinical_col,
                            y = signature_axis_title
                        )
                    if (!is.null(annotation_df) && nrow(annotation_df) > 0) {
                        p <- p + geom_text(
                            data = annotation_df,
                            inherit.aes = FALSE,
                            aes(x = group, y = y, label = label),
                            size = 3.5,
                            color = "#333333",
                            vjust = 0,
                            lineheight = 1.05
                        )
                    }
                    plot_list[[paste0("box_", clinical_col)]] <- p
                }
            }
        }

        gene_df <- if (length(gene_rows) > 0) dplyr::bind_rows(gene_rows) else NULL
        signature_df <- if (length(signature_rows) > 0) dplyr::bind_rows(signature_rows) else NULL
        if (!is.null(signature_df) && nrow(signature_df) > 0) {
            signature_df$p_adj <- stats::p.adjust(signature_df$p_value, method = "BH")
        }

        if (is.null(gene_df) && is.null(signature_df) && length(plot_list) == 0) {
            return(NULL)
        }

        signature_barplot <- build_signature_barplot(signature_df)
        if (!is.null(signature_barplot)) {
            plot_list[["bar_signature_vs_clinical"]] <- signature_barplot
        }
        gene_barplots <- build_gene_barplots(gene_df)
        if (length(gene_barplots) > 0) {
            for (nm in names(gene_barplots)) {
                plot_list[[paste0("bar_genes_vs_", nm)]] <- gene_barplots[[nm]]
            }
        }

        list(
            gene_correlations = gene_df,
            signature_correlations = signature_df,
            plots = plot_list
        )
    }

    all_label <- "all"
    if (length(rename_categories) > 0) {
        if (length(rename_categories) == length(categories)) {
            category_labels <- rename_categories
        } else {
            rename_lookup <- rename_categories
            names(rename_lookup) <- categories_original
            category_labels <- rename_lookup[categories]
            if (include_all_category) {
                all_candidate <- rename_lookup[names(rename_lookup) == "all"]
                if (length(all_candidate) > 0 && !is.na(all_candidate[1]) && nzchar(all_candidate[1])) {
                    all_label <- all_candidate[1]
                }
            }
        }
    } else {
        category_labels <- categories
    }
    names(category_labels) <- categories

    gene_tables <- list()
    bar_plots <- list()
    adjusted_bar_plots <- list()
    samples_by_category <- list()
    scatter_records <- list()
    adjusted_scatter_plots <- list()

    for (cat in categories) {
        label <- category_labels[[cat]]
        cat_meta <- meta_filtered %>% filter(.data[[category_column]] == cat)
        current_samples <- intersect(cat_meta[[sample_column]], colnames(gene_expression))
        samples_by_category[[label]] <- length(current_samples)
        if (length(current_samples) == 0) {
            warning(sprintf("Category '%s' has no matching samples after filtering and will be skipped.", cat))
            next
        }
        expr_subset <- gene_expression[, current_samples, drop = FALSE]
        sig_subset <- signature_vector[current_samples]
        cat_result <- calculate_correlation(expr_subset, sig_subset, label, cat_meta)
        gene_tables[[cat]] <- cat_result$table
        bar_plots[[label]] <- cat_result$plot
        scatter_records[[label]] <- cat_result$scatter
        if (!is.null(cat_result$adjusted_plot)) {
            adjusted_bar_plots[[label]] <- cat_result$adjusted_plot
        }
        if (!is.null(cat_result$adjusted_scatter)) {
            adjusted_scatter_plots[[label]] <- cat_result$adjusted_scatter
        }
    }

    gene_tables <- gene_tables[!vapply(gene_tables, is.null, logical(1))]
    if (length(gene_tables) == 0) {
        stop("No correlation results could be generated for the requested categories.")
    }

    if (include_all_category) {
        all_meta <- meta_filtered %>% filter(.data[[sample_column]] %in% colnames(gene_expression))
        all_result <- calculate_correlation(gene_expression, signature_vector, all_label, all_meta)
        gene_tables[[all_label]] <- all_result$table
        bar_plots[[all_label]] <- all_result$plot
        scatter_records[[all_label]] <- all_result$scatter
        if (!is.null(all_result$adjusted_plot)) {
            adjusted_bar_plots[[all_label]] <- all_result$adjusted_plot
        }
        if (!is.null(all_result$adjusted_scatter)) {
            adjusted_scatter_plots[[all_label]] <- all_result$adjusted_scatter
        }
        samples_by_category[[all_label]] <- ncol(gene_expression)
    }

    correlation_vectors <- lapply(names(gene_tables), function(name) {
        tbl <- gene_tables[[name]]
        corr_col <- grep("_corr$", colnames(tbl), value = TRUE)[1]
        stats::setNames(tbl[[corr_col]], tbl$gene)
    })
    names(correlation_vectors) <- names(gene_tables)
    all_genes <- unique(unlist(lapply(correlation_vectors, names)))
    correlation_matrix <- do.call(cbind, lapply(correlation_vectors, function(vec) vec[all_genes]))
    rownames(correlation_matrix) <- all_genes

    heatmap_object <- NULL
    if (!is.null(correlation_matrix) && ncol(correlation_matrix) > 0) {
        display_names <- names(correlation_vectors)
        display_names <- ifelse(display_names %in% names(category_labels), category_labels[display_names], display_names)
        colnames(correlation_matrix) <- display_names

        heatmap_title_text <- sprintf("Gene correlations to %s", full_signature_title)
        heatmap_title <- stringr::str_wrap(heatmap_title_text, width = 40)

        max_abs_corr <- max(abs(correlation_matrix), na.rm = TRUE)
        if (!is.finite(max_abs_corr) || max_abs_corr == 0) {
            max_abs_corr <- 1
        }
        rounding_step <- max(0.1, signif(max_abs_corr / 5, 1))
        max_abs_corr <- ceiling(max_abs_corr / rounding_step) * rounding_step
        mid_corr <- max_abs_corr / 2
        color_breaks <- c(-max_abs_corr, -mid_corr, 0, mid_corr, max_abs_corr)
        legend_breaks <- color_breaks
        max_label <- formatC(max_abs_corr, format = "f", digits = 2)
        mid_label <- formatC(mid_corr, format = "f", digits = 2)
        legend_labels <- c(
            paste0("-", max_label),
            paste0("-", mid_label),
            "0.00",
            mid_label,
            max_label
        )
        col_fun <- circlize::colorRamp2(color_breaks, c("darkblue", "lightblue", "white", "pink", "darkred"))
        heatmap_object <- ComplexHeatmap::Heatmap(
            correlation_matrix,
            name = "Correlation",
            column_title = heatmap_title,
            col = col_fun,
            show_row_dend = show_row_dendrogram,
            width = grid::unit(rep(heatmap_width, ncol(correlation_matrix)), "cm"),
            row_names_side = "left",
            row_names_max_width = grid::unit(6, "cm"),
            heatmap_legend_param = list(
                title = "Correlation",
                at = legend_breaks,
                labels = legend_labels
            )
        )
        if (isTRUE(add_text_to_heatmap)) {
            heatmap_object@matrix_param$cell_fun <- function(j, i, x, y, width, height, fill) {
                grid::grid.text(sprintf("%.1f", correlation_matrix[i, j]), x, y, gp = grid::gpar(fontsize = 10))
            }
        }
        # print(heatmap_object)
    }

    adjusted_heatmap_object <- NULL
    if (isTRUE(run_covariate_adjusted) && isTRUE(plot_adjusted_results)) {
        adjusted_vectors <- lapply(names(gene_tables), function(name) {
            tbl <- gene_tables[[name]]
            adjusted_col <- grep("_adjusted_partial_corr$", colnames(tbl), value = TRUE)[1]
            if (is.na(adjusted_col) || !length(adjusted_col)) {
                return(NULL)
            }
            stats::setNames(tbl[[adjusted_col]], tbl$gene)
        })
        names(adjusted_vectors) <- names(gene_tables)
        adjusted_vectors <- adjusted_vectors[!vapply(adjusted_vectors, is.null, logical(1))]
        if (length(adjusted_vectors) > 0) {
            adjusted_genes <- unique(unlist(lapply(adjusted_vectors, names)))
            adjusted_matrix <- do.call(cbind, lapply(adjusted_vectors, function(vec) vec[adjusted_genes]))
            rownames(adjusted_matrix) <- adjusted_genes
            adjusted_display_names <- names(adjusted_vectors)
            adjusted_display_names <- ifelse(
                adjusted_display_names %in% names(category_labels),
                category_labels[adjusted_display_names],
                adjusted_display_names
            )
            colnames(adjusted_matrix) <- adjusted_display_names

            max_abs_adjusted <- max(abs(adjusted_matrix), na.rm = TRUE)
            if (!is.finite(max_abs_adjusted) || max_abs_adjusted == 0) {
                max_abs_adjusted <- 1
            }
            rounding_step <- max(0.1, signif(max_abs_adjusted / 5, 1))
            max_abs_adjusted <- ceiling(max_abs_adjusted / rounding_step) * rounding_step
            mid_adjusted <- max_abs_adjusted / 2
            color_breaks <- c(-max_abs_adjusted, -mid_adjusted, 0, mid_adjusted, max_abs_adjusted)
            adjusted_col_fun <- circlize::colorRamp2(color_breaks, c("darkblue", "lightblue", "white", "pink", "darkred"))
            adjusted_heatmap_object <- ComplexHeatmap::Heatmap(
                adjusted_matrix,
                name = "Partial r",
                column_title = stringr::str_wrap(sprintf("Adjusted partial correlations to %s", full_signature_title), width = 40),
                col = adjusted_col_fun,
                show_row_dend = show_row_dendrogram,
                width = grid::unit(rep(heatmap_width, ncol(adjusted_matrix)), "cm"),
                row_names_side = "left",
                row_names_max_width = grid::unit(6, "cm"),
                heatmap_legend_param = list(
                    title = "Partial r",
                    at = color_breaks,
                    labels = formatC(color_breaks, format = "f", digits = 2)
                )
            )
            if (isTRUE(add_text_to_heatmap)) {
                adjusted_heatmap_object@matrix_param$cell_fun <- function(j, i, x, y, width, height, fill) {
                    grid::grid.text(sprintf("%.1f", adjusted_matrix[i, j]), x, y, gp = grid::gpar(fontsize = 10))
                }
            }
        }
    }

    merged_df <- Reduce(function(acc, tbl) dplyr::full_join(acc, tbl, by = "gene"), gene_tables)

    scatter_plots <- lapply(names(scatter_records), function(name) {
        scatter_df <- scatter_records[[name]]
        if (is.null(scatter_df) || nrow(scatter_df) == 0) {
            return(NULL)
        }
        ggplot(scatter_df, aes(x = signature, y = expression)) +
            geom_point(alpha = 0.6, size = 1.5, color = "#336699") +
            geom_smooth(method = "lm", se = FALSE, color = "#FF8C00") +
            facet_wrap(~gene_label, scales = "free") +
            theme_bw() +
            labs(
                title = sprintf("%s vs Gene Expression in %s", full_signature_title, name),
                x = sprintf("%s Score", full_signature_title),
                y = "Gene Expression"
            )
    })
    names(scatter_plots) <- names(scatter_records)

    clinical_results <- compute_clinical_correlations(
        clinical_columns = clinical_columns,
        metadata = meta_filtered,
        sample_column = sample_column,
        expression_matrix = gene_expression,
        signature_values = signature_vector,
        use_signature = clinical_use_signature,
        use_genes = clinical_use_genes
    )

    run_parameters <- list(
        template_id = "ri.vector.main.template.363cef88-16c4-433b-a709-58aa605f0958",
        version = 14,
        signature_name = signature_name,
        signature_title = full_signature_title,
        genes_requested = length(genes_requested_original),
        genes_used = length(genes_present),
        genes_missing = setdiff(genes_requested_new, genes_present),
        signature_genes_requested = length(signature_requested_original),
        signature_genes_used = length(signature_present),
        signature_genes_missing = setdiff(signature_requested_new, signature_present),
        signature_genes_display = signature_used_display,
        categories_requested = categories_original,
        include_all_category = include_all_category,
        samples_total = length(samples_to_include),
        samples_by_category = samples_by_category,
        sum_duplicates = sum_duplicates,
        heatmap_width = heatmap_width,
        margin_adjust = margin_adjust,
        show_row_dendrogram = show_row_dendrogram,
        add_text_to_heatmap = add_text_to_heatmap,
        fdr_correction = "BH",
        clinical_columns_requested = clinical_columns,
        clinical_use_signature = clinical_use_signature,
        clinical_use_genes = clinical_use_genes,
        run_covariate_adjusted = run_covariate_adjusted,
        covariate_columns_requested = covariate_columns,
        minimum_adjusted_samples = minimum_adjusted_samples,
        plot_adjusted_results = plot_adjusted_results
    )

    plots <- list(
        barplots = bar_plots,
        heatmap = heatmap_object,
        scatter = scatter_plots,
        adjusted_barplots = adjusted_bar_plots,
        adjusted_heatmap = adjusted_heatmap_object,
        adjusted_scatter = adjusted_scatter_plots,
        clinical = if (!is.null(clinical_results)) clinical_results$plots else NULL
    )

    list(
        pathways = merged_df,
        plots = plots,
        run_parameters = run_parameters,
        clinical_results = clinical_results
    )
}
