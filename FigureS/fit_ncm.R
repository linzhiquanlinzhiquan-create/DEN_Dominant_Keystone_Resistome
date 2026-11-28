#!/usr/bin/env Rscript

# Fit the Sloan neutral community model for Fig. S3.
# Run from FigureS/FigS3, using a feature-by-sample abundance CSV.
# Rscript 01_fit_ncm.R NCM_Bacteria.csv bacteria_ncm
# Rscript 01_fit_ncm.R CARD_AROshortName_RPKM.csv arg_ncm

args <- commandArgs(trailingOnly = TRUE)
input_file <- if (length(args) >= 1L) args[[1L]] else "NCM_Bacteria.csv"
output_dir <- if (length(args) >= 2L) args[[2L]] else "."
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

spp <- t(read.csv(input_file, row.names = 1, stringsAsFactors = FALSE))
N <- mean(apply(spp, 1L, sum))
p_mean <- apply(spp, 2L, mean)
p <- p_mean[p_mean != 0] / N
freq <- apply(1 * (spp > 0), 2L, mean)
freq <- freq[freq != 0]

observed <- merge(p, freq, by = 0)
observed <- observed[order(observed[[2L]]), ]
observed <- observed[!apply(observed, 1L, function(row) any(row == 0)), ]
p <- setNames(observed[[2L]], observed[[1L]])
freq <- setNames(observed[[3L]], observed[[1L]])

d <- 1 / N
fit <- minpack.lm::nlsLM(
  freq ~ pbeta(d, N * m * p, N * m * (1 - p), lower.tail = FALSE),
  start = list(m = 0.1)
)
m <- as.numeric(coef(fit)["m"])
m_ci <- as.numeric(confint(fit, parm = "m", level = 0.95))
freq_pred <- pbeta(d, N * m * p, N * m * (1 - p), lower.tail = FALSE)
pred_ci <- Hmisc::binconf(freq_pred * nrow(spp), nrow(spp), alpha = 0.05,
                          method = "wilson", return.df = TRUE)

taxa <- data.frame(Taxon = names(p), p = p, freq = freq, freq.pred = freq_pred,
                   Lower = pred_ci[, 2L], Upper = pred_ci[, 3L])
taxa$Category <- "Within"
taxa$Category[taxa$freq > taxa$Upper] <- "Above"
taxa$Category[taxa$freq < taxa$Lower] <- "Below"

category_levels <- c("Above", "Within", "Below")
counts <- table(factor(taxa$Category, levels = category_levels))
categories <- data.frame(Category = names(counts), Count = as.numeric(counts))
categories$Proportion <- categories$Count / sum(categories$Count)
categories$Percent <- 100 * categories$Proportion

model <- data.frame(
  Number_of_samples = nrow(spp), Number_of_taxa = nrow(taxa), N = N,
  m = m, m_95CI_lower = m_ci[1L], m_95CI_upper = m_ci[2L],
  Nm = N * m, Nm_95CI_lower = N * m_ci[1L], Nm_95CI_upper = N * m_ci[2L],
  R_squared = 1 - sum((freq - freq_pred)^2) / sum((freq - mean(freq))^2),
  RMSE = sqrt(mean((freq - freq_pred)^2))
)

write.csv(model, file.path(output_dir, "NCM_model_statistics.csv"), row.names = FALSE)
write.csv(categories, file.path(output_dir, "NCM_neutral_category_summary.csv"), row.names = FALSE)
write.csv(taxa, file.path(output_dir, "NCM_taxon_level_classification.csv"), row.names = FALSE)
