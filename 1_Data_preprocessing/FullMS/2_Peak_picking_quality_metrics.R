#Check Chromatographic peak summaries

####0) Data loading ####

#Environment:
library(here)
library(dplyr)
library(xcms)
base_path <- here()
input_path  <- file.path(base_path, "1_Input_files")
output_path <- file.path(base_path, "2_Output_files")
#dir.create(output_path, recursive = TRUE, showWarnings = FALSE)
#dir.create(input_path, recursive = TRUE, showWarnings = FALSE)

#Load the environment of the study
load(file.path(input_path, "myEnvironment5_gap_filling_positive1.RData"))
mse1
hasFilledChromPeaks(mse1)

if (.Platform$OS.type == "unix") {
  register(MulticoreParam(2))
} else {
  register(SnowParam(7))
} 


####1) Quality metrics ####


beta_metrics <- chromPeakSummary(mse1, BetaDistributionParam(),  chunkSize = 7L)
head(beta_metrics)
summary(beta_metrics)


save.image(
  "D:/Maïa/R1Q15/2_Output/Peak_metrics.RData"
  )

####2) Error messages ####

#Check why error message:
head(warnings(), 20)
tail(warnings(),20)


nrow(beta_metrics)
colSums(!is.na(beta_metrics))
colSums(is.na(beta_metrics))

table(
  is.na(beta_metrics[, "beta_cor"]),
  is.na(beta_metrics[, "beta_snr"])
)


summary(beta_metrics[!is.na(beta_metrics[, "beta_cor"]), ])


####3) Evaluate betacor ####

beta_cor_class <- cut(
  beta_metrics[, "beta_cor"],
  breaks = c(-Inf, 0, 0.5, 0.8, Inf),
  labels = c("< 0", "0–0.5", "0.5–0.8", ">= 0.8")
)
table(beta_cor_class, useNA = "ifany")
round(prop.table(table(beta_cor_class)) * 100, 1)

beta_cor <- beta_metrics[, "beta_cor"]

round(mean(beta_cor >= 0.5, na.rm = TRUE) * 100, 1)
round(mean(beta_cor >= 0.8, na.rm = TRUE) * 100, 1)
sum(beta_cor >= 0.5, na.rm = TRUE)
sum(beta_cor >= 0.8, na.rm = TRUE)

####4) Evaluate betasnr ####
beta_snr_class <- cut(
  beta_metrics[, "beta_snr"],
  breaks = c(-Inf, 5, 10, Inf),
  labels = c("< 5", "5–10", ">= 10")
)

table(beta_snr_class, useNA = "ifany")

round(prop.table(table(beta_snr_class)) * 100, 1)
beta_snr <- beta_metrics[, "beta_snr"]

round(mean(beta_snr >= 5, na.rm = TRUE) * 100, 1)
round(mean(beta_snr >= 8, na.rm = TRUE) * 100, 1)
sum(beta_snr >= 5, na.rm = TRUE)
sum(beta_snr >= 8, na.rm = TRUE)

####5) Plot the density kernel ####
library(ggplot2)
install.packages("patchwork")
library(patchwork)

metrics_df <- data.frame(
  beta_cor = beta_metrics[, "beta_cor"],
  beta_snr = beta_metrics[, "beta_snr"]
)

#Distribution bcor
p_cor <- ggplot(
  metrics_df[!is.na(metrics_df$beta_cor), ],
  aes(x = beta_cor)
) +
  geom_density(fill = "#579ad1",
               colour = "#579ad1",
               alpha = 0.4,
               linewidth = 0.2) +
  labs(
    x = expression(beta[cor]),
    y = "Density",
    title = "A. Peak shape correlation"
  ) +
  theme_classic(base_size = 14)

#Distribution beta_snr
p_snr <- ggplot(
  metrics_df[!is.na(metrics_df$beta_snr), ],
  aes(x = beta_snr)
) +
  geom_density(fill = "#579ad1",
               colour = "#579ad1",
               alpha = 0.4,
               linewidth = 0.2) +
  labs(
    x = expression(beta[snr]),
    y = "Density",
    title = "B. Signal-to-noise ratio"
  ) +
  theme_classic(base_size = 14) 

#Combine the two graphs
combined_plot <- p_cor | p_snr
combined_plot

pdf(file.path(output_path, 
              "Peak_quality_mretrics4.pdf"),
    width = 25 , 
    height = 10)
combined_plot
dev.off()

####6) Check chromatograms for which values = NA ####

na_idx <- which(is.na(beta_metrics[, "beta_cor"]))[1]
peak_id <- rownames(beta_metrics)[na_idx]
peak_id
peak <- chromPeaks(mse1)[peak_id, ]
peak

chrom <- chromatogram(
  mse1,
  mz = peak["mz"],
  rt = peak[c("rtmin", "rtmax")],
  aggregationFun = "max"
)

plot(chrom)
