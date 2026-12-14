# Sekil 1 - (A) is akisi semasi + (B) kohort basina C-index
# Girdi: dev/fig1b.R (B panelini ve `p` nesnesini uretir)
# Cikti: Figure_1.pdf ve Figure_1.png

library(ggplot2)
if (!requireNamespace("patchwork", quietly = TRUE)) {
  stop("patchwork gerekli: install.packages(\"patchwork\")")
}
library(patchwork)

# --- B paneli (p nesnesini kurar) ---
source("dev/fig1b.R")
p1b <- p

# --- A paneli: is akisi ---
adim <- data.frame(
  i     = 0:3,
  fn    = c("load_signature()", "score_signature()",
            "compare_to_staging()", "validate_external()"),
  alt1  = c("gene list or", "weighted_sum / weighted_mean",
            "paired delta-C (95% CI)", "independent GEO"),
  alt2  = c("Cox coefficients", "ssGSEA / GSVA",
            "stage vs stage + signature", "cohort validation"),
  sinif = c("CancerSignature", "ScoredSignature",
            "StagingComparison", "ValidationResult"),
  renk  = c("#2C6FAF", "#2E8B62", "#C8860D", "#C0357A"),
  dolgu = c("#E8F1F9", "#E7F4EC", "#FBF1DD", "#FAE7F0"),
  stringsAsFactors = FALSE
)
adim$xmin <- adim$i + 0.06
adim$xmax <- adim$i + 0.94
adim$xmid <- adim$i + 0.50

ok <- data.frame(x = adim$xmax[1:3], xend = adim$xmin[2:4], y = 0.5)

p1a <- ggplot() +
  geom_rect(data = adim,
            aes(xmin = xmin, xmax = xmax, ymin = 0, ymax = 1),
            fill = adim$dolgu, colour = adim$renk, linewidth = 0.6) +
  geom_segment(data = ok, aes(x = x, xend = xend, y = y, yend = y),
               arrow = arrow(length = unit(0.16, "cm"), type = "closed"),
               colour = "grey40", linewidth = 0.4) +
  geom_text(data = adim, aes(x = xmid, y = 0.74, label = fn),
            colour = adim$renk, fontface = "bold", size = 2.9) +
  geom_text(data = adim, aes(x = xmid, y = 0.44, label = alt1),
            size = 2.4, colour = "grey20") +
  geom_text(data = adim, aes(x = xmid, y = 0.26, label = alt2),
            size = 2.4, colour = "grey20") +
  geom_text(data = adim, aes(x = xmid, y = -0.20, label = sinif),
            size = 2.3, colour = "grey45") +
  coord_cartesian(xlim = c(-0.02, 4.02), ylim = c(-0.42, 1.12), clip = "off") +
  theme_void()

# --- birlestir ---
fig1 <- p1a / p1b +
  plot_layout(heights = c(1, 2.4)) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold", size = 12))

ggsave("Figure_1.pdf", fig1, width = 8.2, height = 5.4)
ggsave("Figure_1.png", fig1, width = 8.2, height = 5.4, dpi = 300)

cat("\nFigure_1.pdf ve Figure_1.png yazildi.\n")
