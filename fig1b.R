# Sekil 1B - her kohortta imza ve TNM C-index'i (revizyon v0.3.0)
# Girdi: revizyon_R2_tablo.csv, revizyon_R2_evre.csv  (dev/revizyon_R2.R ciktilari)
# Cikti: fig1b.png (300 dpi) ve fig1b.pdf
# Not: C-index'ler sabit yonlu (max(C, 1-C) cevirmesi yok); TNM C-index'i
#      dort kategorili evreden, imza ile ayni hastalarda hesaplanmistir.

library(ggplot2)

for (f in c("revizyon_R2_tablo.csv", "revizyon_R2_evre.csv")) {
  if (!file.exists(f)) stop("Bulunamadi: ", f, " - once dev/revizyon_R2.R calistirin.")
}
tab  <- read.csv("revizyon_R2_tablo.csv", stringsAsFactors = FALSE)
evre <- read.csv("revizyon_R2_evre.csv",  stringsAsFactors = FALSE)

tnm  <- data.frame(Kanser = evre$Cancer, Cohort = evre$Cohort, Imza = "TNM staging",
                   C_index = evre$C_TNM_4cat, stringsAsFactors = FALSE)
imza <- data.frame(Kanser = tab$Cancer, Cohort = tab$Cohort,
                   Imza = gsub("_", " ", tab$Signature),
                   C_index = tab$C_sig, stringsAsFactors = FALSE)

df <- rbind(tnm, imza)
df$Kanser <- factor(df$Kanser, levels = c("COAD", "LUAD", "PAAD"))
siralama <- unique(df$Imza[order(df$Imza != "TNM staging", df$Kanser, df$Imza)])
df$Imza <- factor(df$Imza, levels = siralama)
df$Tur <- ifelse(grepl("^TCGA", df$Cohort), "TCGA (discovery)", "GEO (independent)")
df$Tur <- factor(df$Tur, levels = c("TCGA (discovery)", "GEO (independent)"))

alt <- floor(min(df$C_index, 0.48) * 50) / 50
ust <- ceiling(max(df$C_index, 0.76) * 50) / 50

p <- ggplot(df, aes(x = Imza, y = C_index, shape = Tur, colour = Imza == "TNM staging")) +
  geom_hline(yintercept = 0.5, linetype = "dashed", colour = "grey55", linewidth = 0.4) +
  geom_point(size = 3.2, stroke = 0.9, fill = "white",
             position = position_dodge(width = 0.45)) +
  facet_wrap(~ Kanser, scales = "free_x", nrow = 1) +
  scale_shape_manual(values = c("TCGA (discovery)" = 16, "GEO (independent)" = 17)) +
  scale_colour_manual(values = c("FALSE" = "grey25", "TRUE" = "#B2182B"), guide = "none") +
  scale_y_continuous(limits = c(alt, ust), breaks = seq(0.45, 0.80, 0.05)) +
  labs(x = NULL, y = "Harrell's C-index", shape = NULL) +
  theme_bw(base_size = 10) +
  theme(
    axis.text.x      = element_text(angle = 40, hjust = 1),
    legend.position  = "bottom",
    panel.grid.minor = element_blank(),
    strip.background = element_rect(fill = "grey92", colour = NA),
    strip.text       = element_text(face = "bold")
  )

ggsave("fig1b.png", p, width = 8.2, height = 3.6, dpi = 300)
ggsave("fig1b.pdf", p, width = 8.2, height = 3.6)
cat("fig1b.png ve fig1b.pdf yazildi.\n")
