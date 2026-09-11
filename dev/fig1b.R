# Sekil 1B - her kohortta imza ve TNM C-index'i
# Girdi: results_coad_v10.RData, results_paad_v10.RData, results_luad_v10.RData
# Cikti: fig1b.png (300 dpi) ve fig1b.pdf

library(ggplot2)

for (f in c("results_coad_v10.RData", "results_paad_v10.RData", "results_luad_v10.RData")) {
  if (!file.exists(f)) stop("Bulunamadi: ", f)
  load(f)
}

hepsi <- rbind(results_coad_v10, results_paad_v10, results_luad_v10)

tnm <- do.call(rbind, lapply(split(hepsi, hepsi$Cohort), function(d) {
  if (any(d$Imza == "TNM_Staging")) {
    r <- d[d$Imza == "TNM_Staging", ][1, ]
    data.frame(Kanser = r$Kanser, Cohort = r$Cohort, Imza = "TNM staging",
               C_index = r$C_index, stringsAsFactors = FALSE)
  } else {
    v <- d$TNM_C[!is.na(d$TNM_C)]
    if (!length(v)) return(NULL)
    data.frame(Kanser = d$Kanser[1], Cohort = d$Cohort[1], Imza = "TNM staging",
               C_index = v[1], stringsAsFactors = FALSE)
  }
}))

imza <- hepsi[hepsi$Imza != "TNM_Staging", c("Kanser", "Cohort", "Imza", "C_index")]
imza$Imza <- gsub("_", " ", imza$Imza)

df <- rbind(tnm, imza)
df$Kanser <- factor(df$Kanser, levels = c("COAD", "LUAD", "PAAD"))
siralama <- unique(df$Imza[order(df$Imza != "TNM staging", df$Kanser, df$Imza)])
df$Imza <- factor(df$Imza, levels = siralama)
df$Tur <- ifelse(grepl("^TCGA", df$Cohort), "TCGA (discovery)", "GEO (independent)")
df$Tur <- factor(df$Tur, levels = c("TCGA (discovery)", "GEO (independent)"))

p <- ggplot(df, aes(x = Imza, y = C_index, shape = Tur, colour = Imza == "TNM staging")) +
  geom_hline(yintercept = 0.5, linetype = "dashed", colour = "grey55", linewidth = 0.4) +
  geom_point(size = 3.2, stroke = 0.9, fill = "white",
             position = position_dodge(width = 0.45)) +
  facet_wrap(~ Kanser, scales = "free_x", nrow = 1) +
  scale_shape_manual(values = c("TCGA (discovery)" = 16, "GEO (independent)" = 17)) +
  scale_colour_manual(values = c("FALSE" = "grey25", "TRUE" = "#B2182B"), guide = "none") +
  scale_y_continuous(limits = c(0.48, 0.78), breaks = seq(0.50, 0.75, 0.05)) +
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
