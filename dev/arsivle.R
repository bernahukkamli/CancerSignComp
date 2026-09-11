# dev/ temizligi - guncel olmayan betikleri dev/archive/ altina tasir
# Hicbir sey silinmez. Once plan basilir; tasimak icin TASI <- TRUE ile calistirin.
#
#   source("dev/arsivle.R")          -> sadece plani gosterir
#   TASI <- TRUE; source("dev/arsivle.R")  -> tasir

# Guncel uretim hattinda kalanlar
KAL <- c(
  # COAD
  "load_tcga_coad.R", "load_GSE17536.R", "run_coad.R",
  # PAAD
  "load_tcga_paad.R", "load_GSE62452.R", "run_paad.R",
  # LUAD
  "load_tcga_luad.R", "load_GSE72094.R", "run_luad.R",
  # cikti
  "fig1b.R", "supplementary.R",
  # dis kohort secimini belgeleyen tarama (yontem seffafligi)
  "tara_luad_geo.R",
  # yardimci
  "kaydet.R", "arsivle.R"
)

hepsi <- list.files("dev", pattern = "\\.R$", ignore.case = TRUE)
tasinacak <- setdiff(hepsi, KAL)

cat("KALACAK (", length(intersect(hepsi, KAL)), "):\n", sep = "")
for (f in sort(intersect(hepsi, KAL))) cat("  ", f, "\n")

cat("\nTASINACAK dev/archive/ (", length(tasinacak), "):\n", sep = "")
for (f in sort(tasinacak)) cat("  ", f, "\n")

eksik <- setdiff(KAL, hepsi)
if (length(eksik)) {
  cat("\nUYARI - kalmasi gereken ama bulunamayan dosyalar:\n")
  for (f in eksik) cat("  ", f, "\n")
}

if (!exists("TASI") || !isTRUE(TASI)) {
  cat("\n--- Plan bu. Tasimak icin: TASI <- TRUE; source(\"dev/arsivle.R\") ---\n")
} else {
  dir.create("dev/archive", showWarnings = FALSE)
  ok <- file.rename(file.path("dev", tasinacak),
                    file.path("dev/archive", tasinacak))
  cat("\nTasinan:", sum(ok), "/", length(tasinacak), "\n")
  if (any(!ok)) { cat("Tasinamayan:\n"); for (f in tasinacak[!ok]) cat("  ", f, "\n") }

  writeLines(c(
    "Bu klasor onceki turlarin betiklerini icerir.",
    "Guncel uretim hatti dev/ altindadir:",
    "  source('dev/load_tcga_coad.R'); source('dev/load_GSE17536.R'); source('dev/run_coad.R')",
    "  source('dev/load_tcga_paad.R'); source('dev/load_GSE62452.R'); source('dev/run_paad.R')",
    "  source('dev/load_tcga_luad.R'); source('dev/load_GSE72094.R'); source('dev/run_luad.R')",
    "  source('dev/fig1b.R'); source('dev/supplementary.R')"
  ), "dev/archive/README.txt")

  rm(TASI)
  cat("\ndev/ kalan dosyalar:\n"); print(list.files("dev", pattern = "\\.R$"))
}
