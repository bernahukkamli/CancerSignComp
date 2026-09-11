# GSE68465 inceleme - yukleyiciyi yazmadan once alan adlarini gormek icin
library(GEOquery)
options(timeout = 600)

g68465 <- getGEO("GSE68465", GSEMatrix = TRUE)[[1]]
pd_l <- pData(g68465)

cat("n =", nrow(pd_l), "  platform:", annotation(g68465), "\n\n")

ch <- grep("characteristics_ch1", colnames(pd_l), value = TRUE)
for (k in ch) {
  u <- unique(as.character(pd_l[[k]]))
  cat("### ", k, "  (", length(u), " benzersiz)\n", sep = "")
  print(head(u, 8))
  cat("\n")
}

cat("--- ilgili olabilecek diger sutunlar ---\n")
print(grep("stage|surv|status|month|death|vital|title",
           colnames(pd_l), ignore.case = TRUE, value = TRUE))
