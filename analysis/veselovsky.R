# NMDS (vegan) das 48 bibliotecas de Veselovsky et al. 2025, com os mesmos parâmetros que as nossas (Bray sobre proporções, k = 2).
# Entrada: results/python/tables/V7_contagens_ves.tsv (género x biblioteca, já com o filtro >= 2 leituras) e V0_amostras.tsv.
suppressMessages({library(vegan); library(jsonlite)})
TAB <- file.path("results", "python", "tables")
a <- read.delim(file.path(TAB, "V7_contagens_ves.tsv"), check.names = FALSE, row.names = 1)
am <- read.delim(file.path(TAB, "V0_amostras.tsv"), check.names = FALSE)
rownames(am) <- am$alias
m <- t(as.matrix(a))
set.seed(2026)
nm <- metaMDS(vegdist(decostand(m, "total"), "bray"), k = 2, trymax = 100, trace = 0, halfchange = FALSE)
xy <- as.data.frame(scores(nm, display = "sites"))
out <- cbind(alias = rownames(xy), xy, am[rownames(xy), c("solo", "variante", "profundidade", "replica", "unidade")])
write.table(out, file.path(TAB, "V8_nmds_ves.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
write_json(list(stress = nm$stress), file.path(TAB, "V8_nmds_ves.json"), auto_unbox = TRUE, digits = 8)
cat("NMDS Veselovsky, stress (vegan):", round(nm$stress, 3), "\n")
