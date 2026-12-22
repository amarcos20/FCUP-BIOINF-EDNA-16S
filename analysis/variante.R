# Estatística ecológica com vegan para uma variante do upstream (Fase 2): NMDS (2D e 1D), Bray sobre contagens brutas e
# validação de python/edna.py contra o vegan. Os mesmos cálculos de analysis/stats.R, sobre
# results/variantes/<nome>/contagens_genero.tsv (filtro de referência: >= 2 leituras por género e biblioteca, sem "Unclassified").
suppressMessages({library(vegan); library(jsonlite)})
nome <- Sys.getenv("EDNA_VARIANTE", "aparada_1300_1600")
DIR <- file.path("results", "variantes", nome)
TAB <- file.path(DIR, "tables")
gravar <- function(x, f) write.table(x, file.path(TAB, f), sep = "\t", row.names = FALSE, quote = FALSE)

meta <- read.delim(file.path(TAB, "metadados.tsv"), check.names = FALSE)
rownames(meta) <- meta$Barcode
a <- read.delim(file.path(DIR, "contagens_genero.tsv"), check.names = FALSE, row.names = 1)
a <- a[!grepl("^Unclassified", rownames(a)), , drop = FALSE]
a[a < 2] <- 0
a <- a[rowSums(a) > 0, , drop = FALSE]
solo <- intersect(colnames(a), meta$Barcode[meta$Solo %in% c("Floresta", "Jardim")])
m <- t(as.matrix(a[, solo, drop = FALSE]))
MIN_RETIDAS <- as.integer(sub("^MIN_RETIDAS=", "", grep("^MIN_RETIDAS=", readLines("config/params.sh"), value = TRUE)))
stopifnot(length(MIN_RETIDAS) == 1, !is.na(MIN_RETIDAS))
m <- m[rowSums(m) >= MIN_RETIDAS, , drop = FALSE]        # o mesmo mínimo de leituras retidas da referência
m <- m[, colSums(m) > 0, drop = FALSE]

distancia <- function(m, metrica) switch(metrica,
  bray = vegdist(decostand(m, "total"), "bray"),
  jaccard = vegdist(m, "jaccard", binary = TRUE),
  hellinger = dist(decostand(m, "hellinger")),
  aitchison = dist(t(apply(log(m + 0.5), 1, function(x) x - mean(x)))))
pseudo_F <- function(d, g) {
  d2 <- as.matrix(d)^2; n <- length(g); sst <- sum(d2) / 2 / n
  ssw <- sum(sapply(unique(g), function(l) sum(d2[g == l, g == l]) / 2 / sum(g == l)))
  ((sst - ssw) / (length(unique(g)) - 1)) / (ssw / (n - length(unique(g))))
}

# NMDS 2D (bibliotecas de solo com MIN_RETIDAS leituras, 2025 e 2026)
set.seed(2026)
nm <- metaMDS(distancia(m, "bray"), k = 2, trymax = 100, trace = 0, halfchange = FALSE)
xy <- as.data.frame(scores(nm, display = "sites"))
gravar(cbind(Barcode = rownames(xy), xy, meta[rownames(xy), c("Ano", "Biblioteca", "Solo")]), "nmds_vegan.tsv")
write_json(list(stress = nm$stress), file.path(TAB, "nmds_vegan.json"), auto_unbox = TRUE, digits = 8)
cat("NMDS stress (vegan):", round(nm$stress, 3), "\n")

# extras de 2026: Bray sobre contagens brutas e NMDS numa dimensão
m26 <- m[grepl("_2026$", rownames(m)), , drop = FALSE]
if (nrow(m26) >= 3) {
  bruto <- vegdist(m26, "bray")
  set.seed(2026)
  nm1 <- suppressWarnings(metaMDS(bruto, k = 1, trace = 0, halfchange = FALSE))
  s1 <- data.frame(Barcode = rownames(m26), NMDS1 = as.numeric(scores(nm1, display = "sites")[, 1]))
  s1 <- cbind(s1, meta[s1$Barcode, c("Amostra", "Solo", "DNA_ng")], stress = nm1$stress)
  gravar(s1, "nmds1d_2026.tsv")
}

# validação de edna.py contra o vegan (2025, 3 contra 3)
K <- fromJSON(file.path(TAB, "chave.json"))
m25 <- m[grepl("_2025$", rownames(m)), , drop = FALSE]
g <- factor(meta[rownames(m25), "Solo"]); D <- distancia(m25, "bray")
val <- data.frame(
  teste = c("PERMANOVA R2", "PERMANOVA F", "ANOSIM R", "PERMDISP F"),
  edna = c(K$permanova_solo_2025_bray_genero$R2, K$permanova_solo_2025_bray_genero$F, K$anosim_solo_2025$R, K$permdisp_solo_2025$F),
  vegan = c(adonis2(D ~ g, permutations = 0)$R2[1], pseudo_F(D, g), anosim(D, g, permutations = 0)$statistic,
            anova(betadisper(D, g, type = "centroid"))$`F value`[1]))
val$dif <- abs(val$edna - val$vegan)
gravar(val, "validacao_vegan.tsv")
cat("validação edna.py vs vegan:", sum(val$dif <= 1e-6), "de", nrow(val), "iguais\n")
if (any(val$dif > 1e-6)) { print(val, row.names = FALSE); quit(status = 1) }
