# Estatística ecológica com vegan: (1) valida as funções de python/edna.py, (2) NMDS, (3) robustez das conclusões.
suppressMessages({library(vegan); library(jsonlite)})
TAB <- "results/python/tables"
ler <- function(f, ...) read.delim(file.path(TAB, f), check.names = FALSE, ...)
gravar <- function(x, f) write.table(x, file.path(TAB, f), sep = "\t", row.names = FALSE, quote = FALSE)

meta <- ler("metadados.tsv")
rownames(meta) <- meta$Barcode
cen <- ler("cenarios.tsv.gz", quote = "")
# só bibliotecas com MIN_RETIDAS leituras retidas na referência (o 08_scenarios.py já as escolhe; aqui garante-se)
MIN_RETIDAS <- as.integer(sub("^MIN_RETIDAS=", "", grep("^MIN_RETIDAS=", readLines("config/params.sh"), value = TRUE)))
stopifnot(length(MIN_RETIDAS) == 1, !is.na(MIN_RETIDAS))
ret <- with(cen[cen$familia == "referencia", ], tapply(n, barcode, sum))
cen <- cen[cen$barcode %in% names(ret)[ret >= MIN_RETIDAS], ]

matriz <- function(d) {                      # bibliotecas x táxons
  m <- tapply(d$n, list(d$barcode, d$taxon), sum)
  m[is.na(m)] <- 0
  m[order(rownames(m)), , drop = FALSE]
}
distancia <- function(m, metrica) switch(metrica,
  bray = vegdist(decostand(m, "total"), "bray"),
  jaccard = vegdist(m, "jaccard", binary = TRUE),
  hellinger = dist(decostand(m, "hellinger")),
  aitchison = dist(t(apply(log(m + 0.5), 1, function(x) x - mean(x)))))   # CLR, pseudocontagem 0,5

pseudo_F <- function(d, g) {                 # PERMANOVA de um fator (Anderson 2001)
  d2 <- as.matrix(d)^2; n <- length(g)
  sst <- sum(d2) / 2 / n
  ssw <- sum(sapply(unique(g), function(l) sum(d2[g == l, g == l]) / 2 / sum(g == l)))
  ((sst - ssw) / (length(unique(g)) - 1)) / (ssw / (n - length(unique(g))))
}

# --------------------------------------------------------------- robustez (2025, o único ano com 3 vs 3)
avaliar <- function(d, metrica) {
  d <- d[grepl("_2025$", d$barcode), ]
  m <- matriz(d)
  g <- meta[rownames(m), "Solo"]
  if (sum(g == "Floresta") < 2 || sum(g == "Jardim") < 2) return(NULL)
  D <- distancia(m, metrica)
  obs <- pseudo_F(D, g)
  # teste exato: todas as formas de escolher quais são as bibliotecas de floresta
  todas <- combn(length(g), sum(g == "Floresta"), function(i) {
    gp <- rep("Jardim", length(g)); gp[i] <- "Floresta"; pseudo_F(D, gp) })
  a <- adonis2(D ~ g, permutations = 0)
  sh <- diversity(m, "shannon")
  filo <- tapply(d$n, list(d$filo, meta[d$barcode, "Solo"]), sum); filo[is.na(filo)] <- 0
  data.frame(metrica = metrica, n = length(g), R2 = a$R2[1], F = obs,
             p_exato = mean(todas >= obs - 1e-9),
             shannon_F_menos_J = mean(sh[g == "Floresta"]) - mean(sh[g == "Jardim"]),
             filo_floresta = rownames(filo)[which.max(filo[, "Floresta"])],
             filo_jardim = rownames(filo)[which.max(filo[, "Jardim"])])
}

res <- do.call(rbind, lapply(split(cen, paste(cen$familia, cen$cenario, sep = "|")), function(d) {
  ref <- d$familia[1] %in% c("referencia", "nível taxonómico")
  do.call(rbind, lapply(if (ref) c("bray", "jaccard", "hellinger", "aitchison") else "bray", function(mt) {
    r <- avaliar(d, mt)
    if (is.null(r)) return(NULL)
    familia <- if (d$familia[1] == "referencia" && mt != "bray") "distância" else d$familia[1]
    cbind(familia = familia, cenario = d$cenario[1], r)
  }))
}))
base <- res[res$familia == "referencia", ]
stopifnot(nrow(base) == 1)
res$separacao_maxima <- res$p_exato <= 0.1 + 1e-9
res$shannon_mesmo_sentido <- sign(res$shannon_F_menos_J) == sign(base$shannon_F_menos_J)
res$filos_iguais <- res$filo_floresta == base$filo_floresta & res$filo_jardim == base$filo_jardim
res <- res[order(res$familia, res$cenario, res$metrica), ]
gravar(res, "robustez.tsv")

conclusoes <- c(
  separacao_maxima = "Floresta/Jardim é a melhor das 10 partições (p exato = 0,1)",
  shannon_mesmo_sentido = sprintf("Shannon maior em %s", if (base$shannon_F_menos_J > 0) "Floresta" else "Jardim"),
  filos_iguais = sprintf("Filo dominante: %s (Floresta), %s (Jardim)", base$filo_floresta, base$filo_jardim))
alt <- res[res$familia != "referencia", ]
resumo <- do.call(rbind, lapply(names(conclusoes), function(k)
  do.call(rbind, lapply(split(alt, alt$familia), function(a)
    data.frame(conclusao = conclusoes[[k]], escolha = a$familia[1], mantem = sum(a[[k]]), testadas = nrow(a))))))
gravar(resumo, "robustez_resumo.tsv")
print(resumo, row.names = FALSE)

# --------------------------------------------------------------- NMDS das bibliotecas de solo (2025 e 2026)
m <- matriz(cen[cen$familia == "referencia", ])
set.seed(2026)
nm <- metaMDS(distancia(m, "bray"), k = 2, trymax = 100, trace = 0, halfchange = FALSE)
xy <- as.data.frame(scores(nm, display = "sites"))
gravar(cbind(Barcode = rownames(xy), xy, meta[rownames(xy), c("Ano", "Biblioteca", "Solo")]), "nmds_vegan.tsv")
write_json(list(stress = nm$stress), file.path(TAB, "nmds_vegan.json"), auto_unbox = TRUE, digits = 8)
cat("NMDS stress (vegan):", round(nm$stress, 3), "\n")

# --------------------------------------------------------------- validação de python/edna.py contra o vegan
K <- fromJSON(file.path(TAB, "chave.json"))
val <- list()
comparar <- function(teste, edna, veg) val[[length(val) + 1]] <<- data.frame(
  teste = teste, edna = edna, vegan = veg, dif = abs(edna - veg))

ref <- cen[cen$familia == "referencia" & grepl("_2025$", cen$barcode), ]
m <- matriz(ref); g <- factor(meta[rownames(m), "Solo"]); D <- distancia(m, "bray")
a <- adonis2(D ~ g, permutations = 0)
comparar("PERMANOVA R2", K$permanova_solo_2025_bray_genero$R2, a$R2[1])
comparar("PERMANOVA F", K$permanova_solo_2025_bray_genero$F, pseudo_F(D, g))
comparar("ANOSIM R", K$anosim_solo_2025$R, anosim(D, g, permutations = 0)$statistic)
comparar("PERMDISP F", K$permdisp_solo_2025$F, anova(betadisper(D, g, type = "centroid"))$`F value`[1])
x2 <- ler("X2_metrica_nivel.tsv")
for (i in seq_len(nrow(x2))) {
  d <- if (x2$Nivel[i] == "Genero") ref else cen[cen$cenario == x2$Nivel[i] & grepl("_2025$", cen$barcode), ]
  m <- matriz(d); g <- factor(meta[rownames(m), "Solo"]); D <- distancia(m, x2$Metrica[i])
  nome <- paste(x2$Nivel[i], x2$Metrica[i])
  comparar(paste("R2", nome), x2$R2[i], adonis2(D ~ g, permutations = 0)$R2[1])
  comparar(paste("ANOSIM R", nome), x2$R_ANOSIM[i], anosim(D, g, permutations = 0)$statistic)
}
val <- do.call(rbind, val)
gravar(val, "validacao_vegan.tsv")
maus <- val[val$dif > 1e-3, ]      # o X2 está gravado com 4 casas decimais
cat("validação edna.py vs vegan:", nrow(val) - nrow(maus), "de", nrow(val), "iguais\n")
if (nrow(maus)) { print(maus, row.names = FALSE); quit(status = 1) }

# --------------------------------------------------------------- extras do sgm_26.Rmd (só 2026)
# Bray sobre contagens brutas (sem converter em proporções) e NMDS numa dimensão contra a quantidade de DNA.
r26 <- cen[cen$familia == "referencia" & grepl("_2026$", cen$barcode), ]
m26 <- matriz(r26)
bruto <- vegdist(m26, "bray")
prop <- vegdist(decostand(m26, "total"), "bray")
par26 <- data.frame(as.table(as.matrix(bruto)))
names(par26) <- c("a", "b", "bray_bruto")
par26$bray_proporcoes <- as.vector(as.matrix(prop))
par26 <- par26[as.character(par26$a) < as.character(par26$b), ]
par26$mesma_amostra <- meta[as.character(par26$a), "Amostra"] == meta[as.character(par26$b), "Amostra"]
gravar(par26, "bray_bruto_2026.tsv")
set.seed(2026)
nm1 <- metaMDS(bruto, k = 1, trace = 0, halfchange = FALSE)
s1 <- data.frame(Barcode = rownames(m26), NMDS1 = as.numeric(scores(nm1, display = "sites")[, 1]))
s1 <- cbind(s1, meta[s1$Barcode, c("Amostra", "Solo", "DNA_ng")], stress = nm1$stress)
gravar(s1, "nmds1d_2026.tsv")
cat("2026: NMDS 1D (Bray bruto) stress", round(nm1$stress, 3), "; |dif| Bray bruto vs proporções (máx.):",
    round(max(abs(par26$bray_bruto - par26$bray_proporcoes)), 3), "\n")
print(par26[par26$mesma_amostra, ], row.names = FALSE)
