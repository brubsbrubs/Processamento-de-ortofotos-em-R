# =============================================================================
# Segmentação de vegetação e arborização urbana
# Ortofoto RGB + LiDAR (LAS) em R
#
# Entrada : pasta com as ortofotos (.tif) e as nuvens LiDAR (.las/.laz)
# Saída   : classes (árvore / vegetação rasteira / não vegetação), dossel,
#           copas individuais, tabelas e figuras
#
# Pacotes : install.packages(c("terra", "sf", "lidR", "mapview", "stars"))
# =============================================================================

# --- Parâmetros --------------------------------------------------------------
PASTA_INPUT  <- "C:/Users/Detran/OneDrive - PRODESP/Documentos/ortofoto/input"
PASTA_SAIDA  <- file.path(dirname(PASTA_INPUT), "output")
MDS <- NULL; MDT <- NULL           # alternativa aos LAS: rasters de MDS e MDT

JANELA_CENTRO <- c(296871, 7396262) # centro da área de estudo (EPSG:31983)
JANELA_M      <- 400                # lado da janela (m)
VER           <- TRUE               # mapas interativos (mapview) a cada etapa

P <- list(
  LAS_RES         = 0.5,   # resolução do MDT/MDS/CHM (m)
  ALTURA_MIN      = 1,     # altura mínima de árvore (m)
  TEXTURA_M       = 1.5,   # janela da textura e da rugosidade (m)
  FRAC_VEG_MIN    = 0.5,   # fração verde para um segmento ser vegetação
  FRAC_VERDE_ALTO = 0.15,  # fração verde mínima de um segmento alto
  RUGOS_MIN_M     = 0.5,   # DP local da altura típico de copa (m)
  MULT_RET_MIN    = 0.2,   # fração de pulsos com múltiplos retornos
  ARV_RAIO_MIN_M  = 1.5,   # raio mínimo de copa sem LiDAR (m)
  ARV_AREA_MIN_M2 = 4      # área mínima de copa (m²)
)

suppressPackageStartupMessages({ library(terra); library(sf) })
set.seed(42)
msg <- function(...) message(format(Sys.time(), "[%H:%M:%S] "), ...)
out <- file.path(PASTA_SAIDA, "vegetacao_arborizacao")
dir.create(out, recursive = TRUE, showWarnings = FALSE)

# --- Funções -----------------------------------------------------------------

ler_ortofoto <- function(arq, janela) {
  r <- crop(rast(arq), janela)[[1:3]]
  names(r) <- c("R", "G", "B")
  r <- mask(r, (r$R == 0) & (r$G == 0) & (r$B == 0), maskvalues = 1)   # vãos pretos
  mx <- if (identical(datatype(rast(arq))[1], "INT1U")) 255 else
    max(global(r, "max", na.rm = TRUE)[, 1])
  if (mx > 1.5) r / (if (mx <= 255) 255 else 65535) else r
}

calc_indices <- function(r) {
  s <- r$R + r$G + r$B + 1e-9
  rn <- r$R / s; gn <- r$G / s; bn <- r$B / s
  i <- c(2 * gn - rn - bn,
         clamp((r$G - r$R) / (r$G + r$R - r$B + 1e-6), -1, 1),
         (2 * r$G - r$R - r$B) / (2 * r$G + r$R + r$B + 1e-6))
  names(i) <- c("ExG", "VARI", "GLI")
  i
}

# Otsu: limiar que maximiza a variância entre classes
otsu <- function(r, n = 2e5, bins = 256) {
  v <- if (is.numeric(r)) r else
    spatSample(r, min(n, ncell(r)), method = "random", na.rm = TRUE)[, 1]
  v <- v[is.finite(v)]
  h <- hist(v, breaks = seq(min(v), max(v), length.out = bins + 1), plot = FALSE)
  p <- h$counts / sum(h$counts); m <- h$mids
  w0 <- cumsum(p); w1 <- 1 - w0
  mu0 <- cumsum(p * m) / pmax(w0, 1e-12)
  mu1 <- (sum(p * m) - cumsum(p * m)) / pmax(w1, 1e-12)
  m[which.max(w0 * w1 * (mu0 - mu1)^2)]
}

# Otsu do ExG numa amostra do mosaico inteiro (sem pixels quase pretos)
otsu_global <- function(arq, n = 1e5) {
  v <- spatSample(rast(arq)[[1:3]], n, method = "regular", na.rm = TRUE)
  v <- v[rowSums(v) >= 30, ]
  otsu((2 * v[, 2] - v[, 1] - v[, 3]) / rowSums(v))
}

dilatar    <- function(x, k = 3) focal(x, matrix(1, k, k), fun = "max", na.rm = TRUE)
erodir     <- function(x, k = 3) focal(x, matrix(1, k, k), fun = "min", na.rm = TRUE)
abertura   <- function(x, k = 3) dilatar(erodir(x, k), k)
fechamento <- function(x, k = 3) erodir(dilatar(x, k), k)

remover_pequenos <- function(m, area_min) {
  pt <- patches(m, directions = 8, zeroAsNA = TRUE)
  fq <- freq(pt)
  peq <- fq$value[fq$count * prod(res(m)) < area_min]
  if (length(peq)) pt <- subst(pt, peq, NA)
  mask(!is.na(pt), m) * 1
}

# CHM e métricas por célula a partir dos LAS (só na extensão de ref)
lidar <- function(arqs, ref, res) {
  ctg <- lidR::readLAScatalog(arqs, progress = FALSE)
  if (is.na(st_crs(ctg))) st_crs(ctg) <- as.integer(crs(ref, describe = TRUE)$code)
  e <- ext(project(as.polygons(ext(ref), crs = crs(ref)), st_crs(ctg)$wkt))
  las <- lidR::clip_rectangle(ctg, e[1], e[3], e[2], e[4])
  las <- lidR::filter_duplicates(las)
  msg(sprintf("LAS: %s pontos na janela", format(lidR::npoints(las), big.mark = ".")))
  las <- lidR::filter_poi(las, !Classification %in% c(7L, 18L))
  if (!any(las$Classification == 2L))
    las <- lidR::classify_ground(las, lidR::csf(sloop_smooth = TRUE, class_threshold = 0.3))
  mdt  <- lidR::rasterize_terrain(las, res = res, algorithm = lidR::tin())
  nlas <- lidR::filter_poi(lidR::normalize_height(las, mdt), Z >= -0.5, Z <= 60)
  chm  <- lidR::rasterize_canopy(nlas, res = res, algorithm = lidR::p2r(subcircle = 0.15))
  chm  <- focal(clamp(chm, lower = 0), w = 3, fun = "median", na.rm = TRUE)
  met  <- lidR::pixel_metrics(nlas, ~list(
    z_sd = sd(Z), mult_ret = mean(NumberOfReturns > 1),
    veg_las = mean(Classification %in% 3:5), edif_las = mean(Classification == 6L),
    intensidade = as.numeric(mean(Intensity))), res = res)
  if (!any(las$Classification %in% 3:6)) met <- met[[c("z_sd", "mult_ret", "intensidade")]]
  dl <- file.path(PASTA_SAIDA, "lidar"); dir.create(dl, showWarnings = FALSE)
  writeRaster(mdt, file.path(dl, "mdt_lidar.tif"), overwrite = TRUE)
  writeRaster(chm, file.path(dl, "chm_lidar.tif"), overwrite = TRUE)
  writeRaster(met, file.path(dl, "metricas_lidar.tif"), overwrite = TRUE)
  if (!same.crs(chm, ref)) { chm <- project(chm, crs(ref)); met <- project(met, crs(ref)) }
  list(chm = chm, met = met)
}

ver <- function(x, nome, cores = NULL, ...) {
  if (!VER) return(invisible(NULL))
  m <- mapview::mapview(x, layer.name = nome, col.regions = cores,
                        na.color = "transparent", maxpixels = 1.5e6, ...)
  print(if (is.null(base)) m else base + m)
}

cores_verde <- colorRampPalette(c("#8c510a", "#f6e8c3", "#c7eae5", "#01665e"))(50)
cores_cls   <- c("#006d2c", "#a1d99b", "#bdbdbd")
CLASSES     <- c("arvore", "vegetacao_rasteira", "nao_vegetacao")

# --- 1. Mosaico e janela de estudo -------------------------------------------
tifs <- list.files(PASTA_INPUT, "\\.tiff?$", full.names = TRUE, ignore.case = TRUE)
tifs <- tifs[vapply(tifs, function(a) nlyr(rast(a)) >= 3, logical(1))]
las_arqs <- list.files(PASTA_INPUT, "\\.la[sz]$", full.names = TRUE, ignore.case = TRUE)
arq_orto <- file.path(PASTA_INPUT, "mosaico_ortofoto.vrt")
invisible(vrt(tifs, filename = arq_orto, overwrite = TRUE))
msg(length(tifs), " ortofotos e ", length(las_arqs), " arquivos LAS")

h <- JANELA_M / 2
janela <- ext(JANELA_CENTRO[1] - h, JANELA_CENTRO[1] + h, JANELA_CENTRO[2] - h, JANELA_CENTRO[2] + h)
img <- ler_ortofoto(arq_orto, janela)
px <- res(img)[1]
msg(sprintf("Janela %d x %d m | %.1f cm | %d x %d px", JANELA_M, JANELA_M, 100 * px, ncol(img), nrow(img)))
base <- if (VER) mapview::viewRGB(img * 255, r = 1, g = 2, b = 3, layer.name = "Ortofoto",
                                  quantiles = c(0.01, 0.99), maxpixels = 1.5e6) else NULL

# --- 2. Índices de vegetação -------------------------------------------------
idx <- calc_indices(img)
iv <- idx$ExG
brilho <- mean(img); names(brilho) <- "brilho"
ver(iv, "ExG", cores_verde)

# --- 3. Máscara de vegetação (Otsu) ------------------------------------------
# O erro típico eleva o limiar: na janela só de mata (luz x sombra) ou no
# mosaico com folhas de radiometria diferente. Usa-se o menor dos dois.
lim_j <- otsu(iv)
lim_g <- tryCatch(otsu_global(arq_orto), error = function(e) NA)
lim <- if (!is.na(lim_g) && lim_g < lim_j && lim_g >= 0.02) lim_g else lim_j
veg <- abertura((iv > lim) * 1)
fv <- global(veg, "mean", na.rm = TRUE)[1, 1]
if ((fv < 0.01 || fv > 0.95) && !is.na(lim_g)) {
  lim <- if (lim == lim_j) lim_g else lim_j
  veg <- abertura((iv > lim) * 1)
}
names(veg) <- "vegetacao"
msg(sprintf("Limiar ExG: %.4f (janela %.4f | mosaico %.4f) | vegetação %.1f%%",
            lim, lim_j, lim_g, 100 * global(veg, "mean", na.rm = TRUE)[1, 1]))
ver(classify(veg, cbind(0, NA)), "Vegetação", "#1a9641", alpha.regions = 0.6)

# --- 4. Textura (DP local do brilho) -----------------------------------------
k <- max(3, 2 * floor(round(P$TEXTURA_M / px) / 2) + 1)
textura <- focal(brilho, w = k, fun = "sd", na.rm = TRUE); names(textura) <- "textura"
ver(textura, "Textura", colorRampPalette(c("white", "orange", "darkred"))(50))

# --- 5. Segmentação (k-means + regiões conectadas) ---------------------------
pilha <- c(img, iv)
amostra <- spatSample(pilha, min(5e4, ncell(pilha)), na.rm = TRUE)
mu <- colMeans(amostra); sdv <- apply(amostra, 2, sd)
km <- kmeans(scale(amostra, mu, sdv), centers = 8, nstart = 3, iter.max = 50)
cl <- predict(pilha, km, na.rm = TRUE, fun = function(model, data, ...) {
  z <- scale(as.matrix(data), mu, sdv)
  d <- sapply(1:8, function(i) colSums((t(z) - model$centers[i, ])^2))
  max.col(-matrix(d, nrow = nrow(z)))
})
cl <- focal(cl, w = 5, fun = "modal", na.rm = TRUE)
seg_r <- NULL; desloc <- 0
for (kc in sort(unique(values(cl, na.rm = TRUE)))) {
  pk <- patches(cl == kc, directions = 4, zeroAsNA = TRUE) + desloc
  desloc <- max(global(pk, "max", na.rm = TRUE)[1, 1], desloc)
  seg_r <- if (is.null(seg_r)) pk else cover(seg_r, pk)
}
names(seg_r) <- "seg"
sp <- st_as_sf(as.polygons(seg_r, dissolve = TRUE))
msg("Segmentos: ", nrow(sp))

# --- 6. Altura (LiDAR) e atributos por segmento ------------------------------
if (!is.null(MDS) && !is.null(MDT)) {
  alt <- clamp(rast(MDS) - resample(rast(MDT), rast(MDS)), lower = 0); met <- NULL
} else {
  L <- lidar(las_arqs, img, P$LAS_RES); alt <- L$chm; met <- L$met
}
alt <- resample(alt, img); names(alt) <- "altura"
rug <- focal(classify(alt, cbind(-Inf, P$ALTURA_MIN, NA), right = FALSE),
             w = k, fun = "sd", na.rm = TRUE)
names(rug) <- "rugosidade"
ver(alt, "Altura (m)", cores_verde)

pilha_attr <- c(img, idx, brilho, textura, veg, alt, rug)
if (!is.null(met)) pilha_attr <- c(pilha_attr, resample(met, img))
tab <- zonal(pilha_attr, seg_r, fun = "mean", na.rm = TRUE)
names(tab)[names(tab) == "vegetacao"] <- "frac_veg"
tab <- tab[complete.cases(tab[, c("seg", "R", "G", "B", "textura", "frac_veg")]), ]
sp <- merge(sp, tab, by = "seg")

# --- 7. Classificação --------------------------------------------------------
# Segmento alto é árvore se tiver verde ou classe LAS de vegetação. Sem classes
# no LAS (MDS/MDT), a estrutura (rugosidade ou retornos) também vale.
g <- function(col) if (col %in% names(sp)) sp[[col]] else rep(NA_real_, nrow(sp))
com_alt <- !is.na(sp$altura)
alto    <- com_alt & sp$altura >= P$ALTURA_MIN
e_veg   <- sp$frac_veg >= P$FRAC_VEG_MIN
verde   <- sp$frac_veg >= P$FRAC_VERDE_ALTO
las_veg <- !is.na(g("veg_las")) & g("veg_las") >= 0.5
edif    <- !is.na(g("edif_las")) & g("edif_las") >= 0.5
estrut  <- (!is.na(sp$rugosidade) & sp$rugosidade >= P$RUGOS_MIN_M) |
           (!is.na(g("mult_ret")) & g("mult_ret") >= P$MULT_RET_MIN)
sem_classes_las <- all(is.na(g("veg_las")))
arv <- alto & !edif & (las_veg | verde | (estrut & sem_classes_las))

sp$classe <- 3L
sp$classe[com_alt & !alto & e_veg] <- 2L
sp$classe[arv] <- 1L

# vegetação sem cobertura LiDAR: centroide mais próximo (textura, brilho, ExG)
sem_alt <- e_veg & !com_alt
rot <- sp$classe[com_alt]
if (any(sem_alt) && sum(rot == 1) >= 5 && sum(rot == 2) >= 5) {
  X <- st_drop_geometry(sp)[, c("textura", "brilho", "ExG")]
  X <- scale(X, colMeans(X[com_alt, ]), apply(X[com_alt, ], 2, sd))
  c1 <- colMeans(X[com_alt, ][rot == 1, , drop = FALSE])
  c2 <- colMeans(X[com_alt, ][rot == 2, , drop = FALSE])
  zs <- X[sem_alt, , drop = FALSE]
  sp$classe[sem_alt] <- ifelse(rowSums(sweep(zs, 2, c1)^2) <= rowSums(sweep(zs, 2, c2)^2), 1L, 2L)
} else sp$classe[sem_alt] <- 2L

a_seg <- as.numeric(st_area(sp))
msg(sprintf("Árvores: %d segmentos | evidência (m²): verde %.0f, LAS veg. %.0f | altos descartados: %d",
            sum(sp$classe == 1), sum(a_seg[arv & verde]), sum(a_seg[arv & las_veg]), sum(alto & !arv)))

sp$classe_txt <- CLASSES[sp$classe]
cls_num <- classify(seg_r, as.matrix(st_drop_geometry(sp)[, c("seg", "classe")]), others = NA)
cls <- cls_num; levels(cls) <- data.frame(value = 1:3, classe = CLASSES)
ver(cls, "Classes", cores_cls[c(1, 3, 2)], alpha.regions = 0.7)

area_cls <- freq(cls)
area_cls$area_m2 <- round(area_cls$count * px^2, 1)
area_cls$percentual <- round(100 * area_cls$area_m2 / sum(area_cls$area_m2), 2)
print(area_cls[, c("value", "area_m2", "percentual")])

# --- 8. Dossel ---------------------------------------------------------------
dossel <- classify((cls_num == 1) * 1, cbind(NA, 0))
dossel <- fechamento(dossel, max(3, 2 * floor(round(1 / px) / 2) + 1))
dossel <- ifel(!is.na(alt) & alt < P$ALTURA_MIN & veg == 0, 0, dossel)   # chão sem verde
dossel <- mask(remover_pequenos(dossel, P$ARV_AREA_MIN_M2), img$R)
names(dossel) <- "dossel"
msg(sprintf("Dossel arbóreo: %.1f%% da janela", 100 * global(dossel, "mean", na.rm = TRUE)[1, 1]))
ver(classify(dossel, cbind(0, NA)), "Dossel", "#006d2c", alpha.regions = 0.6)

# diagnóstico: omissão e comissão em relação à altura
alto_r <- alt >= P$ALTURA_MIN
a <- function(x) round(global(x, "sum", na.rm = TRUE)[1, 1] * px^2, 1)
diag <- data.frame(
  situacao = c("Alto e no dossel", "Alto, vegetado, fora do dossel",
               "Alto e não vegetação", "Dossel abaixo da altura mínima"),
  area_m2 = c(a(alto_r & dossel == 1), a(alto_r & dossel == 0 & cls_num != 3),
              a(alto_r & dossel == 0 & cls_num == 3), a(!alto_r & dossel == 1)))
print(diag, row.names = FALSE)

# --- 9. Copas individuais (máximos locais + Voronoi) -------------------------
cob <- global(!is.na(mask(alt, dossel, maskvalues = c(0, NA))), "sum", na.rm = TRUE)[1, 1] /
  max(1, global(dossel, "sum", na.rm = TRUE)[1, 1])
if (cob >= 0.9) {
  sup <- mask(alt, dossel, maskvalues = c(0, NA))
  raio <- function(h) 0.6 + 0.06 * h; h_min <- P$ALTURA_MIN
} else {                                     # sem LiDAR: distância à borda do dossel
  sup <- focal(mask(distance(classify(dossel, cbind(1, NA))), dossel, maskvalues = c(0, NA)),
               w = 3, fun = "mean", na.rm = TRUE)
  raio <- function(h) P$ARV_RAIO_MIN_M; h_min <- P$ARV_RAIO_MIN_M / 2
}

topos_locais <- function(s, raio, hmin) {
  faixas <- unique(seq(hmin, max(global(s, "max", na.rm = TRUE)[1, 1], hmin + 1) + 2, by = 2))
  pts <- lapply(seq_len(length(faixas) - 1), function(i) {
    w <- focalMat(s, raio(faixas[i + 1]), "circle"); w[w > 0] <- 1; w[w == 0] <- NA
    t <- s == focal(s, w = w, fun = "max", na.rm = TRUE) & s >= faixas[i] & s < faixas[i + 1]
    p <- as.points(classify(t, cbind(0, NA)))
    if (length(p)) st_as_sf(p)[, 0] else NULL
  })
  tp <- do.call(rbind, pts)
  if (is.null(tp)) return(st_sf(treeID = integer(), geometry = st_sfc(crs = crs(s))))
  viz <- st_is_within_distance(tp, tp, dist = raio(hmin + 2) / 2)
  tp <- tp[!duplicated(vapply(viz, min, integer(1))), ]
  tp$treeID <- seq_len(nrow(tp))
  tp
}

topos <- if (global(dossel, "max", na.rm = TRUE)[1, 1] >= 1) topos_locais(sup, raio, h_min) else
  st_sf(treeID = integer(), geometry = st_sfc(crs = crs(img)))
if (nrow(topos)) {
  area_d <- st_union(st_as_sf(as.polygons(classify(dossel, cbind(0, NA)))))
  cel <- st_collection_extract(st_voronoi(st_union(topos), envelope = st_as_sfc(st_bbox(dossel))))
  copas <- st_cast(st_make_valid(st_intersection(st_sf(geometry = cel), area_d)), "POLYGON", warn = FALSE)
  copas <- st_join(copas, topos, join = st_contains, left = FALSE)
  copas <- copas[!duplicated(copas$treeID), ]
} else copas <- st_sf(treeID = integer(), geometry = st_sfc(crs = crs(img)))
copas$area_copa_m2 <- round(as.numeric(st_area(copas)), 2)
copas <- copas[copas$area_copa_m2 >= P$ARV_AREA_MIN_M2, ]
copas$diam_copa_m <- round(2 * sqrt(copas$area_copa_m2 / pi), 2)
if (nrow(copas)) {
  copas$altura_max_m   <- round(extract(alt, vect(copas), fun = max, na.rm = TRUE)[, 2], 2)
  copas$altura_media_m <- round(extract(alt, vect(copas), fun = mean, na.rm = TRUE)[, 2], 2)
}
topos <- topos[topos$treeID %in% copas$treeID, ]
msg(sprintf("Copas: %d | diâmetro mediano %.1f m | área total %.0f m²",
            nrow(copas), median(copas$diam_copa_m), sum(copas$area_copa_m2)))
if (VER) print(base + mapview::mapview(copas, layer.name = "Copas", col.regions = "#31a354",
                                       alpha.regions = 0.35, color = "yellow") +
                 mapview::mapview(topos, layer.name = "Topos", cex = 2, col.regions = "red"))

# --- 10. Exportação ----------------------------------------------------------
writeRaster(idx, file.path(out, "indices.tif"), overwrite = TRUE)
writeRaster(textura, file.path(out, "textura.tif"), overwrite = TRUE)
writeRaster(cls, file.path(out, "classes.tif"), overwrite = TRUE, datatype = "INT1U")
writeRaster(dossel, file.path(out, "dossel.tif"), overwrite = TRUE, datatype = "INT1U")
st_write(sp, file.path(out, "segmentos.gpkg"), delete_dsn = TRUE, quiet = TRUE)
st_write(copas, file.path(out, "arvores.gpkg"), "copas", delete_dsn = TRUE, quiet = TRUE)
st_write(topos, file.path(out, "arvores.gpkg"), "topos", append = FALSE, quiet = TRUE)
write.csv(area_cls[, c("value", "area_m2", "percentual")], file.path(out, "area_classes.csv"), row.names = FALSE)
write.csv(st_drop_geometry(copas), file.path(out, "copas.csv"), row.names = FALSE)
write.csv(diag, file.path(out, "diagnostico_altura.csv"), row.names = FALSE)
write.csv(data.frame(
  parametro = c("ortofoto", "resolucao_cm", "crs", "indice", "limiar_indice", "n_segmentos",
                "arv_altura_min_m", names(P), "data_execucao"),
  valor = c(arq_orto, round(100 * px, 1), crs(img, describe = TRUE)$code, "ExG", round(lim, 4),
            nrow(sp), P$ALTURA_MIN, unlist(P), format(Sys.time(), "%Y-%m-%d %H:%M"))),
  file.path(out, "execucao.csv"), row.names = FALSE)

# --- 11. Figuras -------------------------------------------------------------
fig <- file.path(out, "figuras"); dir.create(fig, showWarnings = FALSE)
png_fig <- function(nome, expr) {
  png(file.path(fig, nome), width = 2000, height = 2000, res = 300); on.exit(dev.off()); expr
}
rgb255 <- img * 255
png_fig("01_ortofoto.png", plotRGB(rgb255, stretch = "lin"))
png_fig("02_indice_exg.png", plot(iv, col = cores_verde, main = "ExG"))
png_fig("03_mascara_vegetacao.png", plot(veg, col = c("grey90", "#1a9641"), main = "Vegetação"))
png_fig("04_textura.png", plot(textura, main = "Textura"))
png_fig("05_chm.png", plot(alt, col = cores_verde, main = "Altura (m)"))
png_fig("06_classes.png", plot(cls, col = cores_cls, main = "Classes"))
png_fig("07_dossel.png", {
  plotRGB(rgb255, stretch = "lin")
  plot(classify(dossel, cbind(0, NA)), col = "#006d2c", alpha = 0.6, legend = FALSE, add = TRUE)
})
png_fig("08_copas.png", {
  plotRGB(rgb255, stretch = "lin")
  if (nrow(copas)) plot(st_geometry(copas), border = "yellow", add = TRUE)
  if (nrow(topos)) plot(st_geometry(topos), col = "red", pch = 20, cex = 0.3, add = TRUE)
})
msg("Concluído: ", out)
