# mag-04.R | MLB Exercise 04 (Partitional Clustering) | Auritro Ghoshal (initials: mag)
rm(list = ls()); graphics.off(); invisible(gc()); cat("\014")
banner = function(x) cat("\n", strrep("=", 64), "\n ", x, "\n", strrep("=", 64), "\n", sep = "")
kv     = function(k, v) cat(sprintf("  %-40s %s\n", k, paste(v, collapse = " ")))
if (!interactive()) { pdf(NULL); dev.control("enable") }      # Rscript only: allow plot recording
figs = list(); fig = function(draw) { draw(); figs[[length(figs) + 1]] <<- recordPlot() }  # show + keep for PDF

## ---- Setup: session folder and data ----
banner("Setup")
home = Sys.getenv("USERPROFILE", unset = path.expand("~"))
sess = file.path(home, "MLB-labs", "session-2024-05-07")
dir.create(sess, recursive = TRUE, showWarnings = FALSE); setwd(sess)
kv("working directory", normalizePath(getwd()))
mag = new.env()

## ---- Functions ----
# MDS scatter coloured by cluster id (shared by the two plot functions)
mag$mds_col = function(D, cl, main = "", names = FALSE, cex = 0.7) {
  xy = cmdscale(D); lim = apply(xy, 2, extendrange, f = if (names) 0.12 else 0.04)
  plot(xy, type = if (names) "n" else "p", col = cl + 1, pch = 19, main = main,
       xlab = "Dimension 1", ylab = "Dimension 2", xlim = lim[, 1], ylim = lim[, 2])
  if (names) text(xy, labels = attr(D, "Labels"), col = cl + 1, cex = cex)
}

# Task 1: k-means + MDS; x should already be scaled, Euclidean distance for both
mag$plot_kmeans_mds = function(x, k = 2, names = FALSE, main = NULL, ...) {
  D = dist(x, method = "euclidean")
  K = kmeans(x, centers = k, ...)
  mag$mds_col(D, K$cluster, main = if (is.null(main)) paste("kmeans k =", k) else main, names = names)
  invisible(list(cluster = K$cluster, tot.withinss = K$tot.withinss))
}

# Task 2: PAM + MDS, returns cluster ids and average silhouette width
mag$plot_pam_mds = function(x, k = 2, names = FALSE, main = NULL, ...) {
  D = dist(x, method = "euclidean")
  P = cluster::pam(D, k = k, ...)                              # cluster:: avoids fastkmedoids::pam masking
  mag$mds_col(D, P$clustering, main = if (is.null(main)) paste("pam k =", k) else main, names = names)
  invisible(list(cluster = P$clustering, sil.avg = P$silinfo$avg.width))
}

# Task 3: best k by average silhouette width of k-means (Euclidean); extends past kmax while still rising
# Kaufman & Rousseeuw: avg width < 0.25 means no substantial structure, so bestK = 1 in that case
mag$bestK = function(x, kmin = 2, kmax = 10, nstart = 10, ...) {
  D = dist(x)
  silk = function(k) mean(cluster::silhouette(kmeans(x, centers = k, nstart = nstart, ...)$cluster, D)[, 3])
  ks = kmin:kmax; sil = sapply(ks, silk)
  while (which.max(sil) == length(sil) && max(ks) < nrow(x) - 1) {   # best at the edge: try the next k
    ks = c(ks, max(ks) + 1); sil = c(sil, silk(max(ks)))
  }
  names(sil) = ks
  list(bestK = if (max(sil) < 0.25) 1 else ks[which.max(sil)], silhouette = sil)
}

# Homework 4: one interface for kmeans, pam, clara, fanny, fastpam, fastclara, genie
# k = "best" scans k = 2..10 with the chosen method and keeps the k with the highest average silhouette
mag$pclust = function(x, k = NULL, metric = "euclidean", method = "kmeans", kmax = 10, ...) {
  t1 = Sys.time()
  if (is.null(k)) stop("argument k is not given (must be 2 or larger, or \"best\")!")
  clust.methods = c("kmeans", "pam", "clara", "fanny", "fastpam", "fastclara", "genie")
  idx = pmatch(method, clust.methods)                         # allows short forms like "fastc"
  if (is.na(idx)) stop(paste0("invalid cluster method '", method, "' valid methods are: '",
                              paste(clust.methods, collapse = "', '"), "'!"))
  method = clust.methods[idx]
  need = c(fastpam = "fastkmedoids", fastclara = "fastkmedoids", genie = "genieclust")[method]
  if (!is.na(need) && !requireNamespace(need, quietly = TRUE))   # requireNamespace: no attach, no pam masking
    stop(sprintf("method '%s' needs package %s: install.packages(\"%s\")", method, need, need))
  if (method == "kmeans" && metric != "euclidean") warning("kmeans always uses Euclidean distance, metric ignored")
  x = as.matrix(x); D = dist(x, method = metric)
  run = function(k) switch(method,                            # each branch returns integer cluster ids
                           kmeans    = kmeans(x, centers = k, nstart = 10, ...)$cluster,
                           pam       = cluster::pam(D, k = k, ...)$clustering,
                           clara     = cluster::clara(x, k = k, metric = metric, ...)$clustering,
                           fanny     = cluster::fanny(D, k = k, ...)$clustering,
                           fastpam   = fastkmedoids::fastpam(as.vector(D), nrow(x), k, ...)@assignment,       # dist stores the lower triangle column-wise
                           fastclara = fastkmedoids::fastclara(as.vector(D), nrow(x), k, ...)@assignment,
                           genie     = cutree(genieclust::gclust(D, ...), k = k))        # hierarchical: cut the tree at k
  silw = function(cl) if (length(unique(cl)) < 2) NA else mean(cluster::silhouette(cl, D)[, 3])
  sil.scan = NULL
  if (identical(k, "best")) {
    ks = 2:kmax; sil.scan = sapply(ks, function(kk) silw(run(kk))); names(sil.scan) = ks
    k = ks[which.max(sil.scan)]
  }
  if (!is.numeric(k) || k < 2) stop("k must be 2 or larger")
  cl = as.integer(run(k))
  list(cluster = cl, k = k, method = method, metric = metric, D = D, sil.avg = silw(cl),
       sil.scan = sil.scan, time = as.numeric(difftime(Sys.time(), t1, units = "secs")))
}

# agreement of two clusterings after the best relabelling (all permutations, fine for k <= 7)
mag$agree = function(a, b) {
  perms = function(v) if (length(v) <= 1) list(v) else do.call(c, lapply(seq_along(v), function(i) lapply(perms(v[-i]), function(p) c(v[i], p))))
  la = sort(unique(a)); lb = sort(unique(b)); if (length(la) != length(lb)) return(NA)
  max(sapply(perms(lb), function(p) mean(p[match(a, la)] == b)))
}

## ---- Data ----
f = file.path(sess, "fraumeni.tab")                           # put the Moodle file here
if (file.exists(f)) {
  raw = read.table(f, header = TRUE)
  if (!is.numeric(raw[[1]])) { rownames(raw) = raw[[1]]; raw = raw[-1] }
  src = "fraumeni.tab"
} else { raw = USArrests; src = "USArrests stand-in (fraumeni.tab not found)" }
cancer = as.matrix(raw); cs = scale(cancer)                   # k-means is Euclidean, so cluster scaled data
kv("data source", src); kv("dimension", dim(cancer))

## ---- Task 1: k-means, nstart 1 vs 10 ----
banner("Task 1 | k-means and MDS")
km = list()
fig(function() {
  op = par(mfrow = c(2, 3), mar = c(4, 4, 3, 1)); on.exit(par(op))
  for (ns in c(1, 10)) for (k in 2:4) {
    set.seed(k)
    km[[paste0("k", k, "_n", ns)]] <<- mag$plot_kmeans_mds(cs, k = k, nstart = ns, main = paste0("k = ", k, ", nstart = ", ns))
  }
})
for (k in 2:4) {
  a = km[[paste0("k", k, "_n1")]]; b = km[[paste0("k", k, "_n10")]]
  kv(paste0("k=", k, " tot.withinss nstart 1 / 10"), round(c(a$tot.withinss, b$tot.withinss), 2))
  kv(paste0("k=", k, " agreement nstart 1 vs 10"), round(mag$agree(a$cluster, b$cluster), 3))
}
cat("  table k=3, nstart 1 (rows) vs nstart 10 (cols):\n"); print(table(km$k3_n1$cluster, km$k3_n10$cluster))
# nstart = 1 takes one random start and can stop in a local optimum (higher tot.withinss, labels
# shift between runs). nstart = 10 keeps the best of 10 starts, so it is the stable solution to use.
set.seed(1)
fig(function() mag$plot_kmeans_mds(cs, k = 3, nstart = 10, names = TRUE, main = "kmeans k = 3"))

## ---- Task 2: PAM and silhouette ----
banner("Task 2 | PAM")
pm = list()
fig(function() {
  op = par(mfrow = c(1, 3), mar = c(4, 4, 3, 1)); on.exit(par(op))
  for (k in 2:4) pm[[paste0("k", k)]] <<- mag$plot_pam_mds(cs, k = k)
})
kv("pam avg silhouette k = 2 3 4", round(sapply(pm, `[[`, "sil.avg"), 3))
kv("best pam k by silhouette", sub("k", "", names(which.max(sapply(pm, `[[`, "sil.avg")))))
set.seed(1); k3 = kmeans(cs, centers = 3, nstart = 10)$cluster
cat("  table pam k=3 (rows) vs kmeans centers=3 (cols):\n"); print(table(pm$k3$cluster, k3))
kv("agreement pam vs kmeans, k = 3", round(mag$agree(pm$k3$cluster, k3), 3))
fig(function() plot(cluster::silhouette(cluster::pam(dist(cs), 3)), main = "Silhouette, pam k = 3", border = NA))

## ---- Task 3: bestK on real and randomised data ----
banner("Task 3 | mag$bestK")
set.seed(123); bk = mag$bestK(cs)
kv("bestK real", bk$bestK); kv("silhouette k = 2..", round(bk$silhouette, 3))
set.seed(123)
cancer.rand = cancer; for (j in seq_len(ncol(cancer))) cancer.rand[, j] = sample(cancer[, j])   # break correlations
bkr = mag$bestK(scale(cancer.rand))
kv("bestK randomised", bkr$bestK); kv("max silhouette randomised", round(max(bkr$silhouette), 3))
set.seed(123); bki = mag$bestK(scale(iris[, 1:4]))
kv("bestK iris (sanity)", bki$bestK)
fig(function() {
  yl = range(c(bk$silhouette, bkr$silhouette, 0.25))
  plot(as.integer(names(bk$silhouette)), bk$silhouette, type = "b", pch = 19, ylim = yl,
       xlab = "Number of clusters k", ylab = "Average silhouette width", main = "Silhouette by k")
  lines(as.integer(names(bkr$silhouette)), bkr$silhouette, type = "b", pch = 1, lty = 2)
  abline(h = 0.25, col = "grey50", lty = 3)
  legend("topright", c("real", "randomised"), pch = c(19, 1), lty = c(1, 2), bty = "n")
})
# Default nstart = 10: one start is not reproducible, see Task 1. If every k stays below 0.25 there is
# no substantial structure, so the answer is k = 1. Randomised columns lose the correlation structure,
# which lowers the silhouette widths.

## ---- Task 4 + Homework 4: mag$pclust on cancer, iris and xclara ----
banner("Homework 4 | mag$pclust")
kv("fastkmedoids installed", requireNamespace("fastkmedoids", quietly = TRUE))
kv("genieclust installed", requireNamespace("genieclust", quietly = TRUE))
kv("k missing stops", inherits(try(mag$pclust(cs), silent = TRUE), "try-error"))
kv("bad method stops", inherits(try(mag$pclust(cs, k = 2, method = "dummy"), silent = TRUE), "try-error"))
kv("short form 'cla' -> ", mag$pclust(cs, k = 2, method = "cla")$method)
data(xclara, package = "cluster")                             # 3000 points, 3 groups
sets = list(cancer = cs, iris = scale(iris[, 1:4]), xclara = as.matrix(xclara))
meths = c("kmeans", "pam", "clara", "fanny", "fastpam", "fastclara", "genie")
tab = do.call(rbind, lapply(names(sets), function(s) do.call(rbind, lapply(meths, function(m) {
  set.seed(1); r = try(mag$pclust(sets[[s]], k = 3, method = m), silent = TRUE)
  if (inherits(r, "try-error")) return(data.frame(data = s, method = m, k = 3, sil = NA, sec = NA, note = "package missing"))
  data.frame(data = s, method = m, k = r$k, sil = round(r$sil.avg, 3), sec = round(r$time, 2), note = "")
}))))
print(tab, row.names = FALSE)
set.seed(1); bi = mag$pclust(scale(iris[, 1:4]), k = "best", method = "pam")
kv("iris pam k = 'best'", c(bi$k, " silhouette scan:", round(bi$sil.scan, 2)))
set.seed(1); bx = mag$pclust(as.matrix(xclara), k = "best", method = "clara", kmax = 6)
kv("xclara clara k = 'best'", bx$k)
kv("iris pam k=3 vs Species agreement", round(mag$agree(mag$pclust(scale(iris[, 1:4]), 3, method = "pam")$cluster, as.integer(iris$Species)), 3))

## ---- Save figures (never overwrite) ----
banner("Figures")
pdf.file = file.path(sess, "mag-04-figures.pdf")
if (file.exists(pdf.file)) pdf.file = sub("\\.pdf$", format(Sys.time(), "_%H%M%S.pdf"), pdf.file)
pdf(pdf.file, width = 10, height = 7); for (p in figs) replayPlot(p); invisible(dev.off())
kv("pages written", c(length(figs), "->", basename(pdf.file)))

## ---- Summary ----
banner("Summary")
kv("functions in mag", ls(mag))
kv("bestK real / randomised", c(bk$bestK, "/", bkr$bestK))
kv("files in session folder", list.files(sess))