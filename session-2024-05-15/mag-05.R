# mag-05.R | MLB Exercise 05 (Cluster Quality) | Auritro Ghoshal (initials: mag)
rm(list = ls()); graphics.off(); invisible(gc()); cat("\014")
banner = function(x) cat("\n", strrep("=", 64), "\n ", x, "\n", strrep("=", 64), "\n", sep = "")
kv     = function(k, v) cat(sprintf("  %-40s %s\n", k, paste(v, collapse = " ")))
if (!interactive()) { pdf(NULL); dev.control("enable") }      # Rscript only: allow plot recording
figs = list(); fig = function(draw) { draw(); figs[[length(figs) + 1]] <<- recordPlot() }  # show + keep for PDF

## ---- Setup: session folder ----
banner("Setup")
home = Sys.getenv("USERPROFILE", unset = path.expand("~"))
sess = file.path(home, "MLB-labs", "session-2024-05-15")
dir.create(sess, recursive = TRUE, showWarnings = FALSE); setwd(sess)
kv("working directory", normalizePath(getwd()))
mag = new.env()

## ---- Functions ----
# Task 1 data: k Gaussian clusters with centres on a circle of radius 'spread' in the first two dimensions
mag$genClusters = function(n = 50, k = 3, d = 2, sd = 1, spread = 4) {
  ang = 2 * pi * (seq_len(k) - 1) / k
  ctr = matrix(0, k, d); ctr[, 1] = spread * cos(ang); ctr[, 2] = spread * sin(ang)
  cl = rep(seq_len(k), each = n)
  x = ctr[cl, , drop = FALSE] + matrix(rnorm(n * k * d, sd = sd), ncol = d)
  colnames(x) = paste0("V", seq_len(d))
  list(x = x, cluster = cl)
}

# Task 1: best k by silhouette (default) or gap statistic; method kmeans, pam or clara
# gap: cluster::clusGap with the same clustering functions; '...' goes to clusGap (B, d.power, spaceH0, ...)
#   bestK = k at the gap maximum (gapmax); bestK.se = Tibshirani rule (maxSE, "Tibs2001SEmax") for comparison
# sil: average silhouette width per k, extended past max(k) while still rising; bestK = 1 if all widths < 0.25
mag$bestK = function(x, k = 2:10, method = "kmeans", statistic = "sil", nstart = 10, ...) {
  x = as.matrix(x)
  fun = list(                                                 # each returns list(cluster = ids), as clusGap expects
    kmeans = function(x, k) list(cluster = kmeans(x, centers = k, nstart = nstart)$cluster),
    pam    = function(x, k) list(cluster = cluster::pam(x, k, cluster.only = TRUE)),
    clara  = function(x, k) list(cluster = cluster::clara(x, k)$clustering))
  method = match.arg(method, names(fun)); statistic = match.arg(statistic, c("sil", "gap"))
  if (statistic == "gap") {
    gp = cluster::clusGap(x, FUNcluster = fun[[method]], K.max = max(k), verbose = FALSE, ...)
    tab = gp$Tab
    return(list(bestK = which.max(tab[, "gap"]), gap = setNames(tab[, "gap"], seq_len(nrow(tab))),
                SE = tab[, "SE.sim"], bestK.se = cluster::maxSE(tab[, "gap"], tab[, "SE.sim"], "Tibs2001SEmax"),
                statistic = "gap", method = method))
  }
  D = dist(x)
  silk = function(kk) mean(cluster::silhouette(fun[[method]](x, kk)$cluster, D)[, 3])
  ks = k; sil = sapply(ks, silk)
  while (which.max(sil) == length(sil) && max(ks) < nrow(x) - 1) { ks = c(ks, max(ks) + 1); sil = c(sil, silk(max(ks))) }
  names(sil) = ks
  list(bestK = if (max(sil) < 0.25) 1 else ks[which.max(sil)], silhouette = sil, statistic = "sil", method = method)
}

# Homework 5A: external indices from pair counts
# a: pairs together in x and y, b: together in x only, c: together in y only, d: apart in both, N = a+b+c+d
# rand = (a + d) / N ; jaccard = a / (a + b + c) ; fm = a / sqrt((a + b)(a + c))
# arand (Hubert-Arabie) = (a - E) / ((sx + sy) / 2 - E), E = sx * sy / N, sx = a + b, sy = a + c
mag$clusterCompare = function(x, y, index = "rand") {
  if (length(x) != length(y)) stop("x and y must have the same length")
  tab = table(x, y); N = choose(length(x), 2)
  a = sum(choose(tab, 2)); sx = sum(choose(rowSums(tab), 2)); sy = sum(choose(colSums(tab), 2))
  b = sx - a; c = sy - a; d = N - a - b - c; E = sx * sy / N
  all = c(rand = (a + d) / N, jaccard = a / (a + b + c), fm = a / sqrt((a + b) * (a + c)),
          arand = (a - E) / ((sx + sy) / 2 - E))
  bad = setdiff(index, names(all)); if (length(bad)) stop("unknown index: ", paste(bad, collapse = ", "))
  all[index]
}

# Homework 5B: Wahl-O-Mat answers from github (no local files), party x statement matrix, MDS + hclust
# yes ("Stimme zu") = 1, no ("Stimme nicht zu") = -1, neutral or missing = 0
mag$wahlomat = function(year = 2019, election = "europa", plot = TRUE) {
  if (!requireNamespace("jsonlite", quietly = TRUE)) stop("install.packages(\"jsonlite\")")
  base = paste("https://raw.githubusercontent.com/gockelhahn/qual-o-mat-data/master/data", year, election, sep = "/")
  get = function(f) jsonlite::fromJSON(paste0(base, "/", f, ".json"))    # read straight into memory
  party = get("party"); statement = get("statement"); answer = get("answer"); opinion = get("opinion")
  code = c("Stimme zu" = 1, "Stimme nicht zu" = -1, "Neutral" = 0)[answer$message]
  answer$score = ifelse(is.na(code), 0, code)
  op = merge(opinion, party[, c("id", "name")], by.x = "party", by.y = "id")      # parties with their answers
  op = merge(op, answer[, c("id", "score")], by.x = "answer", by.y = "id")
  M = matrix(0, nrow(party), nrow(statement), dimnames = list(make.unique(party$name), statement$label))
  M[cbind(match(op$party, party$id), match(op$statement, statement$id))] = op$score
  D = dist(M); xy = cmdscale(D); hc = hclust(D, method = "average")
  if (plot) {
    op.par = par(mfrow = c(1, 2), mar = c(4, 4, 3, 1)); on.exit(par(op.par))
    lim = apply(xy, 2, extendrange, f = 0.12)
    plot(xy, type = "n", main = paste("Wahl-O-Mat", election, year), xlab = "Dimension 1", ylab = "Dimension 2",
         xlim = lim[, 1], ylim = lim[, 2])
    text(xy, labels = rownames(M), cex = 0.6)
    plot(hc, main = "", sub = "", xlab = "", cex = 0.6)
  }
  invisible(list(party = party, statement = statement, answer = answer, opinion = opinion, data = M, mds = xy, hclust = hc))
}

# Homework 5C: Calinski-Harabasz index with Euclidean distances to centroids
# W = sum_i ||x_i - c_cluster(i)||^2 ; B = sum_k n_k ||c_k - c_all||^2 ; CH = (B / (K - 1)) / (W / (n - K))
mag$clusterStrength = function(x, cluster) {
  x = as.matrix(x); ids = sort(unique(cluster)); K = length(ids); n = nrow(x)
  if (K < 2 || K >= n) stop("need 2 <= number of clusters < number of objects")
  call = colMeans(x)
  ctr = t(sapply(ids, function(i) colMeans(x[cluster == i, , drop = FALSE])))
  if (ncol(x) == 1) ctr = t(ctr)                               # sapply drops dims for one variable
  W = sum((x - ctr[match(cluster, ids), , drop = FALSE])^2)
  B = sum(as.vector(table(factor(cluster, ids))) * rowSums(sweep(ctr, 2, call)^2))
  (B / (K - 1)) / (W / (n - K))
}

## ---- Task 1: bestK with sil and gap on generated and uniform data ----
banner("Task 1 | bestK: silhouette and gap")
set.seed(123); g3 = mag$genClusters(n = 50, k = 3, sd = 1, spread = 4)
set.seed(123); unif = matrix(runif(300), ncol = 2)            # no cluster structure
fig(function() {
  op = par(mfrow = c(1, 2), mar = c(4, 4, 3, 1)); on.exit(par(op))
  plot(g3$x, col = g3$cluster + 1, pch = 19, main = "Generated, k = 3", xlab = "V1", ylab = "V2")
  plot(unif, pch = 19, col = "grey40", main = "Uniform", xlab = "V1", ylab = "V2")
})
res = list()
for (m in c("kmeans", "pam", "clara")) {
  set.seed(1); s = mag$bestK(g3$x, method = m, statistic = "sil")
  set.seed(1); gp = mag$bestK(g3$x, method = m, statistic = "gap", B = 100)
  res[[m]] = gp
  kv(paste(m, "generated: sil / gap / gap SE rule"), c(s$bestK, "/", gp$bestK, "/", gp$bestK.se))
}
set.seed(1); su = mag$bestK(unif, statistic = "sil"); set.seed(1); gu = mag$bestK(unif, statistic = "gap", B = 100)
kv("kmeans uniform: sil / gap / gap SE rule", c(su$bestK, "/", gu$bestK, "/", gu$bestK.se))
kv("uniform max silhouette", round(max(su$silhouette), 3))
fig(function() {
  op = par(mfrow = c(1, 2), mar = c(4, 4, 3, 1)); on.exit(par(op))
  for (r in list(list(res$kmeans, "Generated, k = 3"), list(gu, "Uniform"))) {
    g = r[[1]]$gap; se = r[[1]]$SE; kk = seq_along(g)
    plot(kk, g, type = "b", pch = 19, ylim = range(c(g - se, g + se)), xlab = "Number of clusters k",
         ylab = "Gap statistic", main = r[[2]])
    arrows(kk, g - se, kk, g + se, angle = 90, code = 3, length = 0.03)
  }
})
# gapmax (template) takes the global maximum; maxSE "Tibs2001SEmax" takes the smallest k whose gap is
# within one SE of the next k. Generated data: all rules find k = 3. Uniform data: only the SE rule
# returns k = 1; gapmax and the silhouette (max width above 0.25) both overfit to k = 6. The silhouette
# cannot return k = 1 by itself, it starts at k = 2.

## ---- Homework 5A: Rand index ----
banner("Homework 5A | clusterCompare")
x4 = scale(iris[, 1:4]); sp = as.integer(iris$Species)
set.seed(1); km = kmeans(x4, centers = 3, nstart = 10)$cluster
pairs.brute = function(x, y) {                                # slow pair loop as independent check
  p = combn(length(x), 2); sx = x[p[1, ]] == x[p[2, ]]; sy = y[p[1, ]] == y[p[2, ]]
  mean(sx == sy)
}
kv("rand kmeans vs Species", round(mag$clusterCompare(km, sp), 4))
kv("rand brute-force pair loop", round(pairs.brute(km, sp), 4))
kv("all indices kmeans vs Species", round(mag$clusterCompare(km, sp, c("rand", "jaccard", "fm", "arand")), 3))
set.seed(1); rnd = replicate(100, mag$clusterCompare(km, sample(km), c("rand", "arand")))
kv("random relabelling: mean rand / arand", round(rowMeans(rnd), 3))
kv("identical clusterings rand / arand", round(mag$clusterCompare(km, km, c("rand", "arand")), 3))
kv("label names do not matter", mag$clusterCompare(km, 4 - km) == mag$clusterCompare(km, km))
if (requireNamespace("clv", quietly = TRUE)) {
  e = clv::std.ext(as.integer(km), sp)
  kv("clv Rand / Jaccard / FM", round(c(clv::clv.Rand(e), clv::clv.Jaccard(e), clv::clv.Folkes.Mallows(e)), 4))
} else kv("clv", "not installed: install.packages(\"clv\") to compare")
# The Rand index of a random relabelling is not 0 (about 0.55 here): most pairs are "apart in both" just by
# chance. The adjusted Rand index subtracts that expectation, so random gives about 0 and identical gives 1.

## ---- Homework 5B: Wahl-O-Mat 2019 Europa ----
banner("Homework 5B | wahlomat")
wo = tryCatch({ fig(function() wo <<- mag$wahlomat(2019, "europa")); wo }, error = function(e) { kv("wahlomat failed", conditionMessage(e)); NULL })
if (!is.null(wo)) {
  kv("parties x statements", dim(wo$data))
  kv("score counts (-1 / 0 / 1)", table(factor(wo$data, c(-1, 0, 1))))
  big = c("CDU / CSU", "SPD", "GR\u00dcNE", "DIE LINKE", "AfD", "FDP")   # \u00dc = Ü, encoding-safe
  big = big[big %in% rownames(wo$data)]
  agreement = round(1 - as.matrix(dist(wo$data[big, ], "manhattan")) / (2 * ncol(wo$data)), 2)   # 1 = same answers
  cat("  agreement between the six largest parties (1 = identical):\n"); print(agreement)
  hc4 = cutree(wo$hclust, k = 4); kv("4-group cut, groups of the six", paste0(big, "=", hc4[big]))
}

## ---- Homework 5C: Calinski-Harabasz ----
banner("Homework 5C | clusterStrength")
set.seed(1); K3 = kmeans(iris[, 1:4], centers = 3, nstart = 10)
ch.km = (K3$betweenss / 2) / (K3$tot.withinss / (150 - 3))   # same formula from kmeans sums of squares
kv("CH clusterStrength iris k = 3", round(mag$clusterStrength(iris[, 1:4], K3$cluster), 3))
kv("CH from kmeans betweenss / withinss", round(ch.km, 3))
kv("CH Species labels", round(mag$clusterStrength(iris[, 1:4], sp), 3))
set.seed(1); kv("CH random labels", round(mag$clusterStrength(iris[, 1:4], sample(K3$cluster)), 3))
chk = sapply(2:8, function(k) { set.seed(1); mag$clusterStrength(iris[, 1:4], kmeans(iris[, 1:4], k, nstart = 10)$cluster) })
names(chk) = 2:8; kv("CH by k (iris, kmeans)", round(chk, 1))
if (requireNamespace("clusterCrit", quietly = TRUE)) {
  kv("clusterCrit Calinski_Harabasz", round(unlist(clusterCrit::intCriteria(as.matrix(iris[, 1:4]), as.integer(K3$cluster), "Calinski_Harabasz")), 3))
} else kv("clusterCrit", "not installed: install.packages(\"clusterCrit\") to compare")
fig(function() plot(2:8, chk, type = "b", pch = 19, xlab = "Number of clusters k", ylab = "Calinski-Harabasz index",
                    main = "Calinski-Harabasz, iris"))

## ---- Save figures (never overwrite) ----
banner("Figures")
pdf.file = file.path(sess, "mag-05-figures.pdf")
if (file.exists(pdf.file)) pdf.file = sub("\\.pdf$", format(Sys.time(), "_%H%M%S.pdf"), pdf.file)
pdf(pdf.file, width = 11, height = 6); for (p in figs) replayPlot(p); invisible(dev.off())
kv("pages written", c(length(figs), "->", basename(pdf.file)))

## ---- Summary ----
banner("Summary")
kv("functions in mag", ls(mag))
kv("files in session folder", list.files(sess))