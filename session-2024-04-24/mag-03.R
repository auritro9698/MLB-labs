# mag-03.R | MLB Exercise 03 (Hierarchical Clustering) | Auritro Ghoshal (initials: mag)
rm(list = ls()); graphics.off(); invisible(gc()); cat("\014")
banner = function(x) cat("\n", strrep("=", 64), "\n ", x, "\n", strrep("=", 64), "\n", sep = "")
kv     = function(k, v) cat(sprintf("  %-38s %s\n", k, paste(v, collapse = " ")))
if (!interactive()) { pdf(NULL); dev.control("enable") }      # Rscript only: allow plot recording
figs = list(); fig = function(draw) { draw(); figs[[length(figs) + 1]] <<- recordPlot() }  # show + keep for PDF
library(cluster)                                              # agnes, diana (ships with R)

## ---- Setup: session folder and data ----
banner("Setup")
home = Sys.getenv("USERPROFILE", unset = path.expand("~"))
sess = file.path(home, "MLB-labs", "session-2024-04-24")
dir.create(sess, recursive = TRUE, showWarnings = FALSE); setwd(sess)
kv("working directory", normalizePath(getwd()))
mag = new.env()

## ---- Functions ----
# correlation distance d = (1 - r) / 2, identical to 1 - (r + 1) / 2 from Exercise 02 (r = 1 -> 0, r = -1 -> 1)
mag$dist = function(x, method = "euclidean", ...) {
  x = as.matrix(x)
  if (method %in% c("pearson", "spearman", "kendall")) {
    as.dist((1 - cor(t(x), method = method, use = "pairwise.complete.obs")) / 2)   # rows are the objects
  } else stats::dist(x, method = method, ...)
}

# Task 2: 2x2 panel, row 1 MDS, row 2 clustering; columns Euclidean and Spearman distance
mag$mdsclusplot = function(x, cluster.method = "complete", scale = TRUE, agnes.method = "complete", cex = 0.7) {
  x = as.matrix(x)
  xs = if (scale) base::scale(x) else x                        # z-score columns before both distances
  D = list(mag$dist(xs, "euclidean"), mag$dist(xs, "spearman"))
  names(D) = c(if (scale) "Euclidean (scaled)" else "Euclidean", if (scale) "Spearman (scaled)" else "Spearman")
  op = par(mfrow = c(2, 2), oma = c(0, 2.5, 0, 0), mar = c(4, 4, 3, 1)); on.exit(par(op))
  for (n in names(D)) {                                        # row 1: MDS with labels
    xy = cmdscale(D[[n]]); lim = apply(xy, 2, extendrange, f = 0.12)
    plot(xy, type = "n", main = n, xlab = "Dimension 1", ylab = "Dimension 2", xlim = lim[, 1], ylim = lim[, 2])
    text(xy, labels = rownames(x), cex = cex)
  }
  cl = list()
  for (n in names(D)) {                                        # row 2: dendrograms, no title
    cl[[n]] = switch(cluster.method,
                     agnes = cluster::agnes(D[[n]], method = agnes.method),
                     diana = cluster::diana(D[[n]]),
                     hclust(D[[n]], method = cluster.method))
    if (inherits(cl[[n]], "hclust")) plot(cl[[n]], main = "", sub = "", xlab = "", cex = cex)
    else plot(cl[[n]], which.plots = 2, main = "", sub = "", xlab = "", cex = cex)   # which.plots = 2: no banner
  }
  mtext(c("MDS", "Clustering"), side = 2, outer = TRUE, at = c(0.75, 0.25), line = 0.8, font = 2)
  invisible(cl)
}

# Homework 3: agglomerative coefficient with bootstrap CI and randomisation test
# ac    : agnes AC of the real data
# acci  : 95% CI of the mean AC over 100 bootstrap samples of the rows (one sample t.test)
# rac   : mean AC over n.rand column-wise randomisations
# d     : Cohen's d = (ac - mean(rac.values)) / sd(rac.values)
# p.value: one sample t.test of the randomised ACs against mu = ac
mag$clusterAC = function(x, dist.method = "euclidean", cluster.method = "complete", n.rand = 10) {
  x = base::scale(as.matrix(x))                               # z-score as in Task 1
  acf = function(m) cluster::agnes(mag$dist(m, dist.method), method = cluster.method)$ac
  ac = acf(x)
  boot = replicate(100, acf(x[sample(nrow(x), replace = TRUE), ]))
  racs = replicate(n.rand, acf(apply(x, 2, sample)))          # values stay inside their column
  list(ac = ac, acci = as.vector(t.test(boot)$conf.int), rac = mean(racs),
       d = (ac - mean(racs)) / sd(racs), p.value = t.test(racs, mu = ac)$p.value)
}

## ---- Task 1: load data, distances, 2x2 MDS + clustering ----
banner("Task 1 | data and distances")
f = file.path(sess, "fraumeni.tab")                           # put the Moodle file here
if (file.exists(f)) {
  raw = read.table(f, header = TRUE)
  if (!is.numeric(raw[[1]])) { rownames(raw) = raw[[1]]; raw = raw[-1] }   # state column -> rownames
  src = "fraumeni.tab"
} else { raw = USArrests; src = "USArrests stand-in (fraumeni.tab not found)" }
cancer = as.matrix(raw)
kv("data source", src)
kv("dimension (states x variables)", dim(cancer))
kv("variables", colnames(cancer))
kv("column sd (raw)", round(apply(cancer, 2, sd), 1))
Deuc = dist(scale(cancer))
Dspe = mag$dist(scale(cancer), "spearman")
kv("Deuc / Dspe range", c(round(range(Deuc), 2), "/", round(range(Dspe), 3)))
fig(function() {
  op = par(mfrow = c(2, 2), oma = c(0, 2.5, 0, 0), mar = c(4, 4, 3, 1)); on.exit(par(op))
  for (k in 1:2) {
    D = list(Deuc, Dspe)[[k]]; xy = cmdscale(D); lim = apply(xy, 2, extendrange, f = 0.12)
    plot(xy, type = "n", main = c("Euclidean (scaled)", "Spearman")[k], xlab = "Dimension 1", ylab = "Dimension 2",
         xlim = lim[, 1], ylim = lim[, 2])
    text(xy, labels = rownames(cancer), cex = 0.7)
  }
  plot(hclust(Deuc, "complete"), main = "", sub = "", xlab = "", cex = 0.7)
  plot(hclust(Dspe, "complete"), main = "", sub = "", xlab = "", cex = 0.7)
  mtext(c("MDS", "Clustering"), side = 2, outer = TRUE, at = c(0.75, 0.25), line = 0.8, font = 2)
})

## ---- Task 2: function calls, states and variables ----
banner("Task 2 | mag$mdsclusplot")
for (m in c("complete", "agnes", "diana")) fig(function() mag$mdsclusplot(cancer, cluster.method = m))
fig(function() mag$mdsclusplot(t(cancer), scale = FALSE))            # variables, raw values
fig(function() mag$mdsclusplot(t(scale(cancer)), scale = FALSE))     # variables, z-scored per variable
d.raw = as.matrix(dist(t(cancer))); d.sc = as.matrix(dist(t(scale(cancer))))
kv("largest-sd variable (raw)", names(which.max(apply(cancer, 2, sd))))
kv("raw: share of distance sum from it", round(sum(d.raw[which.max(apply(cancer, 2, sd)), ]) / (sum(d.raw) / 2), 2))
kv("spearman variables raw == scaled", isTRUE(all.equal(as.vector(mag$dist(t(cancer), "spearman")),
                                                        as.vector(mag$dist(t(scale(cancer)), "spearman")))))
# Raw: the variable with by far the largest values sits far from all others and the rest collapse together,
# Euclidean distance only measures magnitude. Scaled: variables group by how they co-vary across states.
# Spearman between variables is unchanged by scaling because z-score is a monotone change of each variable.

## ---- Task 3: real vs column-randomised data ----
banner("Task 3 | real vs randomised")
set.seed(123)
cancer.rand = cancer
for (j in seq_len(ncol(cancer))) cancer.rand[, j] = sample(cancer[, j])   # values stay in their variable
kv("column means kept", isTRUE(all.equal(colMeans(cancer), colMeans(cancer.rand))))
coef = sapply(list(real = cancer, rand = cancer.rand), function(m) {
  D = dist(scale(m)); c(ac = agnes(D, method = "complete")$ac, dc = diana(D)$dc)
})
print(round(coef, 3))
for (m in c("agnes", "diana")) {
  fig(function() mag$mdsclusplot(cancer, cluster.method = m))
  fig(function() mag$mdsclusplot(cancer.rand, cluster.method = m))
}
# Randomising each column keeps every variable's distribution but destroys the correlation between variables.
# Real data: the dendrogram has long inner branches with tight groups (high AC/DC). Randomised data: states
# merge at more even heights, no clear groups, and AC/DC drop. Compare the real and rand columns above.

## ---- Homework 3: mag$clusterAC ----
banner("Homework 3 | mag$clusterAC")
set.seed(123)
res = mag$clusterAC(cancer, n.rand = 10)
kv("ac", round(res$ac, 3)); kv("acci (bootstrap mean)", round(res$acci, 3))
kv("rac", round(res$rac, 3)); kv("Cohen's d", round(res$d, 2)); kv("p.value", signif(res$p.value, 3))
kv("ac matches Task 3 agnes", isTRUE(all.equal(res$ac, coef["ac", "real"])))
set.seed(123)
res.r = mag$clusterAC(cancer.rand, n.rand = 10)
kv("randomised input: d / p", c(round(res.r$d, 2), "/", signif(res.r$p.value, 3)))
# Why the bootstrap CI sits above the real ac: sampling rows with replacement duplicates about 37% of
# them. Duplicates merge at height 0, which drives their m(i) to 0 and pushes AC towards 1. AC also rises
# with the number of objects. The bootstrap therefore estimates a biased AC, not the AC of the real data.

## ---- Save figures (never overwrite) ----
banner("Figures")
pdf.file = file.path(sess, "mag-03-figures.pdf")
if (file.exists(pdf.file)) pdf.file = sub("\\.pdf$", format(Sys.time(), "_%H%M%S.pdf"), pdf.file)
pdf(pdf.file, width = 10, height = 9); for (p in figs) replayPlot(p); invisible(dev.off())
kv("pages written", c(length(figs), "->", basename(pdf.file)))

## ---- Summary ----
banner("Summary")
kv("functions in mag", ls(mag))
kv("AC real / rand", round(coef["ac", ], 3))
kv("DC real / rand", round(coef["dc", ], 3))
kv("files in session folder", list.files(sess))