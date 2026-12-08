# mag-02.R | MLB Exercise 02 (Distance Methods and MDS) | Auritro Ghoshal (initials: mag)
rm(list = ls()); graphics.off(); invisible(gc()); cat("\014")
banner = function(x) cat("\n", strrep("=", 64), "\n ", x, "\n", strrep("=", 64), "\n", sep = "")
kv     = function(k, v) cat(sprintf("  %-38s %s\n", k, paste(v, collapse = " ")))
if (!interactive()) { pdf(NULL); dev.control("enable") }      # Rscript only: allow plot recording
same = function(a, b) isTRUE(all.equal(as.vector(a), as.vector(b)))   # compare values, ignore dist call attribute
figs = list(); fig = function(draw) { draw(); figs[[length(figs) + 1]] <<- recordPlot() }  # show + keep for PDF

## ---- Setup: session folder ----
banner("Setup")
home = Sys.getenv("USERPROFILE", unset = path.expand("~"))
sess = file.path(home, "MLB-labs", "session-2024-04-17")
dir.create(sess, recursive = TRUE, showWarnings = FALSE); setwd(sess)
kv("working directory", normalizePath(getwd()))
mag = new.env()

## ---- Task 4 first: mag$dist (needed by mds.plot) ----
# correlation distance d = 1 - (r + 1) / 2 : r = 1 -> 0, r = 0 -> 0.5, r = -1 -> 1 (anticorrelated = maximally distant)
# sts (homework): Moeller-Levet short time series distance, Euclidean distance between slope vectors
#   d(p,q) = sqrt( sum_k ( (q[k+1]-q[k]) / (t[k+1]-t[k]) - (p[k+1]-p[k]) / (t[k+1]-t[k]) )^2 )
mag$dist = function(x, method = "euclidean", time = NULL, ...) {
  x = as.matrix(x)
  if (method %in% c("pearson", "spearman", "kendall")) {
    r = cor(t(x), method = method, use = "pairwise.complete.obs")   # rows are the objects, so transpose for cor
    as.dist(1 - (r + 1) / 2)
  } else if (method == "sts") {
    if (is.null(time) || length(time) != ncol(x)) stop("sts needs time with one value per column of x")
    o = order(time); x = x[, o, drop = FALSE]; time = time[o]  # slopes need time-sorted columns
    slopes = sweep(t(apply(x, 1, diff)), 2, diff(time), "/")    # rows: objects, cols: interval slopes
    if (ncol(x) == 2) slopes = t(slopes)                         # apply drops dims for a single interval
    rownames(slopes) = rownames(x)
    stats::dist(slopes)
  } else {
    stats::dist(x, method = method, ...)                         # euclidean, manhattan, canberra, ...
  }
}

## ---- Task 1C: mag$mds.plot ----
mag$mds.plot = function(x, fun = "cmdscale", dist = "euclidean", col = "black", plot = TRUE,
                        pch = 19, names = FALSE, ...) {
  x = as.matrix(x)
  grid = expand.grid(dist = dist, fun = fun, stringsAsFactors = FALSE)   # every fun x dist combination
  if (plot && nrow(grid) > 1) { op = par(mfrow = n2mfrow(nrow(grid))); on.exit(par(op)) }
  res = list()
  for (i in seq_len(nrow(grid))) {
    f = grid$fun[i]; dm = grid$dist[i]
    d = mag$dist(x, method = dm)
    if (f == "sammon") {
      if (any(d == 0, na.rm = TRUE)) d = mag$dist(jitter(x), method = dm)   # sammon stops on zero distances
      xy = MASS::sammon(d, trace = FALSE)$points                           # sammon returns a list
    } else if (f == "cmdscale") {
      xy = cmdscale(d, k = 2)                                              # cmdscale returns the matrix
    } else stop(paste("fun", f, "not implemented, use cmdscale or sammon"))
    rownames(xy) = rownames(x); colnames(xy) = c("Dim1", "Dim2")
    if (plot) {
      lim = apply(xy, 2, extendrange, f = if (names) 0.25 else 0.04)   # room for text labels
      plot(xy, type = if (names) "n" else "p", col = col, pch = pch, main = paste(f, dm),
           xlab = "Dimension 1", ylab = "Dimension 2", xlim = lim[, 1], ylim = lim[, 2], ...)
      if (names) text(xy, labels = rownames(x), col = col, ...)
    }
    res[[paste(f, dm, sep = "-")]] = xy
  }
  invisible(if (length(res) == 1) res[[1]] else res)
}

## ---- Task 1A: data preparation ----
# Problem: ranges differ (Petal.Width 0.1-2.5, Sepal.Length 4.3-7.9), so large-range variables dominate
# Euclidean distance. z-score gives every variable mean 0 and sd 1.
banner("Task 1A | iris and z-score")
data(iris)
print(summary(iris))
iris.norm = as.data.frame(scale(iris[, 1:4]))                 # same as mag$norm(iris[,1:4], "z") from mag-01.R
print(summary(iris.norm))
kv("raw sd per variable", round(apply(iris[, 1:4], 2, sd), 2))
kv("z sd per variable", round(apply(iris.norm, 2, sd), 2))
sp.col = as.numeric(iris$Species) + 1                         # 2 red, 3 green, 4 blue

## ---- Task 1B: plain cmdscale plot ----
banner("Task 1B | cmdscale")
xy = cmdscale(dist(iris.norm))                                # 150 x 2 coordinate matrix
kv("cmdscale output", c(class(xy)[1], dim(xy)))
fig(function() {
  plot(xy, col = sp.col, pch = 19, main = "iris MDS", xlab = "Dimension 1", ylab = "Dimension 2")
  legend("topright", levels(iris$Species), col = 2:4, pch = 19, bty = "n")
})

## ---- Task 1C: function calls ----
banner("Task 1C | mag$mds.plot")
fig(function() mag$mds.plot(iris.norm, col = sp.col, dist = c("canberra", "euclidean")))
fig(function() res <<- mag$mds.plot(iris.norm, col = sp.col, fun = c("cmdscale", "sammon"), dist = c("euclidean", "manhattan")))
kv("multiplot returns", names(res))
kv("duplicate rows in iris (sammon jitter)", sum(duplicated(iris.norm)))

## ---- Task 2: transposed data, variables as points ----
banner("Task 2 | transposed iris")
iris.t = t(iris.norm)                                         # 4 variables x 150 samples
var.col = ifelse(grepl("^Sepal", rownames(iris.t)), "red", "blue")
fig(function() mag$mds.plot(iris.t, names = TRUE, col = var.col, dist = c("euclidean", "pearson")))
kv("closest variable pair (euclidean)", {d = as.matrix(dist(iris.t)); diag(d) = Inf; rownames(which(d == min(d), arr.ind = TRUE))})

## ---- Task 3: SNHA on mtcars ----
banner("Task 3 | SNHA")
if (!requireNamespace("snha", quietly = TRUE)) try(install.packages("snha"))
if (requireNamespace("snha", quietly = TRUE)) {
  library(snha)
  sn = snha(mtcars)
  fig(function() plot(sn))                                    # default layout: circle
  fig(function() plot(sn, layout = "sam"))
  fig(function() plot(sn, layout = "circle"))
  if (FALSE) plot(sn, layout = "sam", interactive = TRUE)     # set TRUE by hand: click node, then click new position
  kv("objects in sn", ls(sn))                                 # chains, data, p.values, probabilities, sigma, theta
  kv("edges found (theta)", sum(sn$theta[upper.tri(sn$theta)] > 0))
  e = which(upper.tri(sn$theta) & sn$theta > 0, arr.ind = TRUE)
  for (k in seq_len(nrow(e))) kv(paste(rownames(sn$theta)[e[k, 1]], "--", colnames(sn$theta)[e[k, 2]]),
                                 sprintf("r = %.2f", sn$sigma[e[k, 1], e[k, 2]]))
} else kv("snha", "not installed, section skipped")

## ---- Task 4: correlation distances and normalisation ----
banner("Task 4 | mag$dist checks and normalisation effect")
iris4 = as.matrix(iris[, 1:4])
kv("euclidean identical to stats::dist", same(mag$dist(iris4), dist(iris4)))
kv("canberra identical to stats::dist", same(mag$dist(iris4, "canberra"), dist(iris4, "canberra")))
toy = rbind(a = 1:5, b = (1:5) * 2, c = 5:1)
kv("toy pearson d(a,b) d(a,c) (exp 0 1)", round(as.matrix(mag$dist(toy, "pearson"))[1, 2:3], 3))
for (m in c("pearson", "spearman")) {
  kv(paste(m, "mean d raw / z-score"), round(c(mean(mag$dist(iris4, m)), mean(mag$dist(iris.norm, m))), 3))
}
# row-wise checks: Pearson ignores linear rescaling of a row, Spearman ignores any monotone change of a row
rowz = t(scale(t(iris4)))
kv("pearson unchanged by row z-score", same(mag$dist(iris4, "pearson"), mag$dist(rowz, "pearson")))
kv("spearman unchanged by log2", same(mag$dist(iris4, "spearman"), mag$dist(log2(iris4), "spearman")))
kv("pearson changed by log2", !same(mag$dist(iris4, "pearson"), mag$dist(log2(iris4), "pearson")))
fig(function() {
  op = par(mfrow = c(2, 2)); on.exit(par(op))
  for (m in c("pearson", "spearman")) {
    mag$mds.plot(iris4, dist = m, col = sp.col); title(sub = "raw")
    mag$mds.plot(iris.norm, dist = m, col = sp.col); title(sub = "z-score")
  }
})
# Explanation: correlation between two flowers is taken across their 4 values. Raw, every flower has nearly
# the same profile shape (Sepal.Length largest, Petal.Width smallest), so r is close to 1 for all pairs
# (mean d 0.07): setosa still splits off, but on a tiny scale. Column z-score removes the scale
# differences between variables, so a profile shows where a flower sits relative to the average flower,
# distances spread out (mean d 0.48) and the species separate along an arc.
# Spearman ranks the 4 values inside each flower: only 4! = 24 rank patterns exist, so many flowers get
# identical profiles and overlap. Raw, almost all flowers share one or two patterns (two tight clusters);
# column z-score reorders the within-flower ranks, so it changes Spearman too.
# Row-wise changes do not matter: Pearson ignores a linear rescaling of a row, Spearman ignores any monotone
# transformation applied to all values (log2 keeps within-row ranks), see checks above.

## ---- Homework: sts distance ----
banner("Homework | sts distance")
ct.file = file.path(sess, "color-time.tab")                   # put the Moodle file here
coltime = if (file.exists(ct.file)) read.table(ct.file, header = TRUE) else
  data.frame(black = c(6, 7, 4, 1, 0.5, 3), green = c(8, 16, 12, 11, 10, 15), blue = c(3, 6, 4.8, 4.6, 4.4, 6),
             red = c(5, 6, 5.5, 4.7, 4.5, 4.2), orange = c(10, 14, 13, 8, 7, 5), time = c(1, 3, 10, 20, 30, 40))
kv("data source", if (file.exists(ct.file)) "color-time.tab" else "first 6 rows from the exercise hint")
d.sts = mag$dist(t(coltime[, 1:5]), method = "sts", time = coltime[, 6])
print(round(d.sts, 3))
p = coltime$black; q = coltime$green; tt = coltime$time      # manual check of one pair
kv("manual black-green sts", round(sqrt(sum((diff(q) / diff(tt) - diff(p) / diff(tt))^2)), 3))
set.seed(42); sh = sample(nrow(coltime)); sh.vals = coltime[sh, 1:5]   # values shuffled, time axis kept
kv("euclidean unchanged by shuffle", same(dist(t(coltime[, 1:5])), dist(t(sh.vals))))
kv("sts changed by shuffle", !same(d.sts, mag$dist(t(sh.vals), "sts", time = coltime[, 6])))
fig(function() {
  matplot(coltime$time, coltime[, 1:5], type = "b", pch = 19, lty = 1, col = names(coltime)[1:5],
          xlab = "Time (min)", ylab = "Value", main = "color-time")
})

## ---- Save figures (never overwrite) ----
banner("Figures")
pdf.file = file.path(sess, "mag-02-figures.pdf")
if (file.exists(pdf.file)) pdf.file = sub("\\.pdf$", format(Sys.time(), "_%H%M%S.pdf"), pdf.file)
pdf(pdf.file, width = 8, height = 8); for (p in figs) replayPlot(p); invisible(dev.off())
kv("pages written", c(length(figs), "->", basename(pdf.file)))

## ---- Summary ----
banner("Summary")
kv("functions in mag", ls(mag))
kv("files in session folder", list.files(sess))