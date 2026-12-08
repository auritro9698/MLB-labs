# mag-01.R | MLB Exercise 01 (Data Processing) | Auritro Ghoshal (initials: mag)
rm(list = ls()); graphics.off(); invisible(gc()); cat("\014")
banner = function(x) cat("\n", strrep("=", 64), "\n ", x, "\n", strrep("=", 64), "\n", sep = "")
kv     = function(k, v) cat(sprintf("  %-34s %s\n", k, paste(v, collapse = " ")))

## ---- Task 0: working directory (Windows: C:\Users\<you>\MLB-labs\session-2024-04-10) ----
banner("Task 0 | Setup")
home = Sys.getenv("USERPROFILE", unset = path.expand("~"))   # USERPROFILE on Windows; ~ is Documents there
base = file.path(home, "MLB-labs")
sess = file.path(base, "session-2024-04-10")
dir.create(sess, recursive = TRUE, showWarnings = FALSE)
setwd(sess)
kv("working directory", normalizePath(getwd()))

## ---- environment holding all course functions ----
mag = new.env()

## ---- optional: mag$naintro, put NA's into prop of all numeric cells ----
mag$naintro = function(x, prop = 0.05) {
  num = if (is.data.frame(x)) which(sapply(x, is.numeric)) else seq_len(ncol(x))
  m = as.matrix(x[, num, drop = FALSE])
  m[sample(length(m), round(prop * length(m)))] = NA     # matrix indexed as vector: cells drawn over all columns
  x[, num] = m                                           # same class back, factor columns untouched
  x
}

## ---- Task 1: iris with exactly 5% NA ----
banner("Task 1 | iris with 5% NA")
set.seed(123)
data(iris)
na.iris = as.matrix(iris[, 1:4])                         # 150 x 4 = 600 numeric cells
n.na = round(0.05 * length(na.iris))                     # 30 cells
na.iris[sample(length(na.iris), n.na)] = NA
print(summary(na.iris))
na.df = data.frame(na.iris, Species = iris$Species)
write.table(na.df, "na-iris.tab", sep = "\t", quote = FALSE, row.names = FALSE)
kv("NA introduced / expected", c(sum(is.na(na.iris)), "/", n.na))
kv("NA per column", colSums(is.na(na.iris)))
kv("re-read na-iris.tab dim", dim(read.delim("na-iris.tab")))

## ---- Task 2: mag$impute (median, mean, rpart) ----
mag$impute = function(mt, mode = "median") {
  if (mode %in% c("median", "mean")) {
    f = if (mode == "median") median else mean
    for (i in seq_len(ncol(mt))) {
      if (!is.numeric(mt[, i])) next                     # skip factor columns of a data frame
      idx = which(is.na(mt[, i]))
      if (length(idx)) mt[idx, i] = f(mt[, i], na.rm = TRUE)
    }
  } else if (mode == "rpart") {
    if (!requireNamespace("rpart", quietly = TRUE)) stop("run install.packages('rpart') first")
    was.mat = is.matrix(mt)
    orig = as.data.frame(mt)                             # rpart needs a data frame
    out = orig
    for (cn in colnames(orig)) {
      if (!is.numeric(orig[[cn]])) next
      midx = which(is.na(orig[[cn]])); if (!length(midx)) next
      idx  = which(!is.na(orig[[cn]]))
      frm  = formula(paste0("`", cn, "` ~ ."))           # backticks protect odd column names
      mod  = rpart::rpart(frm, data = orig[idx, ])       # train on the original data: column order does not matter
      out[midx, cn] = predict(mod, newdata = orig[midx, ])  # NA predictors handled by rpart surrogate splits
    }
    mt = if (was.mat) as.matrix(out) else out
  } else {
    stop(paste("mode", mode, "not yet implemented"))
  }
  return(mt)
}

banner("Task 2 | Imputation")
true = as.matrix(iris[, 1:4]); miss = is.na(na.iris)
rmse = function(imp) sqrt(mean((imp[miss] - true[miss])^2))
imp.med = mag$impute(na.iris, "median")
imp.mea = mag$impute(na.iris, "mean")
imp.rp  = mag$impute(na.iris, "rpart")
imp.rpS = mag$impute(na.df, "rpart")                     # data frame incl. Species as predictor
kv("NA left (median/mean/rpart/rpart+Sp)", c(sum(is.na(imp.med)), sum(is.na(imp.mea)), sum(is.na(imp.rp)), sum(is.na(imp.rpS))))
kv("class kept (matrix / data.frame)", c(class(imp.rp)[1], class(imp.rpS)))
kv("RMSE vs true: median", round(rmse(imp.med), 3))
kv("RMSE vs true: mean", round(rmse(imp.mea), 3))
kv("RMSE vs true: rpart", round(rmse(imp.rp), 3))
kv("RMSE vs true: rpart + Species", round(rmse(as.matrix(imp.rpS[, 1:4])), 3))

## ---- Task 3 + homework: mag$norm (z, uv, fs, rz, spike) ----
# z  : (x - mean) / sd          uv : x / sd   (unit variance, no centring)
# fs : (x - min) / (max - min)  rz : (x - median) / MAD,  MAD = median(|x - median(x)|)
# spike: each sample column divided by median(measured spike / known spike amount)
mag$norm = function(data, mode = "z", spikes = NULL, spike.counts = NULL) {
  was.df = is.data.frame(data)
  num = if (was.df) which(sapply(data, is.numeric)) else seq_len(ncol(data))
  m = as.matrix(data[, num, drop = FALSE])               # NA's stay NA through every mode
  if (mode == "spike") {
    if (is.null(spikes) || is.null(spike.counts)) stop("Error: if mode is 'spike' spikes and spike.counts must be given")
    sp = as.matrix(spikes)
    if (ncol(sp) != ncol(m)) stop("spikes must have one column per sample column of data")
    fac = apply(sp, 2, function(s) median(s / spike.counts, na.rm = TRUE))
    m = sweep(m, 2, fac, "/")
  } else {
    f = switch(mode,
               z  = function(x) (x - mean(x, na.rm = TRUE)) / sd(x, na.rm = TRUE),
               uv = function(x) x / sd(x, na.rm = TRUE),
               fs = function(x) (x - min(x, na.rm = TRUE)) / diff(range(x, na.rm = TRUE)),
               rz = function(x) {
                 md = median(x, na.rm = TRUE)
                 MAD = median(abs(x - md), na.rm = TRUE)          # = mad(x, constant = 1)
                 if (MAD == 0) warning("MAD is 0 in a column, rz gives Inf/NaN there")
                 (x - md) / MAD
               },
               stop(paste("mode", mode, "not yet implemented")))
    m[] = apply(m, 2, f)                                 # m[] keeps dim and dimnames
  }
  if (was.df) { data[, num] = m; return(data) }          # factor columns returned unchanged
  m
}

banner("Task 3 | Normalisation")
z = mag$norm(na.iris, "z")
kv("z equals scale() (NA-aware)", isTRUE(all.equal(z, scale(na.iris), check.attributes = FALSE)))
kv("z col means ~0", round(colMeans(z, na.rm = TRUE), 10))
kv("uv col sd = 1", round(apply(mag$norm(na.iris, "uv"), 2, sd, na.rm = TRUE), 10))
kv("fs col range", round(range(mag$norm(na.iris, "fs"), na.rm = TRUE), 10))
rz = mag$norm(na.iris, "rz")
kv("rz col medians = 0", round(apply(rz, 2, median, na.rm = TRUE), 10))
kv("rz manual check col 1", isTRUE(all.equal(rz[, 1], (na.iris[, 1] - median(na.iris[, 1], na.rm = TRUE)) / mad(na.iris[, 1], constant = 1, na.rm = TRUE))))
zdf = mag$norm(na.df, "rz")
kv("data.frame in -> class out", class(zdf))
kv("Species untouched", identical(zdf$Species, na.df$Species))
kv("NA count unchanged", sum(is.na(rz)) == sum(is.na(na.iris)))
toy = matrix(c(10, 20, 30, 20, 40, 60), 3, dimnames = list(paste0("g", 1:3), c("s1", "s2")))
spk = matrix(c(1, 2, 2, 4), 2)                           # s2 measured twice as high for the same spike amount
kv("spike toy: s1 / s2 after norm", c(mag$norm(toy, "spike", spk, c(1, 2))[, 1], "/", mag$norm(toy, "spike", spk, c(1, 2))[, 2]))
kv("bad mode stops", inherits(try(mag$norm(na.iris, "xx"), silent = TRUE), "try-error"))

## ---- Task 4: backup MLB-labs to a dated zip in the home folder (never overwrites) ----
banner("Task 4 | Backup")
zipf = file.path(home, sprintf("MLB-labs-%s.zip", format(Sys.Date(), "%Y-%m-%d")))
if (file.exists(zipf)) zipf = sub("\\.zip$", format(Sys.time(), "_%H%M%S.zip"), zipf)
if (.Platform$OS.type == "windows") {
  ps = sprintf("Compress-Archive -Path '%s' -DestinationPath '%s'", normalizePath(base), zipf)
  system2("powershell", c("-NoProfile", "-Command", shQuote(ps, type = "cmd")))
} else { owd = setwd(home); zip(zipf, "MLB-labs", flags = "-rq"); setwd(owd) }
kv("zip written", c(file.exists(zipf), zipf))

## ---- summary ----
banner("Summary")
kv("functions in mag", ls(mag))
kv("files in session folder", list.files(sess))