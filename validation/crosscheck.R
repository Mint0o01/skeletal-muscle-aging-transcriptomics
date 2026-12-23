# Independent base R cross-check starting from the GEO matrix and Python's
# accepted probe IDs. Run in the project root after python -m aging.run.
options(stringsAsFactors = FALSE)
path <- "data/raw/GSE25941_series_matrix.txt.gz"
fh <- gzfile(path, open = "rt")
hdr <- readLines(fh, n = 250)
close(fh)
offset <- match("!series_matrix_table_begin", hdr)
stopifnot(!is.na(offset))
raw <- read.delim(gzfile(path), skip = offset, nrows = 54675, row.names = 1,
                  check.names = FALSE, na.strings = character())
map <- read.csv("results/probe_map.csv", na.strings = character())
s <- read.csv("data/cohort.csv")
s <- s[match(colnames(raw), s$gsm), ]
stopifnot(identical(s$gsm, colnames(raw)), length(unique(s$participant)) == 36)
x <- model.matrix(~ I(age_group == "Old") + I(sex == "M"), data = s)
idx <- match(map[[1]], rownames(raw))
stopifnot(!anyNA(idx))
z <- log2(1 + as.matrix(raw[idx, ]))
groups <- split(seq_len(nrow(z)), map$gene)
y <- vapply(groups, function(i) {
  if (length(i) == 1) return(z[i, ])
  apply(z[i, , drop = FALSE], 2, median)
}, numeric(36))
fit <- lm.fit(x, y)
effect <- fit$coefficients[2, ]
se <- sqrt(colSums(fit$residuals^2) / fit$df.residual * solve(crossprod(x))[2, 2])
p <- 2 * pt(-abs(effect / se), df = fit$df.residual)
q <- p.adjust(p, method = "BH")
ref <- read.csv("results/genes.csv", row.names = 1, na.strings = character())
stopifnot(setequal(names(effect), rownames(ref)))
ref <- ref[names(effect), ]
delta <- c(effect = max(abs(effect - ref$effect)), p = max(abs(p - ref$p)),
           q = max(abs(q - ref$q)))
stopifnot(all(delta < 1e-9), all((q < 0.05) == (ref$q < 0.05)))
write.csv(data.frame(R_version = as.character(getRversion()), genes = length(p),
                     hits = sum(q < .05), max_effect_error = unname(delta[1]),
                     max_p_error = unname(delta[2]), max_q_error = unname(delta[3])),
          "results/r_crosscheck.csv", row.names = FALSE)
print(delta)
