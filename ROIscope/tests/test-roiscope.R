# Checks the window scores against direct calculations on a simulated section.
library(ROIscope)

cells <- example_section()
w <- score_windows(cells)
ok <- which(w$eligible)
inside <- function(i, d = w) abs(cells$x - d$x[i]) <= 500 & abs(cells$y - d$y[i]) <= 500

# counts, composition and diversity
for (i in ok[c(1, 50, 200)]) stopifnot(w$D[i] == sum(inside(i)))
i <- ok[10]
lev <- sort(unique(cells$cell_type))
p <- as.numeric(table(factor(cells$cell_type[inside(i)], lev))) / sum(inside(i))
q <- as.numeric(table(factor(cells$cell_type, lev))) / nrow(cells)
m <- (p + q) / 2
jsd <- sum(p[p > 0] * log(p[p > 0] / m[p > 0])) / 2 + sum(q * log(q / m)) / 2
stopifnot(all.equal(w$Rmol[i], -jsd), all.equal(w$Bmol[i], -sum(p[p > 0] * log(p[p > 0]))))

# pathway objectives
set.seed(2)
pw <- matrix(runif(nrow(cells) * 3), ncol = 3, dimnames = list(NULL, c("a", "b", "c")))
pw[, 2] <- pw[, 2] + cells$x / 4000
wp <- score_windows(cells, pathways = pw)
i <- which(wp$eligible)[25]
r <- cor(pw[inside(i, wp), ]) + diag(1e-8, 3)
stopifnot(all.equal(wp$Imol[i], as.numeric(determinant(r)$modulus), tolerance = 1e-6),
          all.equal(wp$Amol_b[i], mean(pw[inside(i, wp), 2])))

# eligibility
stopifnot(all(is.na(w$Rmol[!w$eligible])), all(w$D[ok] >= 30), all(w$coverage[ok] == 1))

# selection
stopifnot(select_roi(w, "D")$D == max(w$D[ok]))
roi <- select_roi(w, "Rmol")
stopifnot(roi$x > 1200, roi$x < 2800)          # the mixed middle of the section
s <- cbind(ROIscope:::rescale01(w$Rmol[ok]), ROIscope:::rescale01(w$Bmol[ok]))
stopifnot(all.equal(select_roi(w, c("Rmol", "Bmol"))$distance_to_ideal,
                    min(sqrt(rowSums((1 - s)^2)))))
a <- select_roi(w, c("Rmol", "Bmol"), weights = c(1, 0))
stopifnot(a$x == roi$x, a$y == roi$y)
stopifnot(inherits(try(select_roi(w, "Imol"), silent = TRUE), "try-error"))
stopifnot(length(gene_programs()) == 16)
cat("all checks passed\n")
