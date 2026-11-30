# Trochalopteron subunicolor: is the differentiation between the periods (Hudson's FST of about 0.01 with errors
# and damage modelled) a matter of time or of place?
#
# Input: results/TRSU_pairwise/<bird a>__<bird b>.blocks.sfs, the joint spectrum of two birds (3 x 3, one line
#   a block of 20 million sites; realSFS on the per-bird site allele frequency likelihoods of the step with errors
#   and damage modelled, whole reads, every bird at its own depth), and Liu2026_tableS1.tsv for where and when
#   each bird was collected.
# Output: results/TRSU_pairwise_distances.tsv (one row a pair) and the summaries printed below.
#
# Run from anywhere:  Rscript trsu_pairwise_distances.R

suppressPackageStartupMessages({library(dplyr); library(tidyr); library(readr)})
options(width = 200)
this_file <- sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))
root <- if (length(this_file)) normalizePath(file.path(dirname(this_file), "..", "..")) else getwd()

birds <- read_tsv(file.path(root, "Liu2026_tableS1.tsv"), show_col_types = FALSE) |>
  filter(species == "Trochalopteron subunicolor") |>
  transmute(bird = voucher, period, year, latitude, longitude,
            place = ifelse(latitude > 27, "north", "south"))   # 27.2 to 27.7 N against 26.0 N

# probability that an allele drawn from bird a differs from one drawn from bird b, for each cell of the 3 x 3
# spectrum (copies of the non-reference allele in a = row, in b = column; rows first in the file)
differ <- outer(0:2, 0:2, function(i, j) (i / 2) * (1 - j / 2) + (1 - i / 2) * (j / 2))
het_a <- outer(0:2, 0:2, function(i, j) as.numeric(i == 1))
het_b <- outer(0:2, 0:2, function(i, j) as.numeric(j == 1))

one_pair <- function(file) {
  names <- strsplit(sub("\\.blocks\\.sfs$", "", basename(file)), "__")[[1]]
  blocks <- as.matrix(read.table(file))                       # one row a block, 9 columns
  cells <- function(weights) as.vector(blocks %*% as.vector(t(weights)))   # per block: sum of weight x sites
  sites <- rowSums(blocks); d <- cells(differ); ha <- cells(het_a); hb <- cells(het_b)
  estimate <- function(keep) c(dxy = sum(d[keep]) / sum(sites[keep]), h_a = sum(ha[keep]) / sum(sites[keep]),
                               h_b = sum(hb[keep]) / sum(sites[keep]))
  all <- estimate(TRUE)
  # block jackknife of dxy and of the excess over the mean heterozygosity of the two birds
  n <- nrow(blocks)
  left_out <- t(sapply(seq_len(n), function(k) { e <- estimate(-k); c(e["dxy"], excess = unname(e["dxy"] - (e["h_a"] + e["h_b"]) / 2)) }))
  se <- sqrt((n - 1) / n * colSums(sweep(left_out, 2, colMeans(left_out))^2))
  tibble(a = names[1], b = names[2], sites = sum(sites), blocks = n, h_a = all["h_a"], h_b = all["h_b"],
         dxy = all["dxy"], dxy_se = se[1], excess = all["dxy"] - (all["h_a"] + all["h_b"]) / 2, excess_se = se[2])
}

haversine <- function(la1, lo1, la2, lo2) { r <- pi / 180
  2 * 6371 * asin(sqrt(sin((la2 - la1) * r / 2)^2 + cos(la1 * r) * cos(la2 * r) * sin((lo2 - lo1) * r / 2)^2)) }

pairs <- bind_rows(lapply(list.files(file.path(root, "results", "TRSU_pairwise"), "\\.blocks\\.sfs$", full.names = TRUE), one_pair)) |>
  left_join(rename_with(birds, ~paste0(.x, "_a")), by = c("a" = "bird_a")) |>
  left_join(rename_with(birds, ~paste0(.x, "_b")), by = c("b" = "bird_b")) |>
  mutate(km = haversine(latitude_a, longitude_a, latitude_b, longitude_b),
         periods = ifelse(period_a == period_b, paste("both", period_a), "historical x modern"),
         same_period = period_a == period_b, same_place = place_a == place_b,
         historical_birds = (period_a == "historical") + (period_b == "historical"))
write_tsv(pairs, file.path(root, "results", "TRSU_pairwise_distances.tsv"))

cat("Pairs:", nrow(pairs), " sites a pair:", round(min(pairs$sites) / 1e6), "to", round(max(pairs$sites) / 1e6), "million\n")

cat("\n== heterozygosity of each bird (mean over its 9 pairs), x 1e-3\n")
print(as.data.frame(bind_rows(transmute(pairs, bird = a, h = h_a), transmute(pairs, bird = b, h = h_b)) |> group_by(bird) |>
  summarise(h = round(mean(h) * 1e3, 3), range = round(diff(range(h)) * 1e3, 3)) |> left_join(birds, by = "bird") |>
  arrange(period, desc(latitude)) |> select(bird, period, place, latitude, h, range)))

cat("\n== dxy of every pair, x 1e-3 (birds ordered by period, then north to south)\n")
order_birds <- birds |> arrange(period, desc(latitude)) |> pull(bird)
m <- matrix(NA, 10, 10, dimnames = list(order_birds, order_birds))
for (k in seq_len(nrow(pairs))) m[pairs$a[k], pairs$b[k]] <- m[pairs$b[k], pairs$a[k]] <- pairs$dxy[k] * 1e3
label <- with(birds[match(order_birds, birds$bird), ], paste0(substr(period, 1, 1), toupper(substr(place, 1, 1)), " ", sub("KIZ_", "", bird)))
dimnames(m) <- list(label, sub("^.. ", "", label)); print(round(m, 3), na.print = "")

cat("\n== the excess of dxy over the mean heterozygosity of the two birds, x 1e-5 (zero for two unrelated birds of one population)\n")
m[] <- NA; dimnames(m) <- list(order_birds, order_birds)
for (k in seq_len(nrow(pairs))) m[pairs$a[k], pairs$b[k]] <- m[pairs$b[k], pairs$a[k]] <- pairs$excess[k] * 1e5
dimnames(m) <- list(label, sub("^.. ", "", label)); print(round(m, 1), na.print = "")
cat("jackknife standard error of the excess of a pair, x 1e-5: median", round(median(pairs$excess_se) * 1e5, 2), " largest", round(max(pairs$excess_se) * 1e5, 2), "\n")

cat("\n== by kind of pair\n")
print(as.data.frame(pairs |> group_by(periods, same_place) |>
  summarise(pairs = n(), km = round(mean(km)), dxy_e3 = round(mean(dxy) * 1e3, 3), excess_e5 = round(mean(excess) * 1e5, 2),
            excess_min = round(min(excess) * 1e5, 2), excess_max = round(max(excess) * 1e5, 2), .groups = "drop")))

cat("\n== the excess explained by period and by place (least squares over the 45 pairs; the pairs share birds, so the\n   standard errors are too small and only the sizes of the effects are to be read)\n")
fit <- lm(I(excess * 1e5) ~ I(!same_period) + I(!same_place), data = pairs)
print(round(coef(summary(fit))[, 1:2], 2))
cat("with distance in place of north/south (per 100 km):\n")
print(round(coef(summary(lm(I(excess * 1e5) ~ I(!same_period) + I(km / 100), data = pairs)))[, 1:2], 2))

# ---------------------------------------------------------------- relatives
# R0, R1 and KING-robust kinship from the joint spectrum of two birds (Waples, Albrechtsen & Moltke 2019, Mol. Ecol.
# 28:35): cells A to I of the 3 x 3 spectrum, row by row. Unrelated birds have a kinship near 0; parent and
# offspring or full siblings 0.25, and only full siblings have sites where the two share no allele (R0 > 0).
spectrum_dir <- file.path(root, "results", "TRSU_pairwise")
kin <- bind_rows(lapply(list.files(spectrum_dir, "\\.blocks\\.sfs$", full.names = TRUE), function(file) {
  s <- colSums(as.matrix(read.table(file))); names <- strsplit(sub("\\.blocks\\.sfs$", "", basename(file)), "__")[[1]]
  tibble(a = names[1], b = names[2], R0 = (s[3] + s[7]) / s[5], R1 = s[5] / (s[2] + s[4] + s[6] + s[8]),
         kinship = (s[5] - 2 * (s[3] + s[7])) / (s[2] + s[4] + s[6] + s[8] + 2 * s[5])) })) |> arrange(desc(kinship))
cat("\n== kinship of the pairs, highest first\n"); print(as.data.frame(mutate(head(kin, 8), across(R0:kinship, ~round(.x, 3)))))
cat("the other pairs: kinship", round(min(kin$kinship), 3), "to", round(sort(kin$kinship, decreasing = TRUE)[2], 3), "\n")

# ---------------------------------------------------------------- FST between the periods, rebuilt from the pairs
# Diversity within a period: all pairs of chromosomes of its birds, the two of one bird (its heterozygosity)
# and one of each of two birds (their dxy, four pairs of chromosomes a pair of birds). Between: dxy of the
# pairs of one historical and one modern bird. FST = 1 - mean within / between (Hudson).
rebuilt_fst <- function(drop = character()) {
  x <- filter(pairs, !a %in% drop, !b %in% drop)
  h <- bind_rows(transmute(pairs, bird = a, period = period_a, h = h_a), transmute(pairs, bird = b, period = period_b, h = h_b)) |>
    filter(!bird %in% drop) |> group_by(bird, period) |> summarise(h = mean(h), .groups = "drop")
  within <- sapply(c("historical", "modern"), function(p) { hh <- h$h[h$period == p]; d <- x$dxy[x$period_a == p & x$period_b == p]
    (sum(hh) + 4 * sum(d)) / (length(hh) + 4 * length(d)) })
  between <- mean(x$dxy[x$period_a != x$period_b])
  c(within_historical = within[[1]] * 1e3, within_modern = within[[2]] * 1e3, between = between * 1e3, fst = 1 - mean(within) / between)
}
closest <- kin[1, ]
cat("\n== FST between the periods rebuilt from the pairs (diversities x 1e-3), with all birds and without one of the closest pair\n")
print(round(rbind(all_birds = rebuilt_fst(), rebuilt_fst(closest$a), rebuilt_fst(closest$b)), 4) |>
        `rownames<-`(c("all birds", paste("without", closest$a), paste("without", closest$b))))

# ---------------------------------------------------------------- along the genome
# Heterozygosity of each bird in every block of 20 million sites (from the first pair it is in): a block where
# some birds are several times more heterozygous than the others, at the same sites, is what a sex-linked
# region left among the autosomes looks like in the sex with two different sex chromosomes (females, in birds).
by_block <- function(bird) { file <- list.files(spectrum_dir, bird, full.names = TRUE)[1]; m <- as.matrix(read.table(file))
  h <- (if (startsWith(basename(file), bird)) rowSums(m[, 4:6]) else rowSums(m[, c(2, 5, 8)])) / rowSums(m)
  tibble(bird = bird, median_block = median(h) * 1e3, highest_block = max(h) * 1e3, which_block = which.max(h), blocks = length(h)) }
cat("\n== heterozygosity by block, x 1e-3\n")
print(as.data.frame(bind_rows(lapply(order_birds, by_block)) |> left_join(select(birds, bird, period, place), by = "bird") |>
                      mutate(across(c(median_block, highest_block), ~round(.x, 2)))))
