# =============================================================================
# Posidonia pressure weighting survey - exploratory analysis
# Q1: Are the scores usable as weights? (distributions, agreement, stability)
# Q2: Do Western and Eastern Mediterranean experts score differently?
# =============================================================================
suppressPackageStartupMessages({
  library(readxl); library(dplyr); library(tidyr); library(ggplot2); library(boot)
})
set.seed(42)

infile <- "datasets/survey/Posidonia pressure MPN weighting.xlsx"
outdir <- "analysis_survey/"

# ---- 1. Load & clean --------------------------------------------------------
raw <- read_excel(infile)

impact_names <- c("Anchoring","Wastewater","Desalination","Finfish aquaculture","Trawling",
                  "Beach-related","River inputs","Human-made coastline","Ports")
feas_names   <- c("Anchoring","Wastewater","Finfish aquaculture","Trawling",
                  "Beach-related","River inputs","Human-made coastline","Ports")

# Columns 6-14 = block 1 (assumed ecological impact, 9 items)
# Columns 15-22 = block 2 (assumed management feasibility, 8 items; no desalination)
d <- raw[, c(2, 5, 6:22, 23, 24)]
names(d) <- c("name","country_raw",
              paste0("imp_", impact_names), paste0("feas_", feas_names),
              "conf_impact","conf_feas")

# Confidence text ("4 - High confidence") -> numeric
d$conf_impact <- as.numeric(substr(d$conf_impact, 1, 1))
d$conf_feas   <- as.numeric(substr(d$conf_feas, 1, 1))

# Country cleaning: blank = Turkiye (confirmed by author)
d$country <- trimws(tolower(d$country_raw))
d$country[is.na(d$country) | d$country == ""] <- "turkey"
d$country <- tools::toTitleCase(d$country)
d$country[d$country == "Greece"] <- "Greece"
d$country[grepl(",", d$country)] <- "Multiple"      # Marinelli: Italy, Greece, Malta

# ---- Region grouping (EDIT HERE if you want a different split) --------------
western <- c("Spain","France","Italy","Monaco","Algeria","Tunisia")
eastern <- c("Greece","Turkey","Cyprus","Croatia","Montenegro","Albania","Egypt","Libya")
d$region <- case_when(d$country %in% western ~ "Western",
                      d$country %in% eastern ~ "Eastern",
                      TRUE ~ NA_character_)        # 'Multiple' excluded from comparison
d$region_alt <- ifelse(d$country == "Tunisia", "Eastern", d$region)  # sensitivity

cat("\n=== Respondents per country / region ===\n")
print(table(d$country, useNA = "ifany")); print(table(d$region, useNA = "ifany"))

score_cols <- grep("^(imp|feas)_", names(d), value = TRUE)
cat("\n=== Missing values per item ===\n"); print(colSums(is.na(d[score_cols]))[colSums(is.na(d[score_cols])) > 0])

long <- d |>
  mutate(id = row_number()) |>
  pivot_longer(all_of(score_cols), names_to = "var", values_to = "score") |>
  separate(var, into = c("block","pressure"), sep = "_", extra = "merge") |>
  mutate(block = ifelse(block == "imp", "Impact", "Feasibility"))

# ---- 2. Distributions -------------------------------------------------------
skew <- function(x){ x <- x[!is.na(x)]; mean((x-mean(x))^3)/sd(x)^3 }
desc <- long |>
  group_by(block, pressure) |>
  summarise(n = sum(!is.na(score)), mean = mean(score, na.rm=TRUE), sd = sd(score, na.rm=TRUE),
            median = median(score, na.rm=TRUE), IQR = IQR(score, na.rm=TRUE),
            skew = skew(score), pct_4_5 = 100*mean(score >= 4, na.rm=TRUE),
            shapiro_p = tryCatch(shapiro.test(score[!is.na(score)])$p.value, error=function(e) NA),
            .groups = "drop") |>
  mutate(normal_at_0.05 = shapiro_p > 0.05)
cat("\n=== Descriptives + Shapiro-Wilk (ordinal data: interpret with care) ===\n")
print(as.data.frame(desc), digits = 3)
write.csv(desc, paste0(outdir, "descriptives_normality.csv"), row.names = FALSE)

p1 <- ggplot(long, aes(score)) + geom_bar(fill = "#2a7f9e") +
  facet_wrap(block ~ pressure, ncol = 4) + scale_x_continuous(breaks = 1:5) +
  labs(title = "Score distributions per item", x = "Score (1-5)", y = "Respondents") + theme_bw()
ggsave(paste0(outdir, "fig1_distributions.png"), p1, width = 11, height = 9, dpi = 150)

# ---- 3. Expert agreement ----------------------------------------------------
# Kendall's W (ties-corrected) across experts ranking pressures; complete cases only
kendall_w <- function(m){            # rows = raters, cols = items
  m <- m[complete.cases(m), , drop = FALSE]; n <- nrow(m); k <- ncol(m)
  r <- t(apply(m, 1, rank)); Rj <- colSums(r)
  S <- sum((Rj - mean(Rj))^2)
  Tt <- sum(apply(m, 1, function(x){ t <- table(x); sum(t^3 - t) }))
  W <- 12*S / (n^2*(k^3 - k) - n*Tt)
  chi <- n*(k-1)*W; p <- pchisq(chi, k-1, lower.tail = FALSE)
  c(n_raters = n, W = W, chi2 = chi, p = p)
}
imp_cols  <- grep("^imp_",  names(d), value = TRUE)
feas_cols <- grep("^feas_", names(d), value = TRUE)
cat("\n=== Kendall's W (agreement on pressure ranking; 0 = none, 1 = perfect) ===\n")
cat("Impact:\n");      print(round(kendall_w(as.matrix(d[imp_cols])), 4))
cat("Feasibility:\n"); print(round(kendall_w(as.matrix(d[feas_cols])), 4))

# ---- 4. Weights: bootstrap CIs and rank stability ---------------------------
norm_w <- function(m) { mu <- colMeans(m, na.rm = TRUE); mu / sum(mu) }
boot_w <- function(cols) {
  m <- as.matrix(d[cols])
  b <- boot(m, function(x, i) norm_w(x[i, , drop = FALSE]), R = 5000)
  est <- b$t0
  ci  <- t(sapply(seq_along(est), function(j) quantile(b$t[, j], c(.025, .975))))
  ranks <- t(apply(b$t, 1, function(x) rank(-x)))
  data.frame(pressure = sub("^(imp|feas)_", "", cols), weight = est,
             lo95 = ci[,1], hi95 = ci[,2], rank = rank(-est),
             rank_lo = apply(ranks, 2, quantile, .025), rank_hi = apply(ranks, 2, quantile, .975),
             row.names = NULL)
}
w_imp <- boot_w(imp_cols); w_feas <- boot_w(feas_cols)
cat("\n=== Normalised weights (mean-based) with bootstrap 95% CI and rank range: IMPACT ===\n")
print(w_imp[order(w_imp$rank), ], digits = 3)
cat("\n=== FEASIBILITY ===\n"); print(w_feas[order(w_feas$rank), ], digits = 3)
write.csv(w_imp,  paste0(outdir, "weights_impact_bootstrap.csv"),      row.names = FALSE)
write.csv(w_feas, paste0(outdir, "weights_feasibility_bootstrap.csv"), row.names = FALSE)

wp <- bind_rows(mutate(w_imp, block = "Impact"), mutate(w_feas, block = "Feasibility"))
p2 <- ggplot(wp, aes(reorder(pressure, weight), weight)) +
  geom_pointrange(aes(ymin = lo95, ymax = hi95), colour = "#2a7f9e") + coord_flip() +
  facet_wrap(~block, scales = "free_y") +
  labs(title = "Normalised weights with bootstrap 95% CI", x = NULL, y = "Weight") + theme_bw()
ggsave(paste0(outdir, "fig2_weights_ci.png"), p2, width = 10, height = 5, dpi = 150)

# ---- 5. Sensitivity of weights to analysis choices (impact block) -----------
m <- as.matrix(d[imp_cols]); base <- norm_w(m)
w_median <- { x <- apply(m, 2, median, na.rm = TRUE); x / sum(x) }
w_conf   <- { cw <- d$conf_impact; mu <- apply(m, 2, function(x) weighted.mean(x, cw, na.rm = TRUE)); mu/sum(mu) }
m_z      <- t(scale(t(m)))                       # within-person standardisation
w_z      <- { mu <- colMeans(m_z, na.rm = TRUE); mu <- mu - min(mu) + 1; mu/sum(mu) }
sens <- data.frame(pressure = sub("^imp_","",imp_cols), base = base, median = w_median,
                   conf_weighted = w_conf, within_person_z = w_z)
loco <- sapply(unique(d$country), function(cn) norm_w(m[d$country != cn, , drop = FALSE]))
sens$max_shift_leave_one_country_out <- apply(abs(loco - base), 1, max)
cat("\n=== Sensitivity of IMPACT weights ===\n"); print(sens, digits = 3)
cat("\nSpearman rank correlation with baseline:\n")
print(round(sapply(sens[, 3:5], function(x) cor(x, base, method = "spearman")), 3))
write.csv(sens, paste0(outdir, "weights_sensitivity_impact.csv"), row.names = FALSE)

# ---- 6. Western vs Eastern Mediterranean ------------------------------------
perm_p <- function(x, g, B = 10000) {
  ok <- !is.na(x) & !is.na(g); x <- x[ok]; g <- g[ok]
  obs <- abs(diff(tapply(x, g, mean)))
  pp <- replicate(B, abs(diff(tapply(x, sample(g), mean))))
  (sum(pp >= obs - 1e-12) + 1) / (B + 1)
}
compare <- function(regcol) {
  long |> mutate(grp = d[[regcol]][id]) |> filter(!is.na(grp)) |>
    group_by(block, pressure) |>
    group_modify(~{
      g <- .x$grp; x <- .x$score
      w <- suppressWarnings(wilcox.test(x ~ g, exact = FALSE))
      ok <- !is.na(x); N <- sum(ok)
      z <- qnorm(w$p.value/2, lower.tail = FALSE)
      tibble(n_West = sum(g == "Western" & ok), n_East = sum(g == "Eastern" & ok),
             mean_West = mean(x[g=="Western"], na.rm=TRUE), mean_East = mean(x[g=="Eastern"], na.rm=TRUE),
             diff_E_minus_W = mean_East - mean_West,
             effect_r = z/sqrt(N), p_wilcoxon = w$p.value, p_perm = perm_p(x, g))
    }) |> ungroup() |>
    mutate(p_wilcoxon_BH = p.adjust(p_wilcoxon, "BH"), p_perm_BH = p.adjust(p_perm, "BH"))
}
cmp <- compare("region")
cat("\n=== Western vs Eastern Mediterranean (Marinelli excluded; BH over all 17 tests) ===\n")
print(as.data.frame(arrange(cmp, p_wilcoxon)), digits = 3)
write.csv(cmp, paste0(outdir, "region_comparison.csv"), row.names = FALSE)

cmp_alt <- compare("region_alt")
cat("\n=== Sensitivity: Tunisia moved to Eastern - items with raw p < 0.1 ===\n")
print(as.data.frame(filter(cmp_alt, p_wilcoxon < 0.1)), digits = 3)

p3 <- long |> mutate(region = d$region[id]) |> filter(!is.na(region)) |>
  ggplot(aes(pressure, score, fill = region)) + geom_boxplot(outlier.size = .8) +
  facet_wrap(~block, scales = "free_x") + coord_flip() +
  scale_fill_manual(values = c(Eastern = "#e9a03b", Western = "#2a7f9e")) +
  labs(title = "Scores by region", x = NULL, y = "Score (1-5)") + theme_bw()
ggsave(paste0(outdir, "fig3_region_boxplots.png"), p3, width = 11, height = 6, dpi = 150)

# Does region differ in confidence or overall rating level?
d$mean_imp <- rowMeans(d[imp_cols], na.rm = TRUE)
cat("\n=== Overall rating level (mean impact score per respondent) by region ===\n")
print(wilcox.test(mean_imp ~ region, data = d[!is.na(d$region), ], exact = FALSE))



# Export survey means per pressure (keys match the grid pipeline's pressure names)
suppressPackageStartupMessages({library(readxl)})
raw <- read_excel("datasets/survey/Posidonia pressure MPN weighting.xlsx",
                  .name_repair = "minimal")
# block 1 (cols 6-14) = ecological impact (9 pressures); block 2 (cols 15-22) = management feasibility (8, no desalination)
imp_keys  <- c("anchor","wwt","desal","finfish","trawl","beach","river","construction","ports")
feas_keys <- c("anchor","wwt","finfish","trawl","beach","river","construction","ports")
imp  <- as.data.frame(lapply(raw[, 6:14],  as.numeric)); names(imp)  <- imp_keys
feas <- as.data.frame(lapply(raw[, 15:22], as.numeric)); names(feas) <- feas_keys
keys <- c("wwt","desal","finfish","ports","river","trawl","beach","construction","anchor")
summ <- function(df, k) if (k %in% names(df)) c(sum(!is.na(df[[k]])), mean(df[[k]], na.rm=TRUE), sd(df[[k]], na.rm=TRUE)) else c(0, NA, NA)
out <- do.call(rbind, lapply(keys, function(k) {
  a <- summ(imp, k); b <- summ(feas, k)
  data.frame(pressure=k, impact_n=a[1], impact_mean=round(a[2],4), impact_sd=round(a[3],4),
             feas_n=b[1], feas_mean=round(b[2],4), feas_sd=round(b[3],4))
}))
write.csv(out, "processed_datasets/output_survey/survey_weights.csv", row.names = FALSE)
print(out)