#########################################
# Kernel transmission plot
#########################################

library(bbmle); library(ggplot2)

## 1. Files -------------------------------------------------------------------
prof_dir  <- "D:/master/kelas/Thesis/projectR/data fix/result/profile"
bound_dir <- dirname(prof_dir)
r0_min    <- 0.83

prof_files <- list(                              # per-parameter files only (skips the combined profile_pre.rds)
  "Pre-vaccination" = list.files(prof_dir, pattern = "^profile_pre_",   full.names = TRUE),
  "Wave 1"          = list.files(prof_dir, pattern = "^profile_wave1_", full.names = TRUE),
  "Wave 2"          = list.files(prof_dir, pattern = "^profile_wave2_", full.names = TRUE))
print(prof_files)

k0_grid <- readRDS(file.path(bound_dir, "k0_upper_r0bound_result.rds"))$grid
a_grid  <- readRDS(file.path(bound_dir, "alpha_lower_r0bound_result.rds"))$grid
bounded_w1 <- rbind(k0_grid[!is.na(k0_grid$D) & k0_grid$D <= 3.84, c("k0", "r0", "alpha")],
                    a_grid [!is.na(a_grid$D)  & a_grid$D  <= 3.84, c("k0", "r0", "alpha")])

## 2. Kernel band -------------------------------------------------------------
mle <- list("Pre-vaccination" = c(0.06853, 5.877, 2.263),
            "Wave 1"          = c(0.08842, 1.596, 1.701),
            "Wave 2"          = c(0.06213, 5.875, 2.173))
kern <- function(d, k0, r0, alpha) k0 / (1 + (d / r0)^alpha)

path_sets <- function(prof) do.call(rbind, lapply(prof@profile, function(p) {
  pv <- as.data.frame(p$par.vals)
  pv[abs(p$z) <= 1.96, c("k0", "r0", "alpha")]
}))

d <- sort(unique(c(10^seq(log10(r0_min), log10(100), length.out = 200), 1, 5, 10, 20, 50)))

band <- do.call(rbind, lapply(names(prof_files), function(p) {
  sets <- do.call(rbind, lapply(prof_files[[p]], function(f) path_sets(readRDS(f))))
  if (p == "Wave 1") {
    cat("Wave 1 removed (r0 <", r0_min, "):", sum(sets$r0 < r0_min),
        "| added from bounded grids:", nrow(bounded_w1), "\n")
    sets <- rbind(sets[sets$r0 >= r0_min, ], bounded_w1)
  }
  sets <- unique(rbind(sets, setNames(as.data.frame(t(mle[[p]])), c("k0", "r0", "alpha"))))
  rng  <- vapply(d, function(x) range(kern(x, sets$k0, sets$r0, sets$alpha)), numeric(2))
  data.frame(period = p, d = d, h = kern(d, mle[[p]][1], mle[[p]][2], mle[[p]][3]),
             lo = rng[1, ], hi = rng[2, ])
}))
band$period <- factor(band$period, levels = names(prof_files))
# saveRDS(band, file.path(bound_dir, "kernel_band_r0bound.rds"))

## 2b. Long-distance kernel (up to the longest centroid distance) -----------
make_band <- function(d) {
  out <- do.call(rbind, lapply(names(prof_files), function(p) {
    sets <- do.call(rbind, lapply(prof_files[[p]], function(f) path_sets(readRDS(f))))
    
    if (p == "Wave 1") sets <- rbind(sets[sets$r0 >= r0_min, ], bounded_w1)
    
    sets <- unique(rbind(sets, setNames(as.data.frame(t(mle[[p]])), c("k0", "r0", "alpha"))))
    rng  <- vapply(d, function(x) range(kern(x, sets$k0, sets$r0, sets$alpha)), numeric(2))
    
    data.frame(period = p, d = d, h = kern(d, mle[[p]][1], mle[[p]][2], mle[[p]][3]),
               lo = rng[1, ], hi = rng[2, ])
  }))
  out$period <- factor(out$period, levels = names(prof_files))
  out
}

# d_long    <- 10^seq(log10(1), log10(500), length.out = 300)
# d_long    <- 10^seq(0, log10(500), length.out = 300)
d_long    <- unique(c(seq(0, 5, by = 0.05), seq(5, 50, by = 0.5)))

band_long <- make_band(d_long)
range(band_long$d)   # 0.83 1150

## 3. Kernel figure -----------------------------------------------------------
ggplot(band, aes(d, h, colour = period, fill = period)) +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.2, colour = NA) +
  geom_line(linewidth = 0.8) +
  scale_x_log10(breaks = c(1, 2, 5, 10, 20, 50, 100), labels = scales::label_number(accuracy = 1)) +
  scale_y_log10(labels = function(x) format(x, scientific = FALSE, drop0trailing = TRUE)) +
  labs(x = "Distance (km)", y = "Transmission rate (per day)", colour = NULL, fill = NULL) +
  theme_classic(base_size = 11)
# ggsave(file.path(bound_dir, "kernel_band_r0bound.png"), width = 6.5, height = 4.5, dpi = 300)

xs_long <- scale_x_log10(breaks = c(0, 1, 10, 20, 50),
                         labels = scales::label_number(accuracy = 1))

fig_long_lin <- ggplot(band_long, aes(d, h, colour = period, fill = period)) +
  geom_hline(yintercept = 0, colour = "grey60") +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.2, colour = NA) +
  geom_line(linewidth = 0.8) + xs_long +
  scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
  labs(x = "Distance (km)", y = "Transmission rate (per day)",
       colour = NULL, fill = NULL) +
  theme_classic(base_size = 13.5)
fig_long_lin

fig_long <- ggplot(band_long, aes(d, h, colour = period, fill = period)) +
  geom_hline(yintercept = 0, colour = "grey60") +
  geom_line(linewidth = 0.8) + xs_long +
  scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
  labs(x = "Distance (km)", y = "Transmission rate (per day)",
       colour = NULL, fill = NULL) +
  theme_classic(base_size = 13.5)
fig_long

## 4. Ratios (conservative bands) ---------------------------------------------
B <- split(band, band$period)
ratio_df <- function(num, den) data.frame(
  comparison = paste(num, "/", den), d = B[[num]]$d,
  ratio = B[[num]]$h  / B[[den]]$h,
  lo    = B[[num]]$lo / B[[den]]$hi,
  hi    = B[[num]]$hi / B[[den]]$lo)

ratio <- rbind(ratio_df("Wave 1", "Pre-vaccination"),
               ratio_df("Wave 1", "Wave 2"),
               ratio_df("Wave 2", "Pre-vaccination"))
ratio$comparison <- factor(ratio$comparison, levels = unique(ratio$comparison))
# saveRDS(ratio, file.path(bound_dir, "kernel_ratio_r0bound.rds"))

## 5. Significant ranges and key values ---------------------------------------
for (cmp in levels(ratio$comparison)) {
  r   <- ratio[ratio$comparison == cmp, ]
  sig <- r$d[r$hi < 1 | r$lo > 1]
  cat("\n", cmp, ": ", if (length(sig)) sprintf("band excludes 1 at %.1f-%.1f km", min(sig), max(sig))
      else "band includes 1 at all distances", "\n", sep = "")
  m <- r[which.min(r$ratio), ]
  cat(sprintf("  lowest ratio %.2f (%.2f-%.2f) at %.1f km\n", m$ratio, m$lo, m$hi, m$d))
}
print(subset(ratio, d %in% c(1, 5, 10, 20, 50)), digits = 3, row.names = FALSE)

## 6. Ratio figure ------------------------------------------------------------
ggplot(ratio, aes(d, ratio)) +
  geom_ribbon(aes(ymin = lo, ymax = hi), fill = "grey70", alpha = 0.5) +
  geom_line(linewidth = 0.8) +
  geom_hline(yintercept = 1, linetype = "dashed") +
  facet_wrap(~ comparison, ncol = 3) +
  scale_x_log10(breaks = c(1, 2, 5, 10, 20, 50, 100), labels = scales::label_number(accuracy = 1)) +
  scale_y_log10(labels = function(x) format(x, scientific = FALSE, drop0trailing = TRUE)) +
  labs(x = "Distance (km)", y = "Ratio of transmission rates") +
  theme_classic(base_size = 11)
# ggsave(file.path(bound_dir, "kernel_ratio_r0bound.png"), width = 9, height = 3.5, dpi = 300)