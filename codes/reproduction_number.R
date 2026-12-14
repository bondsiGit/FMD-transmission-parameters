##### ====================================================================== #####
##### 11. INFECTIOUS EPISODES                                                #####
##### ====================================================================== #####
#
#   Uses the same cases as the likelihood: subdistricts in the model, species with herd > 0.
#   A subdistrict is infectious from its first case until 13 days after its last case.
#   A new episode starts when the gap between two case dates is more than 14 days.
#   Duration = (last case - first case) + 14, so one case day gives 14 days.

episodes <- daily_cases %>%
  filter(animals > 0) %>%
  mutate(kdcpum = as.character(kdcpum)) %>%
  filter(kdcpum %in% subdistrict_ids) %>%
  mutate(herd = if_else(species == "large", pop_large[kdcpum], pop_small[kdcpum])) %>%
  filter(herd > 0) %>%                      # same as the cap in rolling_active()
  distinct(kdcpum, date) %>%
  arrange(kdcpum, date) %>%
  group_by(kdcpum) %>%
  mutate(gap     = as.numeric(date - lag(date)),
         episode = cumsum(is.na(gap) | gap > config$recovery_days)) %>%
  group_by(kdcpum, episode) %>%
  summarise(first_case = min(date),
            last_case  = max(date),
            case_days  = n(),
            .groups    = "drop") %>%
  mutate(duration = as.numeric(last_case - first_case) + config$recovery_days,
         complete = last_case + config$recovery_days - 1 <= config$w2_end,
         period   = case_when(
           first_case >= dat_pre$start & first_case <= dat_pre$end ~ "pre",
           first_case >= dat_w1$start  & first_case <= dat_w1$end  ~ "wave1",
           first_case >= dat_w2$start  & first_case <= dat_w2$end  ~ "wave2"))

# write.csv(episodes, file.path(config$out_dir, "episodes.csv"), row.names = FALSE)

# Check against the likelihood: an episode starting on the first date of a window
# cannot be an S -> I event there, so episodes minus those should equal new_events.
# A day with no case anywhere is not on the likelihood's date grid, so a recovery
# and re-infection spanning it cannot be seen there; days_no_case counts such days.

window_start <- c(pre = dat_pre$start, wave1 = dat_w1$start, wave2 = dat_w2$start)
window_end   <- c(pre = dat_pre$end,   wave1 = dat_w1$end,   wave2 = dat_w2$end)
case_dates   <- unique(daily_cases$date)
days_no_case <- sapply(names(window_start), function(p)
  sum(!seq(window_start[[p]], window_end[[p]], by = "day") %in% case_dates))

head(episodes)

summary(episodes$episode)
hist(episodes$episode)

episode_check <- episodes %>%
  filter(!is.na(period)) %>%
  group_by(period) %>%
  summarise(episodes         = n(),
            start_first_date = sum(first_case == window_start[period]),
            single_day       = round(mean(duration == config$recovery_days), 3),
            mean_duration    = round(mean(duration), 1),
            .groups = "drop") %>%
  mutate(days_no_case = days_no_case[period],
         comparable   = episodes - start_first_date,
         new_events = fit_summary$new_events[match(period, fit_summary$period)])

cat("\n##### Episodes vs likelihood events #####\n")
print(as.data.frame(episode_check), row.names = FALSE)

if (any(episode_check$comparable != episode_check$new_events))
  warning("Episode counts differ from likelihood events; see episode_check ",
          "(days_no_case > 0 is the expected cause).")

##### 12. Infectious duration of a subdistrict #####
#
#   Each animal is infectious for 14 days, so an episode lasts at least 14 days:
#       duration = 14 + (last case - first case)
#   Single-day episodes last exactly 14 days. A distribution is fitted to the
#   additional days of multi-day episodes (gamma, lowest AIC):
#       duration = 14                    with probability p_single
#       duration = 14 + additional days  otherwise

library(fitdistrplus)

ep_fit <- episodes %>% filter(complete, !is.na(period))
p_single   <- mean(ep_fit$duration == config$recovery_days)

additional_days <- ep_fit$duration[ep_fit$duration > config$recovery_days] - config$recovery_days

table(ep_fit$period)

c(n = nrow(ep_fit), p_single = round(p_single, 3))
quantile(ep_fit$duration, c(0.25, 0.5, 0.75, 0.95)); max(ep_fit$duration)
g <- coef(fitdist(additional_days, "gamma")); round(g, 4)
round(c(mean_extra_fitted   = g[["shape"]] / g[["rate"]],
        mean_extra_observed = mean(additional_days)), 1)

summary(ep_fit$duration)
hist(ep_fit$duration)
hist(additional_days)
summary(additional_days)

# check which fittest distribution
duration_fits <- list(
  lognormal = fitdist(additional_days, "lnorm"),
  gamma     = fitdist(additional_days, "gamma"),
  weibull   = fitdist(additional_days, "weibull"),
  exponential = fitdist(additional_days, "exp"))

cat("\n##### AIC of distributions for the additional days #####\n")
print(sort(sapply(duration_fits, function(f) f$aic)))


library(bbmle)
x <- additional_days   # the 1,940 extra-day values

nll <- function(log_shape, log_rate)
  -sum(dgamma(x, shape = exp(log_shape), rate = exp(log_rate), log = TRUE))

fit <- mle2(nll, start = list(log_shape = 0, log_rate = log(1 / mean(x))))
exp(cbind(estimate = coef(fit), confint(fit)))


fit_additional <- duration_fits$gamma        # lowest AIC on the real data
shape <- fit_additional$estimate[["shape"]]
rate  <- fit_additional$estimate[["rate"]]
plot(fit_additional)

fit_all <- fitdist(ep_fit$duration, "gamma")
fit_all$estimate                                   # shape and rate for the full durations
pgamma(14, fit_all$estimate["shape"], fit_all$estimate["rate"])   # P(D < 14)


draw_duration <- function(n) {
  single <- runif(n) < p_single
  ifelse(single, config$recovery_days,
         config$recovery_days + rgamma(n, shape, rate))
}

# simulated durations must reproduce the observed ones (minimum 14 days)
simulated_duration <- draw_duration(1e5)
probs <- c(0, 0.25, 0.5, 0.75, 0.9, 0.99)
duration_check <- rbind(
  observed  = c(quantile(ep_fit$duration,    probs), mean = mean(ep_fit$duration)),
  simulated = c(quantile(simulated_duration, probs), mean = mean(simulated_duration)))

cat(sprintf("\np_single = %.3f, shape = %.3f, rate = %.4f, mean duration = %.1f days\n",
            p_single, shape, rate, config$recovery_days + (1 - p_single) * shape / rate))
cat("\n##### Episode duration (days): observed vs simulated #####\n")
print(round(duration_check, 1))

##### 13. Reproduction number function #####
#
#   R_i = sum over j of [ 1 - exp(-lambda_ij * duration_i) ]
#
#   Source infectivity: g^b_inf averaged over the days the subdistrict was
#   infectious in that period, with g = (theta_L*A_L + theta_S*A_S) / N, so
#   large and small animals both enter as in the likelihood. Subdistricts not
#   infectious in the period get the period median.
#   Recipients: fully susceptible (no infection, no vaccination).

reference_susceptibility <- susceptibility(pop_large, pop_small)
no_herd <- (pop_large + pop_small) == 0

View(reference_susceptibility)

source_infectivity <- function(dat, b_inf) {
  infectious <- dat$is_infectious[, seq_len(dat$n_intervals)] == 1L
  g_power <- matrix(infectivity(dat$active_fraction, b_inf), nrow = n_subdistricts)
  g_power[!infectious] <- NA
  g_mean <- rowMeans(g_power, na.rm = TRUE)                # NaN if never infectious
  g_mean[!is.finite(g_mean)] <- median(g_mean, na.rm = TRUE)
    g_mean
}

# daily hazard, source i = row, recipient j = column (Section 6 functions)
hazard_matrix <- function(par, dat) {
  lambda <- distance_kernel(distance_km, par[["k0"]], par[["r0"]], par[["alpha"]]) *
    population_scaling(pop_ratio, par[["c_pop"]]) *
    source_infectivity(dat, par[["b_inf"]])              # by row
  lambda <- sweep(lambda, 2, reference_susceptibility, "*")     # by column
  diag(lambda) <- 0
  lambda
}

# R of every subdistrict; duration[i] (days) is applied to source row i
Rh <- function(lambda, duration) {
  rowSums(1 - exp(-lambda * duration))
}


d10 <- function(r0, alpha) r0 * 9^(1 / alpha)
round(c(pre = d10(5.877, 2.263), wave1 = d10(1.596, 1.701), wave2 = d10(5.875, 2.173)), 1)

##### 14. Stochastic R per subdistrict #####
#
#   Each iteration draws one infectious duration per subdistrict and computes R.
#   Per subdistrict over all iterations:
#     R_mean (expected R), R_median, R_lower (2.5%), R_upper (97.5%)
#     pct_R_above_k : percentage of iterations with R > k, for each k in r_thresholds
#     R_at_median_duration : R at the median simulated duration (should match R_median)
#     R_fixed14     : R with exactly 14 days, for comparison

n_iter       <- 10000
r_thresholds <- c(1, 2, 3)

set.seed(2026)
R_table <- data.frame()

for (p in names(fits)) {
  cat(sprintf("R for %s ...\n", p))
  lambda <- hazard_matrix(bbmle::coef(fits[[p]]), periods[[p]])
  R_iter <- replicate(n_iter, Rh(lambda, draw_duration(n_subdistricts)))   # subdistricts x iterations
  
  out <- data.frame(
    kdcpum    = subdistrict_ids,
    period    = p,
    R_mean    = rowMeans(R_iter),
    R_median  = apply(R_iter, 1, median),
    R_lower   = apply(R_iter, 1, quantile, 0.025),
    R_upper   = apply(R_iter, 1, quantile, 0.975),
    R_at_median_duration = Rh(lambda, median(simulated_duration)),
    R_fixed14 = Rh(lambda, config$recovery_days))
  for (k in r_thresholds) out[[paste0("pct_R_above_", k)]] <- 100 * rowMeans(R_iter > k)
  
  R_table <- rbind(R_table, out)
}

R_columns <- setdiff(names(R_table), c("kdcpum", "period"))
R_table[rep(no_herd, length(fits)), R_columns] <- NA
# write.csv(R_table, file.path(config$out_dir, "R_table.csv"), row.names = FALSE)
# saveRDS(R_table, file = "r_table10000rep.rds")

R_mean_period <- R_table %>%
  group_by(period) %>%
  summarise(mean = mean(R_mean, na.rm =TRUE),
            median_mean = median(R_mean, na.rm =TRUE),
            median_upper = median(R_lower, na.rm = TRUE),
            median_lower = median(R_upper, na.rm = TRUE),
            .groups = "drop")

print(R_mean_period)


# share of subdistricts where every iteration (100%) or none (0%) exceeds each threshold;
# if nearly all are at 100% for k = 1, map a higher threshold
R_summary <- R_table %>%
  group_by(period) %>%
  summarise(median_of_R_mean   = round(median(R_mean, na.rm = TRUE), 3),
            median_of_R_median = round(median(R_median, na.rm = TRUE), 3),
            across(starts_with("pct_R_above_"),
                   list(all = ~ round(mean(.x == 100, na.rm = TRUE), 3),
                        none = ~ round(mean(.x == 0, na.rm = TRUE), 3))),
            .groups = "drop")

cat("\n##### Reproduction number #####\n")
print(as.data.frame(R_summary), row.names = FALSE)
saveRDS(R_summary, file = "r_summary_10000rep.rds")

n_iter                 # should print 10000
dim(R_iter)            # should be 2146 x 10000 (R_iter holds the last period, wave2)
# write.csv(R_table, file.path(config$out_dir, "R_by_subdistrict.csv"), row.names = FALSE)

# R by province
province_names <- c("31" = "DKI Jakarta", "32" = "West Java", "33" = "Central Java",
                    "34" = "DI Yogyakarta", "35" = "East Java", "36" = "Banten")

r_table10000rep %>%
  mutate(kdcpum   = as.character(kdcpum),
         province = province_names[substr(kdcpum, 1, 2)]) %>%
  group_by(province, period) %>%
  summarise(R_median  = median(R_median, na.rm = TRUE),
            R_lower = median(R_lower, na.rm = TRUE),
            R_upper = median(R_upper, na.rm = TRUE),
            q1           = quantile(R_median, 0.25, na.rm = TRUE),
            q3           = quantile(R_median, 0.75, na.rm = TRUE),
            n_above1     = sum(R_median > 1, na.rm = TRUE),
            pct_above1   = round(100 * mean(R_median > 1, na.rm = TRUE), 1),
            n_p95        = sum(pct_R_above_1 >= 95, na.rm = TRUE),
            n_p5         = sum(pct_R_above_1 < 5, na.rm = TRUE))
            .groups = "drop" %>%
  pivot_wider(names_from = period, values_from = c(R_median, R_lower, R_upper))


library(dplyr); library(ggplot2)
R <- r_table10000rep     # columns assumed: period, R_median, p_above1

R |> group_by(period) |>
  summarise(n = n(),
            median_R = median(R_median, na.rm = TRUE),
            q1 = quantile(R_median, 0.25, na.rm = TRUE),
            q3 = quantile(R_median, 0.75, na.rm = TRUE),
            n_above1 = sum(R_median > 1, na.rm = TRUE),
            pct_above1 = round(100 * mean(R_median > 1, na.rm = TRUE), 1),
            n_p95 = sum(pct_above1 >= 0.95, na.rm = TRUE))

ggplot(R, aes(period, R_median)) +
  geom_violin(fill = "gray87", colour = NA) +
  geom_boxplot(width = 0.15, outlier.size = 0.4) +
  geom_hline(yintercept = 1, linetype = 2) +
  scale_y_log10() +
  labs(x = NULL, y = "Reproduction number (median per subdistrict)") +
  theme_classic(base_size = 13.5)


##### 15. Map #####

library(sf)
library(ggplot2)

shapefile_path <- "jawa.shp"   # <- your subdistrict boundary file
shape_id_col   <- "kdcpum"                        # <- column in the shapefile with the subdistrict code

java_sf <- st_read(shapefile_path, quiet = TRUE)

# join key: digits only, so "35.01.010" and "3501010" match
make_key <- function(x) gsub("[^0-9]", "", as.character(x))
java_sf$key <- make_key(java_sf[[shape_id_col]])
R$key <- make_key(R$kdcpum)

# join check: both numbers should be close to 2146
cat(sprintf("polygons: %d, subdistricts in R_table: %d, matched: %d\n",
            nrow(java_sf), length(unique(R$key)),
            sum(unique(R$key) %in% java_sf$key)))
if (sum(unique(R$key) %in% java_sf$key) == 0) {
  print(head(java_sf[[shape_id_col]])); print(head(R$kdcpum))
  stop("No subdistrict codes match; compare the two code formats printed above.")
}

map_data <- merge(java_sf, R, by = "key")       # sf object, one row per subdistrict x period
map_data$period <- factor(map_data$period, levels = names(fits))

plot_R_map <- function(column, legend_title, fill_scale) {
  ggplot() +
    geom_sf(data = java_sf, fill = "grey90", colour = NA) +            # all polygons, incl. NA
    geom_sf(data = map_data, aes(fill = .data[[column]]), colour = NA) +
    fill_scale +
    facet_wrap(~ period, ncol = 1) +
    labs(fill = legend_title) +
    theme_void() +
    theme(legend.position = "right", strip.text = element_text(face = "bold", size = 11))
}

map_threshold <- 1    # change to 2 or 3 if almost all subdistricts are 100% at R > 1

map_pct <- plot_R_map(
  paste0("pct_R_above_", map_threshold),
  paste0("% iterations\nR > ", map_threshold),
  scale_fill_distiller(palette = "Blues", direction = 1, limits = c(0, 100), na.value = "grey90"))

map_mean <- plot_R_map(
  "R_mean", "Mean R",
  scale_fill_gradient2(low = "#2a78d6", mid = "grey97", high = "#e34948", midpoint = 1, na.value = "grey90"))

map_median <- plot_R_map(
  "R_median", "Median R",
  scale_fill_gradient2(low = "#2a78d6", mid = "grey97", high = "#e34948", midpoint = 1, na.value = "grey90"))

# print(map_pct)
# print(map_mean)
 
ggsave(file.path(config$out_dir, paste0("map_pct_R_above_1", map_threshold, ".png")),
       map_pct, width = 10, height = 9, dpi = 300, bg = "white")
# ggsave(file.path(config$out_dir, "map_R_mean.png"),
#        map_mean, width = 10, height = 9, dpi = 300, bg = "white")
# ggsave(file.path(config$out_dir, "map_R_median.png"),
#        map_median, width = 10, height = 9, dpi = 300, bg = "white")