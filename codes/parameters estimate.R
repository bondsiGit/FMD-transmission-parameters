setwd("D:/master/kelas/Thesis/thesis code/thesis")

library(dplyr); library(tidyr); library(tibble); library(purrr); library(bbmle)

##### 1. Config #####

config <- list(
  recovery_days     = 14,
  immunity_lag_days = 14,
  buffer_days       = 14,
  theta_large       = 1.0,   # infectivity weight, large animals
  theta_small       = 0.5,   # infectivity weight, small animals
  sigma_large       = 1.0,   # susceptibility weight, large animals
  sigma_small       = 0.5,   # susceptibility weight, small animals
  f_floor           = 1e-6,  # lower bound on susceptibility
  
  vac_start = as.Date("2022-06-01"),
  w1_start  = as.Date("2022-06-15"),
  w2_start  = as.Date("2022-12-07"),
  w2_end    = as.Date("2023-04-17"),
  
  out_dir   = "result"
)
if (!dir.exists(config$out_dir)) dir.create(config$out_dir, recursive = TRUE)

##### 2. Data #####

cases_before <- read.csv("data/case_before_vaccination.csv")
cases_after  <- read.csv("data/case_after_vaccination.csv")
population   <- read.csv("data/populastion_clean.csv")
vaccination  <- read.csv("data/vaccine_by_subdistrict.csv")

distance_km <- read.csv("data/distance_new.csv", stringsAsFactors = FALSE,
                        check.names = FALSE, row.names = 1) %>% as.matrix()

colnames(distance_km) <- gsub("X", "", colnames(distance_km))

# make the distance to km
distance_km <- distance_km / 1000

cases_before$date <- as.Date(cases_before$date, format = "%m/%d/%Y")
cases_after$date  <- as.Date(cases_after$date,  format = "%m/%d/%Y")
vaccination$date  <- as.Date(vaccination$date,  format = "%m/%d/%Y")

# kdcpum is subdistrict id
pop_counts <- population %>%
  dplyr::select(-c(id, province, district, subdistrict, total_pop)) %>%
  column_to_rownames("kdcpum") %>% as.matrix()

subdistrict_ids <- rownames(pop_counts)
n_subdistricts  <- length(subdistrict_ids)

pop_large <- pop_counts[, "cattle"] + pop_counts[, "buffalo"]
pop_small <- pop_counts[, "small_ruminant"]
pop_total <- pop_large + pop_small
pop_total[pop_total == 0] <- 1
pop_mean  <- mean(pop_total)

summary(population$total_pop)

# distance in km and the population ratio N_i*N_j / N_bar^2, both on their natural scale
distance_km <- distance_km[subdistrict_ids, subdistrict_ids]
distance_km[distance_km == 0] <- 1e-6

pop_ratio   <- outer(pop_total, pop_total) / pop_mean^2

# daily case counts by subdistrict and species group
daily_cases <- bind_rows(cases_before, cases_after) %>%
  mutate(species = if_else(species %in% c("cattle", "buffalo"), "large", "small")) %>%
  group_by(date, kdcpum, species) %>%
  summarise(animals = sum(a_sum), .groups = "drop")

affected_subs <- unique(daily_cases$kdcpum)
summary(affected_subs)

# daily doses by subdistrict and species group
daily_doses <- vaccination %>%
  mutate(species = case_when(species %in% c("cattle", "buffalo") ~ "large",
                             species %in% c("goat", "sheep")     ~ "small",
                             TRUE                                ~ NA_character_)) %>%
  
  filter(!is.na(species)) %>%
  group_by(date, kdcpum, species) %>%
  summarise(dose1 = sum(vac1, na.rm = TRUE),
            dose2 = sum(vac2, na.rm = TRUE), .groups = "drop")

##### 3. Outbreak-wide cumulative counts #####

# cumulative counts that carry across periods, one matrix per species x column
build_cumulative <- function(data, value_cols) {
  dates <- sort(unique(data$date)) 
  out <- list()
  
  for (sp in c("large", "small")) {
    sp_data <- data %>% filter(species == sp) %>%
      mutate(kdcpum = as.character(kdcpum)) %>%
      filter(kdcpum %in% subdistrict_ids)
    
    for (v in value_cols) {
      counts <- matrix(0, n_subdistricts, length(dates),
                       dimnames = list(subdistrict_ids, as.character(dates)))
      
      if (nrow(sp_data) > 0) {
        agg <- sp_data %>% group_by(kdcpum, date) %>%
          summarise(total = sum(.data[[v]], na.rm = TRUE), .groups = "drop")
        counts[cbind(match(agg$kdcpum, subdistrict_ids),
                     match(agg$date, dates))] <- agg$total
      }
      out[[paste(sp, v, sep = "_")]] <- t(apply(counts, 1, cumsum))
    }
  }
  list(dates = dates, cumulative = out)
}

cumulative_at <- function(obj, key, date) {
  i <- suppressWarnings(max(which(obj$dates <= date)))
  if (!is.finite(i)) return(setNames(numeric(n_subdistricts), subdistrict_ids))
  obj$cumulative[[key]][, i]
}

cumulative_cases <- build_cumulative(daily_cases, "animals")
cumulative_doses <- build_cumulative(daily_doses, c("dose1", "dose2"))

# vaccinated = pmax(cumulative dose1, cumulative dose2) at the lagged date
vaccinated_at <- function(species, date) {
  lagged <- date - config$immunity_lag_days
  pmax(cumulative_at(cumulative_doses, paste0(species, "_dose1"), lagged),
       cumulative_at(cumulative_doses, paste0(species, "_dose2"), lagged))
}

##### 4. Build one period #####

# daily case matrices over an arbitrary window
case_matrices <- function(from, to) {
  window <- daily_cases %>% 
    filter(date >= from, date <= to) %>%
    mutate(kdcpum = as.character(kdcpum))
  
  dates <- sort(unique(window$date))
  
  by_species <- function(sp) {
    wide <- window %>% 
      filter(species == sp) %>%
      complete(kdcpum = subdistrict_ids, date = dates, fill = list(animals = 0)) %>%
      pivot_wider(id_cols = kdcpum, names_from = date, values_from = animals, values_fill = 0) %>%
      column_to_rownames("kdcpum")
    as.matrix(wide[subdistrict_ids, as.character(dates), drop = FALSE])
  }
  
  list(dates = dates, large = by_species("large"), small = by_species("small"))
}

# animals still infectious on each day: cases within the preceding recovery window
rolling_active <- function(cases, dates, window_days, cap) {
  
  active <- matrix(0, nrow(cases), ncol(cases), dimnames = dimnames(cases))
  dates  <- as.Date(dates)
  
  for (t in seq_along(dates)) {
    in_window   <- which(dates >= dates[t] - window_days + 1 & dates <= dates[t])
    active[, t] <- pmin(rowSums(cases[, in_window, drop = FALSE]), cap)
  }
  
  active
}


build_period <- function(start, end, has_vaccination, label) {
  
  buffered_start <- start - config$buffer_days   # so the 14-day lookback works at t = 1
  
  cases     <- case_matrices(buffered_start, end)
  all_dates <- cases$dates
  
  active_large <- rolling_active(cases$large, all_dates, config$recovery_days, pop_large)
  active_small <- rolling_active(cases$small, all_dates, config$recovery_days, pop_small)
  
  infectious_all <- (active_large + active_small) > 0
  storage.mode(infectious_all) <- "integer"
  
  # weighted active animals, the numerator of g(i,t)
  weighted_active_all <- config$theta_large * active_large + config$theta_small * active_small
  
  in_period   <- which(all_dates >= start)   # trim the buffer back off
  dates       <- all_dates[in_period]
  n_dates     <- length(dates)
  n_intervals <- n_dates - 1
  
  is_infectious   <- infectious_all[, in_period, drop = FALSE]
  weighted_active <- weighted_active_all[, in_period, drop = FALSE]
  
  # cumulative infected animals, outbreak-wide (carried, not reset per period)
  infected_large <- vapply(dates, function(d)
    pmin(cumulative_at(cumulative_cases, "large_animals", d), pop_large), numeric(n_subdistricts))
  infected_small <- vapply(dates, function(d)
    pmin(cumulative_at(cumulative_cases, "small_animals", d), pop_small), numeric(n_subdistricts))
  
  if (has_vaccination) {
    vaccinated_large <- vapply(dates, function(d) vaccinated_at("large", d), numeric(n_subdistricts))
    vaccinated_small <- vapply(dates, function(d) vaccinated_at("small", d), numeric(n_subdistricts))
  } else {
    vaccinated_large <- matrix(0, n_subdistricts, n_dates)
    vaccinated_small <- matrix(0, n_subdistricts, n_dates)
  }
  
  # events over each interval: state at t versus state at t+1
  state_start <- is_infectious[, -n_dates, drop = FALSE]
  state_end   <- is_infectious[, -1,       drop = FALSE]
  new_infection      <- (state_start == 0L & state_end == 1L)
  stayed_susceptible <- (state_start == 0L & state_end == 0L)
  
  # g(i,t) itself, before the b_inf exponent
  active_fraction <- weighted_active[, -n_dates, drop = FALSE] / pop_total
  
  infected_large   <- infected_large[,   seq_len(n_intervals), drop = FALSE]
  infected_small   <- infected_small[,   seq_len(n_intervals), drop = FALSE]
  vaccinated_large <- vaccinated_large[, seq_len(n_intervals), drop = FALSE]
  vaccinated_small <- vaccinated_small[, seq_len(n_intervals), drop = FALSE]
  
  dimnames(infected_large) <- dimnames(vaccinated_large) <-
    list(subdistrict_ids, as.character(dates[seq_len(n_intervals)]))
  
  ## susceptible animals under full immunity
  susceptible_large <- pmax(pop_large - infected_large - vaccinated_large, 0)
  susceptible_small <- pmax(pop_small - infected_small - vaccinated_small, 0)
  
  susceptible_large_novac <- pmax(pop_large - infected_large, 0)   # comparison only
  dimnames(susceptible_large) <- dimnames(susceptible_large_novac) <- dimnames(infected_large)
  
  ## SUSCEPTIBLE STATUS of the subdistrict itself, 1 = susceptible, 0 = already infectious.
  ## An infectious subdistrict cannot be infected again, so multiplying the hazard by
  ## this matrix switches it off. Same dimensions as every other daily component.
  susceptible_status <- 1L - is_infectious[, seq_len(n_intervals), drop = FALSE]
  dimnames(susceptible_status) <- dimnames(infected_large)
  
  # the kernel is built over ever-infectious rows only, which is the main speedup
  source_rows <- which(rowSums(is_infectious[, seq_len(n_intervals), drop = FALSE]) > 0)
  n_sources   <- length(source_rows)
  compact_row <- integer(n_subdistricts); compact_row[source_rows] <- seq_len(n_sources)
  self_pairs  <- compact_row[source_rows] + (source_rows - 1L) * n_sources  # i = j entries
  
  source_compact <- vector("list", n_intervals); source_global <- vector("list", n_intervals)
  new_index      <- vector("list", n_intervals); stayed_index  <- vector("list", n_intervals)
  
  for (t in seq_len(n_intervals)) {
    infectious          <- which(is_infectious[, t] == 1L)
    source_compact[[t]] <- compact_row[infectious]
    source_global[[t]]  <- infectious
    new_index[[t]]      <- which(new_infection[, t])
    stayed_index[[t]]   <- which(stayed_susceptible[, t])
  }
  
  n_zero_susceptible <- sum(susceptible_large[, n_intervals] == 0 & pop_large > 0)
  
  cat(sprintf("  dates %d, intervals %d\n", n_dates, n_intervals))
  cat(sprintf("  infectious at first date : %d subdistricts\n", sum(is_infectious[, 1])))
  cat(sprintf("  susceptible subdistricts : %d -> %d\n",
              sum(susceptible_status[, 1]), sum(susceptible_status[, n_intervals])))
  cat(sprintf("  new_infection %d, stayed_susceptible %d\n",
              sum(new_infection), sum(stayed_susceptible)))
  cat(sprintf("  infected animals   : %.0f -> %.0f\n",
              sum(infected_large[, 1]), sum(infected_large[, n_intervals])))
  cat(sprintf("  vaccinated animals : %.0f -> %.0f\n",
              sum(vaccinated_large[, 1]), sum(vaccinated_large[, n_intervals])))
  cat(sprintf("  susceptible animals: %.0f -> %.0f\n",
              sum(susceptible_large[, 1]), sum(susceptible_large[, n_intervals])))
  
  if (has_vaccination) {
    removed <- sum(susceptible_large_novac[, n_intervals]) - sum(susceptible_large[, n_intervals])
    cat(sprintf("  without vaccination : %.0f\n", sum(susceptible_large_novac[, n_intervals])))
    cat(sprintf("  removed by full immunity : %.0f (%.1f%%)\n",
                removed, 100 * removed / sum(susceptible_large_novac[, n_intervals])))
    cat(sprintf("  subdistricts with zero susceptible animals at period end : %d\n",
                n_zero_susceptible))
  }
  cat("\n")
  
  list(label = label, 
       start = start, 
       end = end,
       dates = dates[seq_len(n_intervals)],
       n_intervals = n_intervals, 
       day_gaps = as.numeric(diff(dates)),
    
       is_infectious = is_infectious,
       susceptible_status = susceptible_status,
       infected_large = infected_large,       
       infected_small = infected_small,
       vaccinated_large = vaccinated_large,   
       vaccinated_small = vaccinated_small,
       susceptible_large = susceptible_large, 
       susceptible_small = susceptible_small,
       susceptible_large_novac = susceptible_large_novac,
    
       new_infection = new_infection, 
       stayed_susceptible = stayed_susceptible,
       active_fraction = active_fraction, 
       distance_source  = distance_km[source_rows, , drop = FALSE],
       pop_ratio_source = pop_ratio[source_rows, , drop = FALSE],
       n_sources = n_sources, self_pairs = self_pairs,
       source_compact = source_compact, source_global = source_global,
       new_index = new_index, stayed_index = stayed_index,
       has_vaccination = has_vaccination)
}

##### 5. The three periods #####

pre_start <- min(daily_cases$date[daily_cases$date < config$vac_start])

dat_pre <- build_period(pre_start,       config$vac_start - 1, FALSE, "PRE-VACCINATION")
dat_w1  <- build_period(config$w1_start, config$w2_start - 1,  TRUE,  "FIRST WAVE")
dat_w2  <- build_period(config$w2_start, config$w2_end,        TRUE,  "SECOND WAVE")

##### ====================================================================== #####
##### 6. THE MODEL EQUATION                                                  #####
##### ====================================================================== #####
#
#   Hazard from infectious subdistrict i to subdistrict j, per day:
#
#       lambda_ij(t) = h(d_ij) * q(N_i, N_j) * g(i,t)^b_inf * f(j,t) * S_status_j(t)
#
#       h(d)          = k0 / (1 + (d / r0)^alpha)             distance kernel
#       q             = (N_i * N_j / N_bar^2)^c_pop           population scaling
#       g(i,t)        = (theta_L*A_L + theta_S*A_S) / N_i     infectivity of the source
#       f(j,t)        = (sigma_L*S_L + sigma_S*S_S) / N_j     susceptibility of the recipient
#       S_status_j(t) = 1 if j is susceptible, 0 if already infectious
#
#   Force of infection on j over an interval of length dt:
#
#       Lambda_j(t) = dt * sum over infectious i of lambda_ij(t)
#
#   which is one matrix product per day: a row vector of source infectivities
#   times the source-by-recipient matrix h*q, then multiplied elementwise by the
#   recipient's susceptibility, its susceptible status, and dt.
#
#   Contribution to the log likelihood:
#
#       S -> I :  log(1 - exp(-Lambda_j))
#       S -> S :  -Lambda_j
#
#   Free parameters : k0, r0, alpha, c_pop, b_inf
#   Fixed constants : theta_L, theta_S, sigma_L, sigma_S  (see config)
#   Full immunity   : S_L = pop_large - infected - vaccinated, floored at 0
#
#   The functions below ARE the equation, written on the natural scale. The
#   likelihood in Section 7 calls them; nothing is written twice.

# h(d) = k0 / (1 + (d/r0)^alpha)
distance_kernel <- function(distance, k0, r0, alpha) {
  k0 / (1 + (distance / r0)^alpha)
}

# q = (N_i * N_j / N_bar^2)^c_pop
population_scaling <- function(ratio, c_pop) {
  ratio^c_pop
}

# g(i,t)^b_inf, the source's infectivity
infectivity <- function(active_fraction, b_inf) {
  if (b_inf == 0) return(rep(1, length(active_fraction)))
  active_fraction[active_fraction <= 0] <- 1e-12
  active_fraction^b_inf
}

# f(j,t), the recipient's susceptibility, with epsilon = 1 already in susceptible_*
susceptibility <- function(susceptible_large, susceptible_small) {
  f <- (config$sigma_large * susceptible_large +
          config$sigma_small * susceptible_small) / pop_total
  f[f < config$f_floor] <- config$f_floor
  f
}

# h(d) * q(N_i, N_j) for every source-recipient pair. Depends on parameters only,
# so it is built once per likelihood evaluation rather than once per day.
pairwise_kernel <- function(dat, k0, r0, alpha, c_pop) {
  
  kernel <- distance_kernel(dat$distance_source, k0, r0, alpha) *
    population_scaling(dat$pop_ratio_source, c_pop)
  
  kernel[dat$self_pairs] <- 0     # no self-transmission
  kernel
}

# Lambda_j for every subdistrict on interval t. One matrix product, then three
# element wise multiplications: susceptibility, susceptible status, interval length.
interval_hazard <- function(dat, kernel, t, b_inf) {
  
  source_weight <- numeric(dat$n_sources)          # zero-padded over all ever-infectious rows
  sources       <- dat$source_compact[[t]]
  
  if (length(sources) > 0L)
    source_weight[sources] <- infectivity(dat$active_fraction[dat$source_global[[t]], t], b_inf)
  
  as.vector(source_weight %*% kernel) *            # sum_i h * q * g^b_inf
    susceptibility(dat$susceptible_large[, t], dat$susceptible_small[, t]) *
    dat$susceptible_status[, t] *
    dat$day_gaps[t]
}

##### 7. Negative log likelihood #####
#
# The only place a logarithm appears.

negative_loglik <- function(k0, r0, alpha, c_pop, b_inf, dat) {
  
  kernel <- pairwise_kernel(dat, k0, r0, alpha, c_pop)   # n_sources x n_subdistricts
  loglik <- 0
  
  for (t in seq_len(dat$n_intervals)) {
    
    hazard <- interval_hazard(dat, kernel, t, b_inf)     # Lambda_j(t)
    
    newly_infected <- dat$new_index[[t]]
    if (length(newly_infected) > 0L) {
      prob <- -expm1(-hazard[newly_infected])            # 1 - exp(-Lambda)
      if (any(!is.finite(prob) | prob <= 0)) return(1e10)
      loglik <- loglik + sum(log(prob))
    }
    
    escaped <- dat$stayed_index[[t]]
    if (length(escaped) > 0L) loglik <- loglik - sum(hazard[escaped])
    
    if (!is.finite(loglik)) return(1e10)
  }
  -loglik
}

##### 8. One likelihood function per period, parameters only #####

ll_pre <- function(k0, r0, alpha, c_pop, b_inf) negative_loglik(k0, r0, alpha, c_pop, b_inf, dat_pre)
ll_w1  <- function(k0, r0, alpha, c_pop, b_inf) negative_loglik(k0, r0, alpha, c_pop, b_inf, dat_w1)
ll_w2  <- function(k0, r0, alpha, c_pop, b_inf) negative_loglik(k0, r0, alpha, c_pop, b_inf, dat_w2)

##### 9. Fit each period #####

start_values <- list(k0 = 0.01, r0 = 7,    alpha = 2,    c_pop = 0.3,   b_inf = 0.5)
lower_bounds <-    c(k0 = 1e-6, r0 = 0.83, alpha = 0.01, c_pop = 0.001, b_inf = 0)
upper_bounds <-    c(k0 = 10,   r0 = 500,  alpha = 15,   c_pop = 10,    b_inf = 5)

optim_control <- list(iter.max = 2000, eval.max = 4000, rel.tol = 1e-8, x.tol = 1e-8)

fit_period <- function(likelihood, tag) {
  path <- file.path(config$out_dir, sprintf("fit_%s.rds", tag))
  
  if (file.exists(path)) 
    { cat(sprintf("[cached] %s\n", tag)) 
      return(readRDS(path)) }
  cat(sprintf("\n##### Fitting %s #####\n", toupper(tag))) 
  
  started <- Sys.time()
  
  fit <- mle2(likelihood, start = start_values, optimizer = "nlminb",
              lower = lower_bounds, upper = upper_bounds, control = optim_control)
  
  cat(sprintf("  %.1f min, LL = %.4f\n",
              as.numeric(difftime(Sys.time(), started, units = "mins")),
              as.numeric(logLik(fit))))
  
  saveRDS(fit, path)
  fit
}

fit_pre <- fit_period(ll_pre, "pre")
fit_w1  <- fit_period(ll_w1,  "wave1")
fit_w2  <- fit_period(ll_w2,  "wave2")

##### 10. Results #####

fits    <- list(pre = fit_pre, wave1 = fit_w1, wave2 = fit_w2)
periods <- list(pre = dat_pre, wave1 = dat_w1, wave2 = dat_w2)

fit_summary <- imap_dfr(fits, function(fit, name) tibble(
  period     = name,
  logLik     = round(as.numeric(logLik(fit)), 3),
  aic        = round(AIC(fit), 3),
  n_par      = length(bbmle::coef(fit)),
  new_events = sum(periods[[name]]$new_infection)))

cat("\n##### Fit summary #####\n")
print(as.data.frame(fit_summary), row.names = FALSE)
cat(sprintf("\nLL_FULL = %.3f\n", sum(fit_summary$logLik)))

estimates <- imap_dfr(fits, function(fit, name) {
  coefs <- bbmle::coef(fit)
  tibble(period = name, parameter = names(coefs), estimate = signif(as.numeric(coefs), 4))
})

cat("\n##### Parameter estimates #####\n")
print(as.data.frame(estimates), row.names = FALSE)

##### 11. Profile likelihood 95% CI #####

profile_dir <- file.path(config$out_dir, "profile")
if (!dir.exists(profile_dir)) dir.create(profile_dir, recursive = TRUE)

parameters <- names(start_values)
ci_path    <- file.path(profile_dir, "profile_ci_95.csv")

##### 11.0 Reuse any whole-period profile already on disk #####

for (tag in names(fits)) {
  old <- file.path(profile_dir, sprintf("profile_%s.rds", tag))
  if (!file.exists(old)) next
  prof <- try(readRDS(old), silent = TRUE)
  if (inherits(prof, "try-error")) next
  
  for (name in intersect(parameters, names(prof@profile))) {
    path <- file.path(profile_dir, sprintf("profile_%s_%s.rds", tag, name))
    if (file.exists(path)) next
    one <- prof; one@profile <- prof@profile[name]
    saveRDS(one, path)
    cat(sprintf("[recovered] %s / %s from %s\n", tag, name, basename(old)))
  }
}

##### 11.1 Profile one parameter, cached #####
profile_one <- function(object, tag, name) {
  
  path <- file.path(profile_dir, sprintf("profile_%s_%s.rds", tag, name))
  if (file.exists(path)) { cat(sprintf("[cached]    %s / %s\n", tag, name)); return(readRDS(path)) }
  
  standard_error <- try(sqrt(diag(vcov(object))), silent = TRUE)
  if (inherits(standard_error, "try-error") || any(!is.finite(standard_error)))
    standard_error <- pmax(abs(bbmle::coef(object)) * 0.1, 1e-4)
  
  cat(sprintf("\n##### Profiling %s / %s #####\n", toupper(tag), name)); started <- Sys.time()
  
  prof <- profile(object,
                  which      = name,
                  std.err    = standard_error,
                  alpha      = 0.01,
                  maxsteps   = 100,
                  del        = 0.25,     # step, in standard errors
                  try_harder = TRUE,     # keep going past a failed refit
                  prof.lower = lower_bounds,
                  prof.upper = upper_bounds,
                  lower      = lower_bounds,
                  upper      = upper_bounds,
                  optimizer  = "nlminb",
                  control    = optim_control)
  
  saveRDS(prof, path)                    # <- written before anything else can fail
  cat(sprintf("  %.1f min -> %s\n",
              as.numeric(difftime(Sys.time(), started, units = "mins")), basename(path)))
  prof
}

##### 11.2 One interval from one profile #####

ci_row <- function(prof, object, tag, name, level = 0.95) {
  
  interval <- try(confint(prof, level = level), silent = TRUE)
  method   <- "profile"
  
  if (inherits(interval, "try-error")) {
    interval <- try(confint(object, method = "quad", level = level)[name, ], silent = TRUE)
    method   <- "quadratic"
    if (inherits(interval, "try-error")) { interval <- c(NA, NA); method <- "failed" }
  }
  interval <- as.numeric(interval)       # a 1 x 2 matrix and a length-2 vector both work
  
  tibble(period    = tag,
         parameter = name,
         estimate  = signif(as.numeric(bbmle::coef(object)[[name]]), 4),
         lower     = signif(interval[1], 4),
         upper     = signif(interval[2], 4),
         method    = method)
}

##### 11.3 Run, saving after every parameter #####
profiles <- list(); rows <- list()

for (tag in names(fits)) {
  for (name in parameters) {
    key <- paste(tag, name, sep = "_")
    profiles[[key]] <- profile_one(fits[[tag]], tag, name)
    rows[[key]]     <- ci_row(profiles[[key]], fits[[tag]], tag, name)
    write.csv(bind_rows(rows), ci_path, row.names = FALSE)   # refreshed each time
  }
}

confidence_intervals <- bind_rows(rows)

cat("\n##### 95% profile likelihood confidence intervals #####\n")
print(as.data.frame(confidence_intervals), row.names = FALSE)
cat("\nNA = the profile never crossed the cutoff inside the bounds,",
    "so that side is unidentified.\n")


#########################################
# Kernel transmission plot
#########################################

library(bbmle); library(ggplot2)

## 1. Files -------------------------------------------------------------------
prof_dir  <- "D:/master/kelas/Thesis/projectR/data fix/model_per_period_fullimmune_edit/profile"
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