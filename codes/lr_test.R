####   Likelihood Ratio Test   #################
par5 <- c("k0", "r0", "alpha", "c_pop", "b_inf")

lrt_zero <- function(ll, fit, par, tag) {
  
  path <- file.path(config$out_dir, sprintf("lrt_%s_%s0.rds", tag, par))
  free <- setdiff(par5, par)
  
  f0 <- if (file.exists(path)) readRDS(path) else {
    
    f <- mle2(ll, start = as.list(bbmle::coef(fit)[free]),
              fixed = setNames(list(0), par), optimizer = "nlminb",
              lower = lower_bounds[free], upper = upper_bounds[free],
              control = optim_control)
    saveRDS(f, path); f
  }
  
  D <- 2 * (as.numeric(logLik(fit)) - as.numeric(logLik(f0)))
  data.frame(period = tag, null = paste(par, "= 0"), D = round(D, 2),
             p = signif(0.5 * pchisq(D, 1, lower.tail = FALSE), 3))
}

lrt_table <- rbind(
  lrt_zero(ll_pre, fit_pre, "c_pop", "pre"),
  lrt_zero(ll_w1,  fit_w1,  "c_pop", "wave1"),
  lrt_zero(ll_w2,  fit_w2,  "c_pop", "wave2"),
  lrt_zero(ll_pre, fit_pre, "b_inf", "pre"),
  lrt_zero(ll_w1,  fit_w1,  "b_inf", "wave1"),
  lrt_zero(ll_w2,  fit_w2,  "b_inf", "wave2"))
lrt_table

lrt_row <- function(fit, tag, par) {
  f0 <- readRDS(file.path(config$out_dir, sprintf("lrt_%s_%s0.rds", tag, par)))
  l1 <- as.numeric(logLik(fit)); l0 <- as.numeric(logLik(f0)); D <- 2 * (l1 - l0)
  data.frame(Period = tag, Null = paste(par, "= 0"), ll_full = round(l1, 2), ll_null = round(l0, 2),
             D = round(D, 2), p = signif(0.5 * pchisq(D, 1, lower.tail = FALSE), 2))
}
lrt_row

lrt_table <- rbind(lrt_row(fit_pre, "pre", "c_pop"), lrt_row(fit_w1, "wave1", "c_pop"), lrt_row(fit_w2, "wave2", "c_pop"),
                   lrt_row(fit_pre, "pre", "b_inf"), lrt_row(fit_w1, "wave1", "b_inf"), lrt_row(fit_w2, "wave2", "b_inf"))
lrt_table
# write.csv(lrt_table, "table_lrt.csv", row.names = FALSE)