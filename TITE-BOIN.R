# ============================================================
# TITE-BOIN utilities
# ============================================================

select.mtd <- function(target, y, n, cutoff.eli = 0.95) {
  pava <- function(x, wt = rep(1, length(x))) {
    n0 <- length(x)
    if (n0 <= 1) return(x)
    if (any(is.na(x)) || any(is.na(wt))) {
      stop("Missing values in 'x' or 'wt' not allowed")
    }
    lvlsets <- 1:n0
    repeat {
      viol <- as.vector(diff(x)) < 0
      if (!any(viol)) break
      i <- min((1:(n0 - 1))[viol])
      lvl1 <- lvlsets[i]
      lvl2 <- lvlsets[i + 1]
      idx <- (lvlsets == lvl1 | lvlsets == lvl2)
      x[idx] <- sum(x[idx] * wt[idx]) / sum(wt[idx])
      lvlsets[idx] <- lvl1
    }
    x
  }
  
  ndose <- length(n)
  elimi <- rep(0, ndose)
  
  for (i in seq_len(ndose)) {
    if (n[i] > 2) {
      if (1 - pbeta(target, y[i] + 1, n[i] - y[i] + 1) > cutoff.eli) {
        elimi[i:ndose] <- 1
        break
      }
    }
  }
  
  if (elimi[1] == 1) {
    selectdose <- 99L
  } else {
    nadmis <- min(max(which(elimi == 0)), max(which(n != 0)))
    phat <- (y[1:nadmis] + 0.005) / (n[1:nadmis] + 0.01)
    phat.var <- (y[1:nadmis] + 0.005) * (n[1:nadmis] - y[1:nadmis] + 0.005) /
      ((n[1:nadmis] + 0.01)^2 * (n[1:nadmis] + 1.01))
    
    phat <- pava(phat, wt = 1 / phat.var)
    phat <- phat + (1:nadmis) * 1e-10
    selectdose <- sort(abs(phat - target), index.return = TRUE)$ix[1]
  }
  
  selectdose
}

# ------------------------------------------------------------
# BOIN boundaries from supplement
# default phi1 = 0.6*phi, phi2 = 1.4*phi
# ------------------------------------------------------------
boin_boundary <- function(phi,
                          phi1 = 0.6 * phi,
                          phi2 = 1.4 * phi) {
  if (phi <= 0 || phi >= 1) stop("phi must be in (0,1)")
  if (phi1 <= 0 || phi1 >= phi) stop("phi1 must satisfy 0 < phi1 < phi")
  if (phi2 <= phi || phi2 >= 1) stop("phi2 must satisfy phi < phi2 < 1")
  
  lambda_e <- log((1 - phi1) / (1 - phi)) /
    log(phi * (1 - phi1) / (phi1 * (1 - phi)))
  
  lambda_d <- log((1 - phi) / (1 - phi2)) /
    log(phi2 * (1 - phi) / (phi * (1 - phi2)))
  
  list(lambda_e = lambda_e, lambda_d = lambda_d,
       phi = phi, phi1 = phi1, phi2 = phi2)
}

# ------------------------------------------------------------
# Generate patient arrival times
# accrual_rate = patients per unit time
# ------------------------------------------------------------
gen_accrual_times <- function(n_patients,
                              accrual_rate,
                              start_time = 0,
                              dist = c("exponential", "fixed")) {
  dist <- match.arg(dist)
  
  if (n_patients <= 0) return(numeric(0))
  if (accrual_rate <= 0) stop("accrual_rate must be > 0")
  
  if (dist == "exponential") {
    interarrival <- rexp(n_patients, rate = accrual_rate)
  } else {
    interarrival <- rep(1 / accrual_rate, n_patients)
  }
  
  start_time + cumsum(interarrival)
}

# ------------------------------------------------------------
# Simulate patient-level toxicity and DLT time
# ------------------------------------------------------------
gen_patient_outcomes <- function(arrival_time,
                                 dose,
                                 p_true,
                                 window,
                                 dlt_time_dist = c("uniform", "weibull"),
                                 weib_shape = 2) {
  dlt_time_dist <- match.arg(dlt_time_dist)
  
  y <- rbinom(length(arrival_time), 1, p_true[dose])
  # y <- runif(length(arrival_time)) < p_true[dose]
  dlt_time <- rep(Inf, length(arrival_time))
  
  if (window <= 0) {
    dlt_time[y == 1] <- arrival_time[y == 1]
  } else if (dlt_time_dist == "uniform") {
    dlt_time[y == 1] <- arrival_time[y == 1] + runif(sum(y == 1), 0, window)
  } else {
    # truncated Weibull within [0, window]
    u <- runif(sum(y == 1))
    raw <- window * qweibull(u, shape = weib_shape, scale = 1) / qweibull(0.999, shape = weib_shape, scale = 1)
    raw <- pmin(raw, window)
    dlt_time[y == 1] <- arrival_time[y == 1] + raw
  }
  
  eval_time <- ifelse(is.finite(dlt_time), dlt_time, arrival_time + window)
  
  data.frame(
    id = seq_along(arrival_time),
    arrival_time = arrival_time,
    dose = dose,
    y = y,
    dlt_time = dlt_time,
    eval_time = eval_time
  )
}

# ------------------------------------------------------------
# At decision time t_now, summarize current dose data
# ------------------------------------------------------------
summarize_current_dose <- function(patient_df, dose_level, t_now, window) {
  dat <- patient_df[patient_df$dose == dose_level & patient_df$arrival_time <= t_now, , drop = FALSE]
  # browser()
  if (nrow(dat) == 0) {
    return(list(
      n = 0L, s = 0L, pending_n = 0L, pending_follow = numeric(0),
      observed_ids = integer(0), pending_ids = integer(0)
    ))
  }
  
  # observed if DLT occurred by now OR full assessment finished by now
  observed <- (dat$dlt_time <= t_now) | ((dat$arrival_time + window) <= t_now)
  pending  <- !observed
  
  s <- sum(dat$y == 1 & dat$dlt_time <= t_now)
  pending_follow <- pmax(0, pmin(t_now - dat$arrival_time[pending], window))
  
  list(
    n = nrow(dat),
    s = s,
    pending_n = sum(pending),
    pending_follow = pending_follow,
    observed_ids = dat$id[observed],
    pending_ids = dat$id[pending]
  )
}

# ------------------------------------------------------------
# TITE-BOIN decision rule from supplement
# ------------------------------------------------------------
tite_boin_next_dose <- function(current_dose,
                                ndose,
                                n,
                                s,
                                pending_follow,
                                window,
                                target,
                                cutoff.eli = 0.95,
                                lambda_e = NULL,
                                lambda_d = NULL,
                                alpha_prior = 0.5 * target,
                                beta_prior  = 1 - 0.5 * target,
                                elimi = rep(0L, ndose)) {
  if (is.null(lambda_e) || is.null(lambda_d)) {
    bd <- boin_boundary(target)
    lambda_e <- bd$lambda_e
    lambda_d <- bd$lambda_d
  }
  
  pending_n <- length(pending_follow)
  r <- n - pending_n
  STFT <- if (window > 0) sum(pmin(pending_follow, window) / window) else 0
  
  # highest admissible dose at this moment
  admissible <- which(elimi == 0L)
  if (length(admissible) == 0L) {
    return(list(
      next_dose = NA_integer_,
      action = "stop",
      eliminate = TRUE,
      STFT = STFT,
      pi_E = NA_real_,
      pi_D = NA_real_
    ))
  }
  max_admissible <- max(admissible)
  # overdose elimination for CURRENT dose
  eliminate <- FALSE
  if (n >= 3) {
    post_overtox <- 1 - pbeta(target, 1 + s, n - s + 1)
    if (post_overtox > cutoff.eli) {
      eliminate <- TRUE
    }
  }
  
  if (eliminate) {
    if (current_dose == 1L) {
      return(list(
        next_dose = NA_integer_,
        action = "stop",
        eliminate = TRUE,
        STFT = STFT,
        pi_E = NA_real_,
        pi_D = NA_real_
      ))
    } else {
      return(list(
        next_dose = current_dose - 1L,
        action = "de-escalate_eliminate",
        eliminate = TRUE,
        STFT = STFT,
        pi_E = NA_real_,
        pi_D = NA_real_
      ))
    }
  }
  
  # suspend accrual if > 50% pending
  if (n > 0 && pending_n / n > 0.5) {
    return(list(
      next_dose = current_dose,
      action = "suspend",
      eliminate = FALSE,
      STFT = STFT,
      pi_E = NA_real_,
      pi_D = NA_real_
    ))
  }
  
  # helper: escalate only if next higher dose is admissible
  safe_escalate <- function(current_dose, max_admissible) {
    cand <- current_dose + 1L
    if (cand <= max_admissible) {
      list(next_dose = cand, action = "escalate")
    } else {
      list(next_dose = current_dose, action = "stay")
    }
  }
  
  # no pending -> reduces to BOIN
  if (pending_n == 0) {
    phat <- s / n
    browser()
    if (phat <= lambda_e) {
      tmp <- safe_escalate(current_dose, max_admissible)
      next_dose <- tmp$next_dose
      action <- tmp$action
    } else if (phat >= lambda_d) {
      next_dose <- max(current_dose - 1L, 1L)
      action <- "de-escalate"
    } else {
      next_dose <- current_dose
      action <- "stay"
    }
    
    return(list(
      next_dose = next_dose,
      action = action,
      eliminate = FALSE,
      STFT = STFT,
      pi_E = NA_real_,
      pi_D = NA_real_
    ))
  }
  
  # supplement posterior mean pbar
  pbar <- (s + alpha_prior) / (r + alpha_prior + beta_prior)
  obs_rate <- s / n
  
  pi_E <- if (obs_rate < target) {
    pending_n - ((1 - pbar) / pbar) * (n * lambda_e - s)
  } else {
    Inf
  }
  
  pi_D <- if (obs_rate > target) {
    pending_n - ((1 - pbar) / pbar) * (n * lambda_d - s)
  } else {
    -Inf
  }
  
  if (STFT >= pi_E) {
    tmp <- safe_escalate(current_dose, max_admissible)
    next_dose <- tmp$next_dose
    action <- tmp$action
  } else if (STFT <= pi_D) {
    next_dose <- max(current_dose - 1L, 1L)
    action <- "de-escalate"
  } else {
    next_dose <- current_dose
    action <- "stay"
  }
  
  list(
    next_dose = next_dose,
    action = action,
    eliminate = FALSE,
    STFT = STFT,
    pi_E = pi_E,
    pi_D = pi_D
  )
}

# ============================================================
# Single TITE-BOIN trial
# ============================================================
simulate_tite_boin_trial <- function(p.true,
                                     target,
                                     ncohort = 10,
                                     cohortsize = 3,
                                     startdose = 1,
                                     window = 28,
                                     accrual_rate = 1/14,
                                     accrual_dist = c("exponential", "fixed"),
                                     cutoff.eli = 0.95,
                                     seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  
  accrual_dist <- match.arg(accrual_dist)
  
  ndose <- length(p.true)
  npts  <- ncohort * cohortsize
  
  bd <- boin_boundary(target)
  lambda_e <- bd$lambda_e
  lambda_d <- bd$lambda_d
  
  patient <- data.frame(
    id = seq_len(npts),
    arrival_time = rep(NA_real_, npts),
    dose = NA_integer_,
    y = NA_integer_,
    dlt_time = NA_real_,
    eval_time = NA_real_,
    cohort = ceiling(seq_len(npts) / cohortsize)
  )
  
  y_count <- rep(0, ndose)
  n_count <- rep(0, ndose)
  elimi   <- rep(0L, ndose)
  
  current_dose <- startdose
  earlystop <- FALSE
  i <- 1L
  t_enroll_base <- 0
  
  while (i <= npts) {
    
    # move down if current dose already eliminated
    while (current_dose > 1L && elimi[current_dose] == 1L) {
      current_dose <- current_dose - 1L
    }
    if (elimi[1] == 1L) {
      earlystop <- TRUE
      break
    }
    
    # -------- Stage 1: enroll ONE cohort ONCE --------
    remaining <- npts - i + 1L
    k <- min(cohortsize, remaining)
    idx <- i:(i + k - 1L)
    
    arr <- gen_accrual_times(
      n_patients = k,
      accrual_rate = accrual_rate,
      start_time = t_enroll_base,
      dist = accrual_dist
    )
    
    patient$arrival_time[idx] <- arr
    patient$dose[idx] <- current_dose
    
    out <- gen_patient_outcomes(
      arrival_time = arr,
      dose = rep(current_dose, k),
      p_true = p.true,
      window = window,
      dlt_time_dist = "uniform"
    )
    
    patient$y[idx] <- out$y
    patient$dlt_time[idx] <- out$dlt_time
    patient$eval_time[idx] <- out$eval_time
    
    # initial decision time:
    # use last arrival in this cohort as base for "next possible accrual time"
    t_now <- max(arr)
    # -------- Stage 2: re-evaluate SAME cohort until not suspend --------
    repeat {
      patient_obs <- patient[!is.na(patient$arrival_time) & !is.na(patient$dose), , drop = FALSE]
      summ <- summarize_current_dose(patient_obs, current_dose, t_now, window)
      
      res <- tite_boin_next_dose(
        current_dose = current_dose,
        ndose = ndose,
        n = summ$n,
        s = summ$s,
        pending_follow = summ$pending_follow,
        window = window,
        target = target,
        cutoff.eli = cutoff.eli,
        lambda_e = lambda_e,
        lambda_d = lambda_d,
        elimi = elimi
      )
      
      if (isTRUE(res$eliminate)) {
        elimi[current_dose:ndose] <- 1L
      }
      
      if (res$action == "stop" || elimi[1] == 1L) {
        earlystop <- TRUE
        break
      }
      
      if (res$action == "suspend") {
        dat_cur <- patient[
          !is.na(patient$dose) & patient$dose == current_dose,
          ,
          drop = FALSE
        ]
        
        future_times <- c(
          dat_cur$dlt_time[is.finite(dat_cur$dlt_time) & dat_cur$dlt_time > t_now],
          dat_cur$eval_time[is.finite(dat_cur$eval_time) & dat_cur$eval_time > t_now]
        )
        
        if (length(future_times) == 0L) {
          # safeguard against infinite loop
          break
        }
        
        t_now <- min(future_times)
        next
      }
      
      # non-suspend decision reached
      current_dose <- res$next_dose
      i <- max(idx) + 1L
      t_enroll_base <- t_now
      break
    }
    
    if (earlystop) break
  }
  
  assigned <- patient[!is.na(patient$dose), , drop = FALSE]
  trial_duration <- if (nrow(assigned) == 0) 0 else max(assigned$eval_time, na.rm = TRUE)
  
  for (d in seq_len(ndose)) {
    dat_d <- assigned[assigned$dose == d, , drop = FALSE]
    n_count[d] <- nrow(dat_d)
    y_count[d] <- sum(dat_d$y, na.rm = TRUE)
  }
  
  final_MTD <- if (earlystop && elimi[1] == 1L) {
    99L
  } else {
    select.mtd(target, y_count, n_count, cutoff.eli = cutoff.eli)
  }
  
  list(
    patient = assigned,
    y = y_count,
    n = n_count,
    elimi = elimi,
    final_MTD = final_MTD,
    earlystop = earlystop,
    lambda_e = lambda_e,
    lambda_d = lambda_d,
    trial_duration = trial_duration
  )
}

# ============================================================
# Operating characteristics
# ============================================================
get_oc_tite_boin <- function(target,
                             p.true,
                             ncohort = 10,
                             cohortsize = 3,
                             startdose = 1,
                             window = 28,
                             accrual_rate = 1/14,
                             accrual_dist = c("exponential", "fixed"),
                             cutoff.eli = 0.95,
                             ntrial = 1000,
                             seed = 1) {
  set.seed(seed)
  accrual_dist <- match.arg(accrual_dist)
  
  ndose <- length(p.true)
  
  Y <- matrix(0, nrow = ntrial, ncol = ndose)
  N <- matrix(0, nrow = ntrial, ncol = ndose)
  dselect <- integer(ntrial)
  duration <- numeric(ntrial)
  n_enrolled <- integer(ntrial)
  
  for (trial in seq_len(ntrial)) {
    fit <- simulate_tite_boin_trial(
      p.true = p.true,
      target = target,
      ncohort = ncohort,
      cohortsize = cohortsize,
      startdose = startdose,
      window = window,
      accrual_rate = accrual_rate,
      accrual_dist = accrual_dist,
      cutoff.eli = cutoff.eli
    )
    
    Y[trial, ] <- fit$y
    N[trial, ] <- fit$n
    dselect[trial] <- fit$final_MTD
    duration[trial] <- fit$trial_duration
    # n_enrolled[trial] <- fit$n_enrolled
  }
  
  selpercent <- sapply(seq_len(ndose), function(i) mean(dselect == i, na.rm = TRUE) * 100)
  stoppercent <- mean(dselect == 99, na.rm = TRUE) * 100
  
  cat("selection percentage at each dose level (%):\n")
  cat(formatC(selpercent, digits = 1, format = "f"), sep = "  ", "\n")
  
  cat("early stop percentage (%):\n")
  cat(formatC(stoppercent, digits = 1, format = "f"), "\n")
  
  cat("number of patients treated at each dose level:\n")
  cat(formatC(colMeans(N), digits = 1, format = "f"), sep = "  ", "\n")
  
  cat("number of toxicity observed at each dose level:\n")
  cat(formatC(colMeans(Y), digits = 1, format = "f"), sep = "  ", "\n")
  
  cat("average number of toxicities:",
      formatC(mean(rowSums(Y)), digits = 1, format = "f"), "\n")
  
  cat("average number of patients:",
      formatC(sum(N) / ntrial, digits = 2, format = "f"), "\n")
  
  cat("average trial duration:",
      formatC(mean(duration), digits = 1, format = "f"), "\n")
  
  invisible(list(
    selpercent = selpercent,
    stoppercent = stoppercent,
    avg_n = colMeans(N),
    avg_y = colMeans(Y),
    dselect = dselect,
    Y = Y,
    N = N,
    duration = duration
  ))
}

# ============================================================
# Example scenarios
# ============================================================
scenarios <- rbind(
  c(0.25, 0.4, 0.6, 0.8, 0.85)
  # c(0.18, 0.33, 0.52, 0.60, 0.70),
  # c(0.12, 0.20, 0.33, 0.40, 0.50),
  # c(0.01, 0.02, 0.03, 0.33, 0.50),
  # c(0.00, 0.00, 0.05, 0.10, 0.33),
  # c(0.45, 0.55, 0.65, 0.75, 0.85)
)

for (i in 1:nrow(scenarios)) {
  cat("\nScenario", i, "\n")
  get_oc_tite_boin(
    target = 0.25,
    p.true = scenarios[i, ],
    ncohort = 10,
    cohortsize = 3,
    startdose = 1,
    window = 3,
    accrual_rate = 1,   # one patient every 14 days on average
    accrual_dist = "exponential",
    cutoff.eli = 0.95,
    ntrial = 4000,
    seed = 100 + i
  )
}