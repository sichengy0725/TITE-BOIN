next_arrival_gap <- function(dist2, accrual) {
  if (dist2 == 1) {
    runif(1, 0, 2 / accrual)
  } else if (dist2 == 2) {
    rexp(1, rate = accrual)
  } else {
    stop("dist2 must be 1 (uniform) or 2 (exponential)")
  }
}

current_dose_summary_benchmark <- function(y, dv, t.enter, t.event, dose_level, t_now, maxt) {
  keep <- (dv == dose_level) & (t.enter <= t_now)
  
  if (!any(keep)) {
    return(list(
      n = 0L,
      s = 0L,
      pending_n = 0L,
      pending_follow = numeric(0)
    ))
  }
  
  enter_d <- t.enter[keep]
  event_d <- t.event[keep]
  y_d     <- y[keep]
  
  observed <- (enter_d + event_d) <= t_now
  follow   <- pmin(pmax(t_now - enter_d, 0), maxt)
  
  list(
    n = length(enter_d),                          # total treated at current dose
    s = sum(y_d[observed] == 1),                 # observed DLTs by t_now
    pending_n = sum(!observed),
    pending_follow = follow[!observed]
  )
}

global_elimination_benchmark <- function(y, dv, t.enter, t.event,
                                         ndose, target, cutoff.eli, t_now) {
  elimi <- rep(0L, ndose)
  
  for (dd in seq_len(ndose)) {
    keep <- (dv == dd) & (t.enter <= t_now)
    n_dd <- sum(keep)
    
    if (n_dd >= 3L) {
      enter_dd <- t.enter[keep]
      event_dd <- t.event[keep]
      y_dd     <- y[keep]
      
      observed_dd <- (enter_dd + event_dd) <= t_now
      s_dd <- sum(y_dd[observed_dd] == 1)
      
      post_overtox <- 1 - pbeta(target, s_dd + 1, n_dd - s_dd + 1)
      if (post_overtox > cutoff.eli) {
        elimi[dd:ndose] <- 1L
        break
      }
    }
  }
  
  elimi
}

tite_boin_move_only <- function(current_dose,
                                ndose,
                                n,
                                s,
                                pending_follow,
                                window,
                                target,
                                lambda_e = NULL,
                                lambda_d = NULL,
                                alpha_prior = 0.5 * target,
                                beta_prior  = 1 - 0.5 * target,
                                elimi = rep(0L, ndose),
                                suspend_cutoff = 0.5) {
  if (is.null(lambda_e) || is.null(lambda_d)) {
    bd <- boin_boundary(target)
    lambda_e <- bd$lambda_e
    lambda_d <- bd$lambda_d
  }
  
  pending_n <- length(pending_follow)
  r <- n - pending_n
  STFT <- if (window > 0) sum(pmin(pending_follow, window) / window) else 0
  
  admissible <- which(elimi == 0L)
  if (length(admissible) == 0L) {
    return(list(
      next_dose = NA_integer_,
      action = "stop",
      STFT = STFT,
      pi_E = NA_real_,
      pi_D = NA_real_
    ))
  }
  max_admissible <- max(admissible)
  
  safe_escalate <- function(dose_now, max_ok) {
    cand <- dose_now + 1L
    if (cand <= max_ok) {
      list(next_dose = cand, action = "escalate")
    } else {
      list(next_dose = dose_now, action = "stay")
    }
  }
  
  # TITE-BOIN accrual suspension
  if (n > 0 && pending_n / n > suspend_cutoff) {
    return(list(
      next_dose = current_dose,
      action = "suspend",
      STFT = STFT,
      pi_E = NA_real_,
      pi_D = NA_real_
    ))
  }
  
  # ordinary BOIN if no pending
  if (pending_n == 0L) {
    phat <- s / n
    
    if (phat <= lambda_e) {
      tmp <- safe_escalate(current_dose, max_admissible)
      return(list(
        next_dose = tmp$next_dose,
        action = tmp$action,
        STFT = STFT,
        pi_E = NA_real_,
        pi_D = NA_real_
      ))
    }
    
    if (phat >= lambda_d) {
      return(list(
        next_dose = max(current_dose - 1L, 1L),
        action = "de-escalate",
        STFT = STFT,
        pi_E = NA_real_,
        pi_D = NA_real_
      ))
    }
    
    return(list(
      next_dose = current_dose,
      action = "stay",
      STFT = STFT,
      pi_E = NA_real_,
      pi_D = NA_real_
    ))
  }
  
  # TITE-BOIN STFT rule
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
    return(list(
      next_dose = tmp$next_dose,
      action = tmp$action,
      STFT = STFT,
      pi_E = pi_E,
      pi_D = pi_D
    ))
  }
  
  if (STFT <= pi_D) {
    return(list(
      next_dose = max(current_dose - 1L, 1L),
      action = "de-escalate",
      STFT = STFT,
      pi_E = pi_E,
      pi_D = pi_D
    ))
  }
  
  list(
    next_dose = current_dose,
    action = "stay",
    STFT = STFT,
    pi_E = pi_E,
    pi_D = pi_D
  )
}
get_oc_tite_boin_benchmark_clock <- function(
    target,
    p.true,
    ncohort,
    cohortsize,
    maxt = 1,
    accrual = 3,
    dist1 = 1,   # 1=uniform, 2=Weibull, 3=log-logistic for time-to-tox
    dist2 = 2,   # 1=uniform, 2=exponential for interarrival
    alpha = 0.5,
    n.earlystop = 100,
    startdose = 1,
    cutoff.eli = 0.95,
    extrasafe = FALSE,
    offset = 0.05,
    maxpen = 0.5,
    ntrial = 1000,
    seed = 123
) {
  
  set.seed(seed)
  
  ndose <- length(p.true)
  
  # ----------------------------
  # helper: BOIN boundaries
  # ----------------------------
  boin_boundary_local <- function(target, p.saf = 0.6 * target, p.tox = 1.4 * target) {
    p.tox <- min(p.tox, 0.95)
    lambda_e <- log((1 - p.saf) / (1 - target)) /
      log(target * (1 - p.saf) / (p.saf * (1 - target)))
    lambda_d <- log((1 - target) / (1 - p.tox)) /
      log(p.tox * (1 - target) / (target * (1 - p.tox)))
    list(lambda_e = lambda_e, lambda_d = lambda_d)
  }
  
  bd <- boin_boundary_local(target)
  lambda_e <- bd$lambda_e
  lambda_d <- bd$lambda_d
  
  # ----------------------------
  # helper: next arrival gap
  # ----------------------------
  next_arrival_gap <- function(dist2, accrual) {
    if (dist2 == 1) {
      runif(1, 0, 2 / accrual)
    } else if (dist2 == 2) {
      rexp(1, rate = accrual)
    } else {
      stop("dist2 must be 1 (uniform) or 2 (exponential)")
    }
  }
  
  # ----------------------------
  # helper: isotonic regression
  # ----------------------------
  pava <- function(x, wt = rep(1, length(x))) {
    n <- length(x)
    if (n <= 1) return(x)
    lvlsets <- seq_len(n)
    repeat {
      viol <- diff(x) < 0
      if (!any(viol)) break
      i <- min(which(viol))
      lvl1 <- lvlsets[i]
      lvl2 <- lvlsets[i + 1]
      ilvl <- (lvlsets == lvl1 | lvlsets == lvl2)
      x[ilvl] <- sum(x[ilvl] * wt[ilvl]) / sum(wt[ilvl])
      lvlsets[ilvl] <- lvl1
    }
    x
  }
  
  # ----------------------------
  # helper: final MTD selection
  # ----------------------------
  select_mtd <- function(target, npts, ntox, cutoff.eli = 0.95,
                         extrasafe = FALSE, offset = 0.05) {
    y <- ntox
    n <- npts
    ndose <- length(n)
    elimi <- rep(0, ndose)
    
    for (i in seq_len(ndose)) {
      if (n[i] >= 3) {
        if (1 - pbeta(target, y[i] + 1, n[i] - y[i] + 1) > cutoff.eli) {
          elimi[i:ndose] <- 1
          break
        }
      }
    }
    
    if (extrasafe) {
      if (n[1] >= 3) {
        if (1 - pbeta(target, y[1] + 1, n[1] - y[1] + 1) > cutoff.eli - offset) {
          elimi[1:ndose] <- 1
        }
      }
    }
    
    if (elimi[1] == 1 || sum(n[elimi == 0]) == 0) {
      return(99L)
    }
    
    adm.set <- (n != 0) & (elimi == 0)
    adm.index <- which(adm.set)
    y.adm <- y[adm.set]
    n.adm <- n[adm.set]
    
    phat <- (y.adm + 0.05) / (n.adm + 0.1)
    phat.var <- (y.adm + 0.05) * (n.adm - y.adm + 0.05) /
      ((n.adm + 0.1)^2 * (n.adm + 1.1))
    
    phat <- pava(phat, wt = 1 / phat.var)
    phat <- phat + seq_along(phat) * 1e-10
    
    adm.index[which.min(abs(phat - target))]
  }
  
  # ----------------------------
  # helper: generate toxicity/time-to-tox
  # ----------------------------
  gen_tite <- function(dist = 1, n, pi, alpha = 0.5, Tobs = 1) {
    weib <- function(n, pi, pihalft, Tobs) {
      shape <- log(log(1 - pi) / log(1 - pihalft)) / log(2)
      scale_par <- -log(1 - pi) / (Tobs^shape)
      (-log(runif(n)) / scale_par)^(1 / shape)
    }
    
    llogit <- function(n, pi, pihalft, Tobs) {
      shape <- log((1 / (1 - pi) - 1) / (1 / (1 - pihalft) - 1)) / log(2)
      scale_par <- (1 / (1 - pi) - 1) / (Tobs^shape)
      ((1 / runif(n) - 1) / scale_par)^(1 / shape)
    }
    
    tox <- rep(0, n)
    t.tox <- rep(Tobs, n)
    
    if (dist == 1) {
      tox <- rbinom(n, 1, pi)
      ntox.st <- sum(tox)
      t.tox[tox == 1] <- runif(ntox.st, 0, Tobs)
    } else if (dist == 2) {
      pihalft <- alpha * pi
      t.tox <- weib(n, pi, pihalft, Tobs)
      tox[t.tox <= Tobs] <- 1
      t.tox[tox == 0] <- Tobs
    } else if (dist == 3) {
      pihalft <- alpha * pi
      t.tox <- llogit(n, pi, pihalft, Tobs)
      tox[t.tox <= Tobs] <- 1
      t.tox[tox == 0] <- Tobs
    } else {
      stop("dist1 must be 1, 2, or 3")
    }
    
    list(tox = tox, t.tox = t.tox)
  }
  
  # ----------------------------
  # helper: current-dose summary
  # n = total treated at current dose by t_now
  # s = observed DLTs by t_now
  # ----------------------------
  current_dose_summary <- function(y, dv, t.enter, t.event, dose_level, t_now, maxt) {
    keep <- (dv == dose_level) & (t.enter <= t_now)
    
    if (!any(keep)) {
      return(list(
        n = 0L,
        s = 0L,
        pending_n = 0L,
        pending_follow = numeric(0)
      ))
    }
    
    enter_d <- t.enter[keep]
    event_d <- t.event[keep]
    y_d <- y[keep]
    
    observed <- (enter_d + event_d) <= t_now
    follow <- pmin(pmax(t_now - enter_d, 0), maxt)
    
    list(
      n = length(enter_d),
      s = sum(y_d[observed] == 1),
      pending_n = sum(!observed),
      pending_follow = follow[!observed]
    )
  }
  
  # ----------------------------
  # helper: global overdose elimination
  # benchmark-style sweep over all doses
  # ----------------------------
  global_elimination <- function(y, dv, t.enter, t.event, ndose,
                                 target, cutoff.eli, t_now) {
    elimi <- rep(0L, ndose)
    
    for (dd in seq_len(ndose)) {
      keep <- (dv == dd) & (t.enter <= t_now)
      n_dd <- sum(keep)
      
      if (n_dd >= 3L) {
        enter_dd <- t.enter[keep]
        event_dd <- t.event[keep]
        y_dd <- y[keep]
        
        observed_dd <- (enter_dd + event_dd) <= t_now
        s_dd <- sum(y_dd[observed_dd] == 1)
        
        post_overtox <- 1 - pbeta(target, s_dd + 1, n_dd - s_dd + 1)
        if (post_overtox > cutoff.eli) {
          elimi[dd:ndose] <- 1L
          break
        }
      }
    }
    
    elimi
  }
  
  # ----------------------------
  # helper: TITE-BOIN movement only
  # ----------------------------
  tite_boin_move <- function(current_dose, ndose, n, s, pending_follow,
                             window, target, lambda_e, lambda_d,
                             elimi, maxpen = 0.5,
                             alpha_prior = 0.5 * target,
                             beta_prior = 1 - 0.5 * target) {
    pending_n <- length(pending_follow)
    STFT <- if (window > 0) sum(pmin(pending_follow, window) / window) else 0
    
    admissible <- which(elimi == 0L)
    if (length(admissible) == 0L) {
      return(list(next_dose = NA_integer_, action = "stop"))
    }
    
    max_admissible <- max(admissible)
    
    safe_escalate <- function(dose_now, max_ok) {
      cand <- dose_now + 1L
      if (cand <= max_ok) {
        list(next_dose = cand, action = "escalate")
      } else {
        list(next_dose = dose_now, action = "stay")
      }
    }
    
    # suspend accrual
    if (n > 0 && pending_n / n > maxpen) {
      return(list(next_dose = current_dose, action = "suspend"))
    }
    
    # no pending => BOIN rule
    if (pending_n == 0L) {
      phat <- s / n
      
      if (phat <= lambda_e) {
        tmp <- safe_escalate(current_dose, max_admissible)
        return(tmp)
      } else if (phat >= lambda_d) {
        return(list(next_dose = max(current_dose - 1L, 1L), action = "de-escalate"))
      } else {
        return(list(next_dose = current_dose, action = "stay"))
      }
    }
    
    # TITE-BOIN STFT rule
    r <- n - pending_n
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
      return(tmp)
    } else if (STFT <= pi_D) {
      return(list(next_dose = max(current_dose - 1L, 1L), action = "de-escalate"))
    } else {
      return(list(next_dose = current_dose, action = "stay"))
    }
  }
  
  # ----------------------------
  # storage
  # ----------------------------
  Y <- matrix(0, nrow = ntrial, ncol = ndose)
  N <- matrix(0, nrow = ntrial, ncol = ndose)
  dselect <- integer(ntrial)
  durationV <- numeric(ntrial)
  nsuspendV <- integer(ntrial)
  
  # ============================================================
  # per-trial simulation
  # ============================================================
  for (trial in seq_len(ntrial)) {
    y <- numeric(0)         # toxicity indicator
    dv <- integer(0)        # assigned dose
    t.enter <- numeric(0)   # entry time
    t.event <- numeric(0)   # time to DLT or censoring at maxt
    
    n.d <- rep(0, ndose)
    y.d <- rep(0, ndose)
    
    t.decision <- 0
    d <- startdose
    earlystop <- FALSE
    elimi <- rep(0L, ndose)
    nsuspend <- 0L
    
    for (i in seq_len(ncohort)) {
      # move downward if current dose already eliminated
      while (d > 1L && elimi[d] == 1L) {
        d <- d - 1L
      }
      if (elimi[1] == 1L) {
        earlystop <- TRUE
        break
      }
      
      # ----------------------------
      # benchmark accrual logic
      # first patient enters at current decision time
      # rest are staggered by interarrival gaps
      # ----------------------------
      enter_new <- numeric(cohortsize)
      enter_new[1] <- t.decision
      
      if (cohortsize >= 2) {
        for (j in 2:cohortsize) {
          enter_new[j] <- enter_new[j - 1] + next_arrival_gap(dist2, accrual)
        }
      }
      
      obscohort <- gen_tite(
        dist = dist1,
        n = cohortsize,
        pi = p.true[d],
        alpha = alpha,
        Tobs = maxt
      )
      
      t.enter <- c(t.enter, enter_new)
      t.event <- c(t.event, obscohort$t.tox)
      y <- c(y, obscohort$tox)
      dv <- c(dv, rep(d, cohortsize))
      
      d.curr <- d
      t.decision <- tail(enter_new, 1)
      
      repeat {
        # benchmark decision-time update:
        # revisit at the next accrual opportunity
        if (i == ncohort) {
          t.decision <- t.decision + maxt
        } else {
          t.decision <- t.decision + next_arrival_gap(dist2, accrual)
        }
        
        # global elimination sweep over all doses
        elimi <- global_elimination(
          y = y, dv = dv, t.enter = t.enter, t.event = t.event,
          ndose = ndose, target = target,
          cutoff.eli = cutoff.eli, t_now = t.decision
        )
        
        if (extrasafe) {
          keep1 <- (dv == 1) & (t.enter <= t.decision)
          n1 <- sum(keep1)
          if (n1 >= 3) {
            obs1 <- (t.enter[keep1] + t.event[keep1]) <= t.decision
            s1 <- sum(y[keep1][obs1] == 1)
            if (1 - pbeta(target, s1 + 1, n1 - s1 + 1) > cutoff.eli - offset) {
              earlystop <- TRUE
              break
            }
          }
        }
        
        if (elimi[1] == 1L) {
          earlystop <- TRUE
          break
        }
        
        # if current dose eliminated, de-escalate immediately
        if (elimi[d.curr] == 1L) {
          lower_ok <- which(seq_len(ndose) < d.curr & elimi == 0L)
          if (length(lower_ok) == 0L) {
            earlystop <- TRUE
          } else {
            d <- max(lower_ok)
          }
          break
        }
        
        summ <- current_dose_summary(
          y = y, dv = dv, t.enter = t.enter, t.event = t.event,
          dose_level = d.curr, t_now = t.decision, maxt = maxt
        )
        
        if (summ$n >= n.earlystop) {
          break
        }
        
        res <- tite_boin_move(
          current_dose = d.curr,
          ndose = ndose,
          n = summ$n,
          s = summ$s,
          pending_follow = summ$pending_follow,
          window = maxt,
          target = target,
          lambda_e = lambda_e,
          lambda_d = lambda_d,
          elimi = elimi,
          maxpen = maxpen
        )
        
        if (res$action == "stop") {
          earlystop <- TRUE
          break
        }
        
        if (res$action == "suspend") {
          nsuspend <- nsuspend + 1L
          next
        }
        
        d <- res$next_dose
        break
      }
      
      if (earlystop) break
    }
    
    for (k in seq_len(ndose)) {
      y.d[k] <- sum(y[dv == k])
      n.d[k] <- sum(dv == k)
    }
    
    Y[trial, ] <- y.d
    N[trial, ] <- n.d
    durationV[trial] <- t.decision
    nsuspendV[trial] <- nsuspend
    
    if (earlystop) {
      dselect[trial] <- 99L
    } else {
      dselect[trial] <- select_mtd(
        target = target,
        npts = n.d,
        ntox = y.d,
        cutoff.eli = cutoff.eli,
        extrasafe = extrasafe,
        offset = offset
      )
    }
  }
  
  # ----------------------------
  # summary
  # ----------------------------
  selpercent <- sapply(seq_len(ndose), function(i) mean(dselect == i) * 100)
  stoppercent <- mean(dselect == 99) * 100
  npatients <- colMeans(N)
  ntox <- colMeans(Y)
  totaltox <- mean(rowSums(Y))
  totaln <- mean(rowSums(N))
  duration <- mean(durationV)
  
  out <- list(
    selpercent = selpercent,
    npatients = npatients,
    ntox = ntox,
    totaltox = totaltox,
    totaln = totaln,
    percentstop = stoppercent,
    duration = duration,
    sdduration = sd(durationV),
    nsuspend = mean(nsuspendV),
    dselect = dselect,
    Y = Y,
    N = N,
    durationV = durationV
  )
  
  class(out) <- "tite_boin_oc"
  return(out)
}

# ============================================================
# Scenarios from picture 1
# ============================================================
scenarios <- rbind(
  c(0.25, 0.40, 0.60, 0.80, 0.85),
  c(0.12, 0.25, 0.40, 0.60, 0.80),
  c(0.05, 0.12, 0.25, 0.40, 0.60),
  c(0.05, 0.08, 0.10, 0.25, 0.50),
  c(0.05, 0.08, 0.10, 0.12, 0.25)
)

colnames(scenarios) <- paste0("Dose ", 1:5)

# ============================================================
# Helper to print metrics like picture 2
# res should come from get_oc_tite_boin_benchmark_clock()
# ============================================================
print_oc_table <- function(res, p.true, scenario_id, digits = 1) {
  pct_treated <- 100 * res$npatients / res$totaln
  
  tab <- data.frame(
    Metric = c("True DLT rate", "Selection %", "% Pts Treated"),
    `Dose 1` = c(p.true[1], res$selpercent[1], pct_treated[1]),
    `Dose 2` = c(p.true[2], res$selpercent[2], pct_treated[2]),
    `Dose 3` = c(p.true[3], res$selpercent[3], pct_treated[3]),
    `Dose 4` = c(p.true[4], res$selpercent[4], pct_treated[4]),
    `Dose 5` = c(p.true[5], res$selpercent[5], pct_treated[5]),
    `# Patients` = c(NA, NA, res$totaln),
    `% Early Stopping` = c(NA, res$percentstop, NA),
    `Duration (months)` = c(NA, res$duration, NA),
    check.names = FALSE
  )
  
  num_cols <- setdiff(names(tab), "Metric")
  tab[num_cols] <- lapply(tab[num_cols], function(x) {
    ifelse(is.na(x), "", formatC(x, digits = digits, format = "f"))
  })
  
  cat("\n==============================\n")
  cat("Scenario", scenario_id, "\n")
  cat("==============================\n")
  print(tab, row.names = FALSE, right = TRUE)
}

# ============================================================
# Run all scenarios
# Adjust the design parameters here to match the benchmark
# ============================================================
all_res <- vector("list", nrow(scenarios))

# for (i in 1:nrow(scenarios)) {
#   res <- get_oc_tite_boin_benchmark_clock(
#     target = 0.25,
#     p.true = scenarios[i, ],
#     ncohort = 10,
#     cohortsize = 3,
#     maxt = 3,          # 3-month assessment window
#     accrual = 1,       # 1 patient per month
#     dist1 = 1,         # 1=uniform, 2=Weibull, 3=log-logistic
#     dist2 = 2,         # 1=uniform, 2=exponential interarrival
#     alpha = 0.5,
#     n.earlystop = 100,
#     startdose = 1,
#     cutoff.eli = 0.95,
#     extrasafe = FALSE,
#     offset = 0.05,
#     maxpen = 0.5,
#     ntrial = 4000,
#     seed = 100 
#   )
#   
#   all_res[[i]] <- res
#   print_oc_table(res, scenarios[i, ], scenario_id = i, digits = 2)
# }
