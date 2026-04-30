# Nelson Winter WIth K+S pricing
options(error=recover)
options(warn=2)

collec <- function(variables, labels, nRuns, nIter, nFirm) {
  results <- lapply(variables, function(v) matrix(0, nrow = nIter, ncol = nRuns + 2))
  names(results) <- labels
  for (i in 1:nRuns) {
    run(nIter, nFirm, FALSE)
    for (j in seq_along(variables)) {
      results[[j]][, i] <- eval(parse(text = variables[j]))
    }
  }
  for (j in seq_along(labels)) {
    results[[j]][, nRuns + 1] <- rowMeans(results[[j]][, 1:nRuns])
    results[[j]][, nRuns + 2] <- apply(results[[j]][, 1:nRuns], 1, sd)
  }
  return(results)
}

rerun <- function(nRuns, nIter, nFirm) {
  out <- collec(
    variables = c(
      # 1. Best practice productivity (tF)
      "outTech[, 1]",
      # 2. Average productivity (capital-weighted)
      "market$A",
      # 3. Average productivity gap: geometric mean cumulated of (A/tF - 1)
      "exp(cumsum(log(pmax(market$A / market$tF, 1e-10))) / seq_along(market$A)) - 1",
      # 4. Average price-cost margin (%)
      "100 * (market$P * market$A - cc) / (market$P * market$A)",
      # 5. Total net worth: sum over firms of (k * price-cost ratio - k) = k*(P*A/c - 1)
      "market$net_worth_tot",
      # 6. Price
      "market$P",
      # 7. Net worth difference: imitators - innovators
      "market$net_worth_imi - market$net_worth_inn",
      # 8. Innovators' capital share
      "market$cap_shr_inn",
      # 9. HI (equivalent number of firms, capital-weighted)
      "market$HI",
      # 10. Price dec
      "abs(market$P / market$P[1])",
      # 11. Price cost ratio
      "market$P*market$A/cc"
    ),
    labels = c(
      "best_prac", "av_prod", "prod_gap", "pcm", "net_worth_tot",
      "price", "netw_diff", "cap_shr_inn", "HI",  "price_dec", "pcr"
    ),
    nRuns, nIter, nFirm
  )
  
  best_prac     <<- out[["best_prac"]]
  av_prod       <<- out[["av_prod"]]
  prod_gap      <<- out[["prod_gap"]]
  pcm           <<- out[["pcm"]]
  net_worth_tot <<- out[["net_worth_tot"]]
  price         <<- out[["price"]]
  netw_diff     <<- out[["netw_diff"]]
  cap_shr_inn   <<- out[["cap_shr_inn"]]
  HI            <<- out[["HI"]]
  price_dec     <<- out[["price_dec"]]
  pcr           <<- out[["pcr"]]
}

candle_collect <- function(nRuns = 100, nIter = 101, firmSeq = 2:50, lastN = 1) {
  
  varNames <- c(
    "best_prac", "av_prod", "prod_gap", "cum_RnD",
    "ratio_inn_imi", "pcm", "net_worth_tot",
    "price", "inn_ex_recov", "netw_diff",
    "cap_shr_inn", "HI", "ex_ret", "cum_borrow", 
    "qshr_in1", "qshr_in2", "qshr_im1", "qshr_im2", "price_dec", "pcr"
  )
  
  store <- lapply(varNames, function(v) list(
    means = numeric(length(firmSeq)),
    sds   = numeric(length(firmSeq))
  ))
  names(store) <- varNames
  
  for (idx in seq_along(firmSeq)) {
    nF <- firmSeq[idx]
    cat("nFirm =", nF, "\n")
    rerun(nRuns, nIter, nF)
    
    for (v in varNames) {
      mat   <- get(v, envir = .GlobalEnv)
      nRows <- nrow(mat)
      if (lastN == 1) {
        store[[v]]$means[idx] <- mat[nRows, nRuns + 1]
        store[[v]]$sds[idx]   <- mat[nRows, nRuns + 2]
      } else {
        rows_sel <- max(1, nRows - lastN + 1):nRows
        store[[v]]$means[idx] <- mean(mat[rows_sel, nRuns + 1])
        store[[v]]$sds[idx]   <- sqrt(mean(mat[rows_sel, nRuns + 2]^2))
      }
    }
  }
  
  candle_data <<- list(store = store, firmSeq = firmSeq, nRuns = nRuns)
  cat("Finished.\n")
  invisible(candle_data)
}

candle <- function(
    varName,
    ylab = NULL,
    main = NULL,
    col1 = rgb(0.5, 0.5, 0.5, 0.35),
    col2 = rgb(0.5, 0.5, 0.5, 0.2)
) {
  if (!exists("candle_data")) stop("Execute first candle_collect().")
  firmSeq <- candle_data$firmSeq
  means   <- candle_data$store[[varName]]$means
  sds     <- candle_data$store[[varName]]$sds
  ymin <- min(means - 2 * sds, na.rm = TRUE)
  ymax <- max(means + 2 * sds, na.rm = TRUE)
  ypad <- (ymax - ymin) * 0.05
  if (is.null(ylab)) ylab <- varName
  if (is.null(main)) main <- paste("Candle plot:", varName)
  plot(firmSeq, means, type = "n",
       xlim = c(min(firmSeq) - 0.5, max(firmSeq) + 0.5),
       ylim = c(ymin - ypad, ymax + ypad),
       xlab = "Number of firms", ylab = ylab)
  hw <- 0.4
  for (idx in seq_along(firmSeq)) {
    xc <- firmSeq[idx]; m <- means[idx]; s <- sds[idx]
    rect(xc - hw, m - 2*s, xc + hw, m + 2*s, col = col2, border = NA)
    rect(xc - hw, m - s,   xc + hw, m + s,   col = col1, border = NA)
  }
  points(firmSeq, means, pch = 19, cex = 0.7, col = "black")
  invisible(list(firmSeq = firmSeq, means = means, sds = sds))
  legend("bottomright",
         legend = c("Ensemble Mean", "±1 SD Band", "±2 SD Band"),
         col = c("black", NA, NA),
         pch = c(16, NA, NA),
         fill = c(NA, adjustcolor("grey", 0.65), adjustcolor("grey", 0.4)),
         border = NA,
         bty = "n",
         cex = 1)
}

run <- function(nIter = 100, nFirm = 8, setSeed = FALSE) {
  param_list <- setPara(setSeed, nFirm)
  list2env(param_list, envir = .GlobalEnv)
  firms  <<- setFirms(nFirm)
  market <<- setMarket(nFirm)
  outTech <<- data.frame(matrix(c(max(firms$A), firms$A), nrow = 1, ncol = nFirm + 1))
  outMS   <<- data.frame(matrix(firms$q / sum(firms$q), nrow = 1, ncol = nFirm))
  outK    <<- data.frame(matrix(firms$k, nrow = 1, ncol = nFirm))
  outProfit <<- data.frame(matrix(firms$profit, nrow = 1, ncol = nFirm))
  outP    <<- data.frame(matrix(firms$p, nrow = 1, ncol = nFirm))
  outMUP  <<- data.frame(matrix(firms$markup, nrow = 1, ncol = nFirm))
  for (time in c(2:nIter)) iterate(time)
  # Plot results
  #pMarket()
  pTech()
  pMS()
  #pAccum()
  pK()
  pProfit()
  pPrice()
  pMUP()
  # Plot market shares and technological level variables by using
  # functions pMS() and pTech()
}

setPara <- function(setSeed, nFirm) {
  if (setSeed == TRUE) set.seed(123)
  list(
    rin  = (0.0095/2) * (2 * nFirm - 1) / (nFirm - 1),
    rim  = 0.00048 * (2 * nFirm - 1) / (nFirm - 1),
    cc   = 0.160,
    an   = 0.1250,
    am   = 1.250,
    dep  = 0.030,
    dL   = 67.000,
    dG   = 0.0,
    tL   = 0.160,
    tG   = 0.010,
    tSd  = 0.050,
    Bank = 1,
    K    = 837.5 * (nFirm - 1) / (2 * nFirm - 1),
    u    = 0.4,
    epsilon = 1.5
  )
}

setFirms <- function(nFirm) {
  firms <- data.frame(matrix(0, nrow = nFirm, ncol = 10))
  names(firms) <- c("k", "A", "q", "markup", "p", "profit", "I", "rn", "s", "s_1")
  firms$k      <- K / nFirm
  firms$A      <- exp(tL)
  #half         <- floor(nFirm / 2)
  firms$rn     <- c(rep(rin, nFirm))
  
  # initial markup
  firms$markup <- 0.1
  firms$p      <- (1 + firms$markup) * (cc + rim + firms$rn)
  
  # merit order
  p_min   <- min(firms$p)
  Q_D     <- dL / (p_min^epsilon)
  ord     <- order(firms$p)
  q_cap   <- (firms$k * firms$A)[ord]
  q_sold_sorted <- numeric(nFirm)
  demand_left   <- Q_D
  for (i in seq_len(nFirm)) {
    if (demand_left <= 0) break
    q_sold_sorted[i] <- min(q_cap[i], demand_left)
    demand_left       <- demand_left - q_sold_sorted[i]
  }
  q_sold        <- numeric(nFirm)
  q_sold[ord]   <- q_sold_sorted
  
  firms$q      <- q_sold
  firms$s      <- q_sold / sum(q_sold)
  firms$s_1    <- firms$s
  
  #Q0           <- sum(q_sold)
  #P0           <- sum(firms$p * q_sold) / Q0
  firms$profit <- firms$q * firms$p/firms$k - cc - firms$rn - rim
  firms$I      <- invest(firms$p, firms$q, firms$k, firms$profit)
  return(firms)
}

setMarket <- function(nFirm) {
  market <- data.frame(matrix(0, nrow = 0, ncol = 21))
  names(market) <- c(
    "Q", "P", "HI", "tF", "A", "Profit", "K", "invSh", "CS",
    "RnD", "borrow",
    "aveA_inn", "aveA_imi",
    "net_worth_tot", "net_worth_inn", "net_worth_imi",
    "cap_shr_inn",
    "qshr_in1", "qshr_in2", "qshr_im1", "qshr_im2"
  )
  
  inn_mask <- firms$rn > 0
  Q0       <- sum(firms$q)
  P0       <- sum(firms$p * firms$q) / Q0
  
  nw_firm  <- firms$k * (P0 * firms$A / cc - 1)
  nw_tot   <- sum(nw_firm)
  nw_inn   <- sum(nw_firm[inn_mask])
  nw_imi   <- if (any(!inn_mask)) sum(nw_firm[!inn_mask]) else NA
  cap_inn  <- sum(firms$k[inn_mask]) / sum(firms$k)
  aveA_inn <- sum(firms$k[inn_mask] * firms$A[inn_mask]) / sum(firms$k[inn_mask])
  aveA_imi <- if (any(!inn_mask)) sum(firms$k[!inn_mask] * firms$A[!inn_mask]) / sum(firms$k[!inn_mask]) else NA
  
  q_inn_sorted <- sort(firms$q[inn_mask],  decreasing = TRUE)
  q_imi_sorted <- sort(firms$q[!inn_mask], decreasing = TRUE)
  qshr_in1 <- if (length(q_inn_sorted) >= 1) q_inn_sorted[1] / Q0 else NA
  qshr_in2 <- if (length(q_inn_sorted) >= 2) q_inn_sorted[2] / Q0 else NA
  qshr_im1 <- if (length(q_imi_sorted) >= 1) q_imi_sorted[1] / Q0 else NA
  qshr_im2 <- if (length(q_imi_sorted) >= 2) q_imi_sorted[2] / Q0 else NA
  
  market[1, ] <- c(
    Q0, P0,
    1 / sum((firms$q / Q0)^2),
    max(exp(rnorm(1, tL, tSd)), 0),
    sum(firms$k * firms$A) / sum(firms$k),
    sum(firms$k * firms$profit) / sum(firms$k),
    sum(firms$k),
    sum(firms$I) / sum(firms$k),
    dL * log(Q0),
    rin * sum(firms$k[inn_mask]),
    0,
    aveA_inn, aveA_imi,
    nw_tot, nw_inn, nw_imi,
    cap_inn,
    qshr_in1, qshr_in2, qshr_im1, qshr_im2
  )
  return(market)
}

invest <- function(P, q, K, profit) {
  ms     <- q / sum(q)
  cash   <- ifelse(profit < 0, dep + profit, dep + profit * (1 + Bank))
  rho <- pmax((P * q / K) / cc, 1e-10)
  desInv <- 1 + dep - (2 - ms) / (rho * (2 - 2 * ms))
  return( K* pmax(0, pmin(cash, desInv)))
}

innDraw <- function(K, rn) { rn * an * K > runif(length(K)) }
immDraw <- function(K)     { rim * am * K > runif(length(K)) }


iterate <- function(time) {
  innDr  <- innDraw(firms$k, firms$rn)
  immDr  <- immDraw(firms$k)
  k      <- pmax(0, firms$I + ((1 - dep) * firms$k))
  tMax   <- max(firms$A)
  tF     <- max(exp(rnorm(1, tL + ((time - 1) * tG), tSd)), market$tF[time - 1], tMax)
  Au     <- pmin(exp(rnorm(length(firms$A), tL + (time - 1) * tG, tSd)), tF)
  A      <- pmax(firms$A, innDr * Au, immDr * tMax)
  
  mark_1 <- firms$markup
  # Markup 
  markup <- firms$markup * (1 + u * (firms$s - firms$s_1))
  markup <- pmax(markup, 0)
  rn     <- firms$rn
  p_i    <- (1 + markup) * (cc + rim + rn)
  s_1    <- firms$s
  # Market clearing per merit order 
  ord       <- order(p_i)
  p_sorted  <- p_i[ord]
  q_cap     <- k[ord] * A[ord]
  Q_D       <- dL * (1 + dG)^(time - 1) / (p_sorted[1]^epsilon)
  
  # Demand allocation
  q_sold_sorted <- numeric(length(p_i))
  demand_left   <- Q_D
  for (i in seq_along(p_sorted)) {
    if (demand_left <= 0) break
    q_sold_sorted[i] <- min(q_cap[i], demand_left)
    demand_left       <- demand_left - q_sold_sorted[i]
  }
  
  # Original order
  q_sold <- numeric(length(p_i))
  q_sold[ord] <- q_sold_sorted
  
  Q  <- sum(q_sold)
  # Average market price
  P  <- if (Q > 0) sum(p_i * q_sold) / pmax(Q, 1e-10) else 0
  
  # Market share on sold quantity
  s_new <- q_sold / pmax(Q, 1e-10)
  
  profit <- (p_i*q_sold)/k - cc - rn - rim
  HI     <- 1 / sum((s_new)^2)
  
  I      <- invest(p_i, q_sold, k, profit)
  
  avePr  <- sum(k * profit) / sum(k)
  aveA   <- sum(k * A) / sum(k)
  sumK   <- sum(k)
  aveISh <- sum(I) / sum(k)
  CS     <- dL * (1 + dG)^(time - 1) * log(Q)
  
  inn_mask <- rn > 0
  aveA_inn <- if (any(inn_mask))  sum(k[inn_mask]  * A[inn_mask])  / sum(k[inn_mask])  else NA
  aveA_imi <- if (any(!inn_mask)) sum(k[!inn_mask] * A[!inn_mask]) / sum(k[!inn_mask]) else NA
  
  nw_firm  <- k * (P * A / cc - 1)
  nw_tot   <- sum(nw_firm)
  nw_inn   <- if (any(inn_mask))  sum(nw_firm[inn_mask])  else NA
  nw_imi   <- if (any(!inn_mask)) sum(nw_firm[!inn_mask]) else NA
  
  cap_inn  <- sum(k[inn_mask]) / sumK
  borrow_t <- sum(pmax(0, I - pmax(0, profit) * k))
  
  q_inn_sorted <- sort(q_sold[inn_mask],  decreasing = TRUE)
  q_imi_sorted <- sort(q_sold[!inn_mask], decreasing = TRUE)
  qshr_in1 <- if (length(q_inn_sorted) >= 1) q_inn_sorted[1] / Q else NA
  qshr_in2 <- if (length(q_inn_sorted) >= 2) q_inn_sorted[2] / Q else NA
  qshr_im1 <- if (length(q_imi_sorted) >= 1) q_imi_sorted[1] / Q else NA
  qshr_im2 <- if (length(q_imi_sorted) >= 2) q_imi_sorted[2] / Q else NA
  
  firms <<- data.frame(k, A, q = q_sold, markup, p = p_i, profit, I, rn,
                       s = s_new, s_1 = s_1)
  
  market[time,] <<- c(
    Q, P, HI, tF, aveA, avePr, sumK, aveISh, CS,
    rin * sum(k[inn_mask]),
    borrow_t,
    aveA_inn, aveA_imi,
    nw_tot, nw_inn, nw_imi,
    cap_inn,
    qshr_in1, qshr_in2, qshr_im1, qshr_im2
  )
  outTech[time,] <<- c(tF, A)
  outMS[time,]    <<- q_sold / pmax(Q, 1e-10)
  outK[time,]    <<- k
  outProfit[time,]<<-profit
  outP[time, ]   <<- p_i
  outMUP[time, ] <<- markup/mark_1
}

# --- USE ---
# A single call collects everything:
candle_collect(nRuns = 100, nIter = 101, firmSeq = 2:50)

# Plot the candlestick for selected variable:
candle("av_prod",       ylab = "Average productivity")
candle("HI",            ylab = "Equivalent number of firms (1/HHI)")
candle("prod_gap",      ylab = "Average productivity gap")
candle("cum_RnD",       ylab = "Cumulative innovative R&D expenditure")
candle("ratio_inn_imi", ylab = "Av. productivity: innovators / imitators")
candle("pcm",           ylab = "Average price-cost margin (%)")
candle("net_worth_tot", ylab = "Total net worth")
candle("price",         ylab = "Price")
candle("inn_ex_recov",  ylab = "Innovation expense recovery rate")
candle("netw_diff",     ylab = "Net worth: imitators - innovators")
candle("cap_shr_inn",   ylab = "Innovators' capital share")
candle("ex_ret",        ylab = "Excess return rate (%)")
candle("cum_borrow",    ylab = "Cumulative borrowing")
candle("qshr_in1",      ylab = "Output share: largest innovator")
candle("qshr_in2",      ylab = "Output share: 2nd largest innovator")
candle("qshr_im1",      ylab = "Output share: largest imitator")
candle("qshr_im2",      ylab = "Output share: 2nd largest imitator")
candle("best_prac",     ylab = "Best practice productivity")
candle("price_dec",  ylab = "Price decrease")
candle("pcr",  ylab = "Price cost ratio")

simul <- function(nRuns, nIter, nFirm) {
  
  iterations <- matrix(0, nrow = nIter, ncol = nRuns)
  for (i in 1:nRuns) {
    run(nIter, nFirm, FALSE)
    iterations[, i] <- market$Q
  }
  
  ensemble <- list(
    mean = rowMeans(iterations),
    sd   = apply(iterations, 1, sd)
  )
  
  scores  <- apply(iterations, 2, function(col) {
    mean(abs(col - ensemble$mean) > 2 * ensemble$sd)
  })
  ranked  <- order(scores)
  typical <- ranked[1]
  extreme <- ranked[length(ranked)]
  
  t       <- 1:nIter
  #cummean <- function(x) cumsum(x) / seq_along(x)
  all_idx <- c(typical, extreme)
  cols    <- c("forestgreen", "firebrick")
  
  #op <- par(mfrow = c(1, 2), mar = c(4, 4, 3, 1))
  layout(1)
  
  ylim1 <- range(iterations[, all_idx],
                 ensemble$mean + 2 * ensemble$sd,
                 ensemble$mean - 2 * ensemble$sd)
  
  plot(t, ensemble$mean, type = "n", ylim = ylim1,
       xlab = "t", ylab = "Quantities sold")
  
  polygon(c(t, rev(t)),
          c(ensemble$mean + 2*ensemble$sd, rev(ensemble$mean - 2*ensemble$sd)),
          col = adjustcolor("grey", alpha.f = 0.25), border = NA)
  polygon(c(t, rev(t)),
          c(ensemble$mean + ensemble$sd, rev(ensemble$mean - ensemble$sd)),
          col = adjustcolor("grey", alpha.f = 0.65), border = NA)

  lines(t, ensemble$mean, col = "black", lwd = 2.5)
  
  legend("topright", 
         legend = c("Ensemble Mean", "±1 SD Band", "±2 SD Band"),
         col = c("black", NA, NA),
         lty = c(1, NA, NA),
         lwd = c(2.5, NA, NA),
         fill = c(NA, adjustcolor("grey", 0.65), adjustcolor("grey", 0.4)),
         border = NA,
         bty = "n",
         cex = 1)
  
  
  invisible(iterations)
}

### Spaghetti
# Graphics functions
pMarket <- function() {
  # Create a layout for plots
  # Four charts will be plotted on the same page
  layout(matrix(c(1,2,3,4), 2, 2, byrow = TRUE))
  plot(market$P, type="l", ylim=c(0, max(market$P)), main="Product price", xlab="Time", ylab="Price")
  plot(market$HI, type="l", ylim=c(0, max(market$HI)),main="Concentration level", xlab="Time", ylab="1/HI")
  plot(log(market$tF), type="l", main="Technology frontier", xlab="Time", ylab="Frontier level (log)")
  plot(log(market$A), type="l", main="Average productivity", xlab="Time", ylab="Average productivity (log)")
}

pAccum <- function() {
  # Create a layout for plots
  # Four charts will be plotted on the same page
  layout(matrix(c(1,2,3,4), 2, 2, byrow = TRUE))
  plot(ma(growth(market$Q), 5), type="l", main="Output growth rate", xlab="Time", ylab="Growth rate, 5-year MA (%)")
  plot(ma(growth(market$K), 5), type="l", main="Capital stock growth rate", xlab="Time", ylab="Growth rate, 5-year MA (%)")
  plot(ma(100*(market$Profit), 5), type="l", main="Average rofit rate", xlab="Time", ylab="Profit rate (%)")
  plot(ma(100*market$invSh, 5), type="l", main="Average investment rate", xlab="Time", ylab="Investment rate (%)")
}

pTech <- function() {
  x <- 1:nrow(outTech)
  n <- ncol(outTech) 
  
  layout(matrix(1, 1, 1))
  
  logData <- outTech
  y_min <- min(logData, na.rm = TRUE)
  y_max <- max(logData, na.rm = TRUE)
  
  plot(x, logData[, 1], type = "n", 
       xlab = "Time", ylab = "Productivity level",
       ylim = c(y_min, y_max + (y_max - y_min) * 0.2))
  
  if (n == 3) {
    lines(x, logData[, 1], col = "black", lwd = 4)
    lines(x, logData[, 3], col = "blue", lwd = 2, lty = 1)
    lines(x, logData[, 2], col = "red", lwd = 2, lty = 4)
    
    legend("topleft", 
           legend = c("Tech Frontier", "Firm 1", "Firm 2"),
           col = c("black", "blue", "red"), 
           lty = c(1,1,2), lwd = c(4, 3, 3), bty = "n", cex = 0.8)
    
  } else {
    colors <- c("black", rainbow(n - 1))
    for (i in 1:n) {
      lines(x, logData[, i], col = colors[i], 
            lwd = ifelse(i == 1, 4, 2))
    }
    legend("topleft", 
           legend = c("Frontier (tF)", "Firms"),
           col = c("black", "grey"), 
           lty = 1, lwd = c(4, 2), bty = "n", cex = 0.8)
  }
}
pMS <- function() {
  x <- 1:nrow(outMS)
  n <- ncol(outMS)
  
  layout(matrix(1, 1, 1))
  y1 <- floor(100 * min(outMS, na.rm = TRUE))
  y2 <- ceiling(100 * max(outMS, na.rm = TRUE))
  plot(x, 100 * outMS[, 1], type = "n", 
       ylim = c(y1, y2 + (y2 - y1) * 0.2), 
       xlab = "Time", ylab = "Market share (%)")
  if (n == 2) {
    lines(x, 100 * outMS[, 2], col = "blue", lwd = 2)
    lines(x, 100 * outMS[, 1], col = "red", lwd = 2)
    
    legend("topright", 
           legend = c("Firm 1", "Firm 2"),
           col = c("blue", "red"), 
           lty = 1, lwd = 3, bty = "n", cex = 0.8)
    
  } else {
    colors <- rainbow(n)
    for (i in 1:n) {
      lines(x, 100 * outMS[, i], type = "l", col = colors[i], lwd = 3)
    }
    
    legend("topright", 
           legend = paste("Firms"),
           col = colors, 
           lty = 1, lwd = 3, bty = "n", cex = 0.7)
  }
}

pK <- function() {
  x <- 1:nrow(outK)
  n <- ncol(outK)
  
  layout(matrix(1, 1, 1))
  y1 <- floor(min(outK, na.rm = TRUE))
  y2 <- ceiling(max(outK, na.rm = TRUE))
  plot(x, outK[, 1], type = "n", 
       ylim = c(y1, y2 + (y2 - y1) * 0.2), 
       xlab = "Time", ylab = "Capital")
  if (n == 2) {
    lines(x, outK[, 2], col = "blue", lwd = 2)
    lines(x, outK[, 1], col = "red", lwd = 2)
    
    legend("topright", 
           legend = c("Firm 1", "Firm 2"),
           col = c("blue", "red"), 
           lty = 1, lwd = 3, bty = "n", cex = 0.8)
    
  } else {
    colors <- rainbow(n)
    for (i in 1:n) {
      lines(x, outK[, i], type = "l", col = colors[i], lwd = 3)
    }
    
    legend("topright", 
           legend = paste("Firms"),
           col = colors, 
           lty = 1, lwd = 3, bty = "n", cex = 0.7)
  }
}

pProfit <- function() {
  x <- 1:nrow(outProfit)
  n <- ncol(outProfit)
  
  layout(matrix(1, 1, 1))
  y1 <- min(outProfit, na.rm = TRUE)
  y2 <- max(outProfit, na.rm = TRUE)
  plot(x, outProfit[, 1], type = "n", 
       ylim = c(y1*0.8, y2 + (y2 - y1) * 0.1), 
       xlab = "Time", ylab = "Profit")
  if (n == 2) {
    lines(x, outProfit[, 2], col = "blue", lwd = 2)
    lines(x, outProfit[, 1], col = "red", lwd = 2)
    
    legend("topright", 
           legend = c("Firm 1", "Firm 2"),
           col = c("blue", "red"), 
           lty = 1, lwd = 3, bty = "n", cex = 0.8)
    
  } else {
    colors <- rainbow(n)
    for (i in 1:n) {
      lines(x, outProfit[, i], type = "l", col = colors[i], lwd = 3)
    }
    
    legend("topright", 
           legend = paste("Firms"),
           col = colors, 
           lty = 1, lwd = 3, bty = "n", cex = 0.7)
  }
}

pPrice <- function() {
  x <- 1:nrow(outP)
  n <- ncol(outP)
  
  layout(matrix(1, 1, 1))
  y1 <- (min(outP, na.rm = TRUE))
  y2 <- (max(outP, na.rm = TRUE))
  plot(x, outP[, 1], type = "n", 
       ylim = c(y1, y2 + (y2 - y1) * 0.2), 
       xlab = "Time", ylab = "Price")
  if (n == 2) {
    lines(x, outP[, 2], col = "blue", lwd = 2)
    lines(x, outP[, 1], col = "red", lwd = 2)
    
    legend("topright", 
           legend = c("Firm 1", "Firm 2"),
           col = c("blue", "red"), 
           lty = 1, lwd = 3, bty = "n", cex = 0.8)
    
  } else {
    colors <- rainbow(n)
    for (i in 1:n) {
      lines(x, outP[, i], type = "l", col = colors[i], lwd = 3)
    }
    
    legend("topright", 
           legend = paste("Firms"),
           col = colors, 
           lty = 1, lwd = 3, bty = "n", cex = 0.7)
  }
}

pMUP <- function() {
  x <- 1:nrow(outMUP)
  n <- ncol(outMUP)
  
  layout(matrix(1, 1, 1))
  y1 <- min(outMUP, na.rm = TRUE)
  y2 <- max(outMUP, na.rm = TRUE)
  plot(x, outMUP[, 1], type = "n", 
       ylim = c(y1*0.8, y2 + (y2 - y1) * 0.1), 
       xlab = "Time", ylab = "Markup growth ratio")
  if (n == 2) {
    lines(x, outMUP[, 2], col = "blue", lwd = 2)
    lines(x, outMUP[, 1], col = "red", lwd = 2)
    
    legend("topright", 
           legend = c("Firm 1", "Firm 2"),
           col = c("blue", "red"), 
           lty = 1, lwd = 3, bty = "n", cex = 0.8)
    
  } else {
    colors <- rainbow(n)
    for (i in 1:n) {
      lines(x, outMUP[, i], type = "l", col = colors[i], lwd = 3)
    }
    
    legend("topright", 
           legend = paste("Firms"),
           col = colors, 
           lty = 1, lwd = 3, bty = "n", cex = 0.7)
  }
}

# Additional auxiliary functions
growth <- function(a) {
  n <- length(a)
  g <- 100*log(a[c(2:n)]/a[1:(n-1)])
  return(g)
}

minNA <- function(x) {
  return(min(x, na.rm=TRUE))
}

maxNA <- function(x) {
  return(max(x, na.rm=TRUE))
}

ma <- function(x, n) {
  r <- x
  if (n > 0) {
    s <- length(x)
    r <- rep(0, s+1-n)
    for (i in c(1:n)) r <- r + x[c(i:(s+i-n))]
    r <- r/n
  }
  return(r)
}