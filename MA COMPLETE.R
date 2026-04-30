# Complete Model with Entry, Exit and M&A decisions
options(error=recover)
options(warn=2)

# We do not need candlestick plots here, so we directly initialise the model
run <- function(nIter = 100, nFirm = 8, setSeed = FALSE) {
  param_list <- setPara(setSeed, nFirm)
  list2env(param_list, envir = .GlobalEnv)
  firms  <<- setFirms(nFirm)
  market <<- setMarket(nFirm)
  outTech <<- list(c(max(firms$A),firms$A))
  outMS   <<- list(firms$q/sum(firms$q))
  outID   <<- list(c(1:nFirm))
  for (time in c(2:nIter)) iterate(time)
  # Re-make outTech and outMS
  outTech <<- remakeTech()
  outMS   <<- remakeMS()
  
  # Plot results
  #pMarket()
  pTech()
  #pAccum()
  pMS()
}

# We adjust parameters for our desired experimental conditions.
# We also add the parameters needed for new model's features
setPara <- function(setSeed, nFirm) {
  if (setSeed == TRUE) set.seed(67)
  cc   <- 0.4
  an   <- 0.1250*2
  am   <- 1.250/4
  dL   <- 67.000
  list(
    # The cost of capital is reduced to relieve firms from financial pressure
    cc   = cc,
    
    an   = an,
    am   = am,
    
    # Depreciation rate is increased for a more relevant output restriction
    dep  = 0.040,
    
    dL   = dL,
    dG   = 0.0,
    
    # R&D expenditure parameters are changed accordingly
    rin  = (0.5025*an*cc/dL) * (2 * nFirm - 1) / (nFirm - 1),
    rim  = (0.5025*am*cc/dL) * (2 * nFirm - 1) / (nFirm - 1),
    
    # The mean productivity level of the frontier is reduced, as well as its growth rate
    # Less technologically dynamic environment
    tL   = 0.016,
    tG   = 0.005,
    
    tSd  = 0.01,
    Bank = 1,
    K    = 2* dL * (nFirm - 1) / (cc * (2 * nFirm - 1)),
    
    # NEW parameters
    nMax  = 5,          # Max number of new firms
    nExo  = 0.1,        # Exogenous entry probability
    nPro  = 3,        # Profit elasticity of entry rate
    newS  = 0.75,       # Average entry size
    newSd = 0.75,       # Average std dev of entry size
    newA  = 0.75,       # Average tech level of new firms
    newAd = 1.4,          # Ave std dev of tech level of new firms
    minEntK = 2* dL * (nFirm - 1) / (2*nFirm* cc * (2 * nFirm - 1)),        # Min K stock of new firms
    minEntA = 0.1,      # Min tech level of new firms
    minNFirm   = 0
  )
}

# Firms now possess an id to identify them when exiting market 
# and to allow for mergers
setFirms <- function(nFirm) {
  firms <- data.frame(matrix(0, nrow=nFirm, ncol=9))
  names(firms) <- c("id","k","A","q","profit","negP","I","MS","exitTh")
  firms$id       <- c(1:nFirm)        # Firms' id number
  firms$k        <- K/nFirm           # Capital stock
  firms$A        <- exp(tL)           # Technology
  firms$q        <- firms$k*firms$A   # Output
  price          <- dL/sum(firms$q)   # Product price
  firms$profit   <- (price * firms$A) - cc - rin - rim
  firms$negP     <- rep(0, nFirm)     # Performance counter
  firms$I        <- invest(price, firms$q, firms$A, firms$profit)
  firms$MS       <- firms$q/sum(firms$q)
  firms$exitTh   <- sample(3:10, nFirm, replace=TRUE)
  return(firms)
}

setMarket <- function(nFirm) {
  
  market <- data.frame(matrix(0, nrow = 0, ncol = 10))
  names(market) <- c(
    "Q", "P", "HI", "tF", "A", "Profit", "K", "invSh", "CS", "N")
  
  Q0       <- sum(firms$q)
  P0       <- dL / Q0
  
  market[1, ] <- c(
    Q0, P0,
    1 / sum((firms$q / Q0)^2),
    max(exp(rnorm(1, tL, tSd)), 0),
    sum(firms$k * firms$A) / sum(firms$k),
    sum(firms$k * firms$profit) / sum(firms$k),
    sum(firms$k),
    sum(firms$I) / sum(firms$k),
    dL * log(Q0),
    nrow(firms)
  )
  return(market)
}

invest <- function(P, q, A, profit) {
  ms     <- q / sum(q)
  cash   <- ifelse(profit < 0, dep + profit, dep + profit * (1 + Bank))
  desInv <- 1 + dep - (2 - ms) / ((P * A / cc) * (2 - 2 * ms))
  return((q / A) * pmax(0, pmin(cash, desInv)))
}

innDraw <- function(K) { rin * an * K > runif(length(K)) }
immDraw <- function(K)     { rim * am * K > runif(length(K)) }

# New firm entry function
enterFirms <- function() {
  nNew <- sum(runif(nMax) < (nExo + nPro*mean(firms$profit)))
  
  if (nNew > 0) {
    aveK <- ifelse(nrow(firms) > 1, mean(log(firms$k)), log(firms$k))
    sdK  <- ifelse(nrow(firms) > 1, sd(log(firms$k)),   0)
    aveA <- ifelse(nrow(firms) > 1, mean(log(firms$A)), log(firms$A))
    sdA  <- ifelse(nrow(firms) > 1, sd(log(firms$A)),   0)
    
    newId <- max(firms$id) + c(1:nNew)
    newk  <- max(minEntK, exp(rnorm(nNew, newS*aveK, newSd*sdK)))
    newA  <- max(minEntA, exp(rnorm(nNew, newA*aveA, newAd*sdA)))
    newq  <- newProfit <- newI <- newNP <- newMS <- rep(0, nNew)
    newTH <- sample(3:10, nNew, replace=TRUE)
    newFirms <- data.frame(newId, newk, newA, newq, newProfit, newNP, newI, newMS, newTH)
    names(newFirms) <- c("id", "k", "A", "q", "profit", "negP", "I", "MS", "exitTh")
    firms <<- rbind(firms, newFirms)
  }
}

# Exit function
exitFirms <- function(){
  survive <- !is.na(firms$negP) & (firms$negP < firms$exitTh)
  if (sum(survive, na.rm=TRUE) > minNFirm) firms <<- firms[survive,]
}

# M&A function
MA <- function(fs, time) {
  xi <- 1/((nrow(fs)**2))
  alpha <- 0.6
  fs$merge     <- 0
  fs$acquiring <- 0
  fs <- fs[sample(nrow(fs)), ]
  for (i in seq_len(nrow(fs))) {
    for (j in seq_len(nrow(fs))) {
      if (j == i) next
      if (fs$merge[j] != 0) next
      if (fs$merge[i] != 0) next
      if (rbinom(n = 1, size = 1, prob = xi) == 1) {
        fs$merge[i] <- fs$id[j]
        fs$merge[j] <- fs$id[i]
        if (fs$k[i] >= fs$k[j]) {
          fs$acquiring[i] <- 1
        } else {
          fs$acquiring[j] <- 1
        }
      }
    }
  }
  all_firms <- fs 
  new_id_counter <- max(all_firms$id)
  fuse_ids  <- c()
  acquirers <- all_firms[all_firms$acquiring == 1, ]
  if (nrow(acquirers) == 0) {
    all_firms$merge <- NULL
    all_firms$acquiring <- NULL
    firms <<- all_firms
    return(all_firms)
  }
  for (i in seq_len(nrow(acquirers))) {
    acquiring <- acquirers[i, ]
    target <- all_firms[all_firms$id == acquiring$merge, ]
    if (nrow(target) == 0) next
    AF <- (acquiring$A ^ alpha) * (target$A ^ (1 - alpha))
    if (length(AF) == 0) next
    if (AF > (acquiring$A + target$A)/2) {
      new_id_counter <- new_id_counter + 1
      newFirm <- data.frame(
        id        = acquiring$id,
        k         = acquiring$k + target$k,
        A         = AF,
        q         = 0,
        profit    = 0,
        negP      = 0,
        I         = 0,
        MS        = acquiring$MS + target$MS,
        exitTh    = sample(3:10, 1, replace = TRUE),
        merge     = 0,
        acquiring = 0
      )
      cat("Time of M&A: ", time, "\n")
      print('MERGE')
      fuse_ids  <- c(fuse_ids, acquiring$id, target$id)
      cat("acquiring: ", acquiring$id, "\n")
      cat("target: ", target$id, "\n")
      cat("new firm: ", newFirm$id, "\n")
      print("")
      all_firms <- rbind(
        all_firms[!(all_firms$id %in% c(acquiring$id, target$id)), ],
        newFirm
      )
    }
  }
  all_firms$merge     <- NULL
  all_firms$acquiring <- NULL
  firms <<- all_firms
}

# Iterate has been updated
iterate <- function(time) {
  nF    <- nrow(firms)
  
  innDr  <- innDraw(firms$k)
  immDr  <- immDraw(firms$k)
  
  id     <- firms$id 
  exitTh <- firms$exitTh
  
  k      <- pmax(0, firms$I + ((1 - dep) * firms$k))
  tMax   <- max(firms$A)
  tF     <- max(exp(rnorm(1, tL + ((time - 1) * tG), tSd)), market$tF[time - 1], tMax)
  Au     <- pmin(exp(rnorm(length(firms$A), tL + (time - 1) * tG, tSd)), tF)
  A      <- pmax(firms$A,
                 innDr * Au,
                 immDr * tMax)
  q      <- k * A
  Q      <- sum(q)
  P      <- (dL * (1 + dG)^(time - 1)) / Q
  
  # Adding explicit MS for ease of computation
  MS    <- q/Q
  
  HI     <- 1 / sum((q / Q)^2)
  
  profit <- (P * A) - cc - rin - rim
  I      <- invest(P, q, A, profit)
  negP <- pmax(0, firms$negP + ifelse(!is.na(profit) & profit>0, -1, 1))
  
  avePr  <- sum(k * profit) / sum(k)
  aveA   <- sum(k * A) / sum(k)
  sumK   <- sum(k)
  aveISh<- sum(I)/sum(k)
  N <- nrow(firms)
  CS     <- dL * (1 + dG)^(time - 1) * log(Q)
  
  firms         <<- data.frame(id, k, A, q, profit, negP, I, MS, exitTh)
  market[time,] <<- c(
    Q, P, HI, tF, aveA, avePr, sumK, aveISh, CS, N)
  
  outTech[[time]] <<- c(tF, A)
  outMS[[time]]   <<- q/Q
  outID[[time]]   <<- id
  
  #M&A take place
  MA(firms, time)
  
  # Exit firms
  exitFirms()
  
  # Enter new firms
  enterFirms()
}

### Spaghetti
pMarket <- function() {
  # Create a layout for plots
  # Four charts will be plotted on the same page
  layout(matrix(c(1,2,3,4), 2, 2, byrow = TRUE))
  plot(market$P, type="l", ylim=c(0, max(market$P)), main="Product price", xlab="Time", ylab="Price")
  #plot(market$HI, type="l", ylim=c(0, max(market$HI)),main="Concentration level", xlab="Time", ylab="1/HI")
  plot(log(market$tF), type="l", main="Technology frontier", xlab="Time", ylab="Frontier level (log)")
  #plot(log(market$A), type="l", main="Average productivity", xlab="Time", ylab="Average productivity (log)")
  plot(market$N, type = "l", ylim = c(0, max(market$N)), main = "Number of firms", xlab = "Time", ylab = "N")
  plot(market$CS, type="l", main="Consumer surplus", xlab="Time", ylab="CS")
}

pAccum <- function() {
  # Create a layout for plots
  # Four charts will be plotted on the same page
  layout(matrix(c(1,2,3,4), 2, 2, byrow = TRUE))
  plot(ma(growth(market$Q), 5), type="l", main="Output growth rate", xlab="Time", ylab="Growth rate, 5-year MA (%)")
  plot(ma(growth(market$K), 5), type="l", main="Capital stock growth rate", xlab="Time", ylab="Growth rate, 5-year MA (%)")
  plot(ma(100*(market$Profit), 5), type="l", main="Average profit rate", xlab="Time", ylab="Profit rate (%)")
  plot(ma(100*market$invSh, 5), type="l", main="Average investment rate", xlab="Time", ylab="Investment rate (%)")
}

pTech <- function() {
  x <- c(1:dim(outTech)[1])
  n <- dim(outTech)[2]
  layout(matrix(c(1), 1, 1))
  plot(x,outTech[,1], type="n", main="Technological level", xlab="Time", ylab="Technological level")
  for (i in c(1:n)) lines(x, outTech[,i], type="l", col=palette()[1+i%%8])
}

pMS <- function() {
  x <- c(1:dim(outMS)[1])
  n <- dim(outMS)[2]
  layout(matrix(c(1), 1, 1))
  y1 <- floor(100*min(apply(outMS, 1, minNA)))
  y2 <- ceiling(100*max(apply(outMS, 1, maxNA)))
  plot(x,100*outMS[,1], type="n", main="Market shares", ylim=c(y1, y2), xlab="Time", ylab="Market share (%)")
  for (i in c(1:n)) lines(x, 100*outMS[,i], type="l", col=palette()[2+i%%8])
}


# Additional auxiliary functions
growth <- function(a) {
  n <- length(a)
  g <- 100*log(a[c(2:n)]/a[1:(n-1)])
  return(g)
}

remakeTech <- function() {
  iter <- length(outID)
  maxID <- 1
  for (i in c(1:iter)) maxID <- max(c(maxID, 1+outID[[i]]))
  Tech <- matrix(NA, nrow=iter, ncol=maxID)
  for (i in c(1:iter)) Tech[i,c(1,1+outID[[i]])] <- outTech[[i]]
  return(Tech)
}

remakeMS <- function() {
  iter <- length(outID)
  maxID <- 1
  for (i in c(1:iter)) maxID <- max(c(maxID, outID[[i]]))
  MS <- matrix(NA, nrow=iter, ncol=maxID)
  for (i in c(1:iter)) MS[i,outID[[i]]] <- outMS[[i]]
  return(MS)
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



### For single nfirm simulation
simul <- function(nRuns, nIter, nFirm, v) {
  iterations <- matrix(0, nrow = nIter, ncol = nRuns)
  for (i in 1:nRuns) {
    run(nIter, nFirm, FALSE)
    iterations[, i] <- market[[v]]
  }
  ensemble <- list(
    mean = rowMeans(iterations),
    sd   = apply(iterations, 1, sd)
  )
  t       <- 1:nIter
  layout(1)
  ylim1 <- range(ensemble$mean + 2 * ensemble$sd, 
                 ensemble$mean - 2 * ensemble$sd)
  
  #PLOTTING
  plot(t, ensemble$mean, type = "n", ylim = ylim1,
       xlab = "t", ylab = v)
  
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
  return(ensemble)
}
ensemble_MA <- simul(500,101,42,"InvSh")
saveRDS(ensemble_MA, "ensemble_MA.rds")
write.csv(ensemble_MA, 'ensemble_MA.csv')

# For plotting
x <- c(1:nrow(market))
layout(matrix(c(1), 1, 1))
plot(x, market$HI, type="n", main="HHI", xlab="Time", ylab="Herfindahl equivalent number of firms")
run(101,42,TRUE)
lines(x, market$HI, col="red", lwd=4)
run(101,42,TRUE,0.2)
lines(x, market$HI, col="#FF6600", lwd=2)
run(101,42,TRUE,0.5)
lines(x, market$HI, col="#0047AB", lwd=2)
run(101,42,TRUE,1.5)
lines(x, market$HI, col="#00CC00", lwd=2)
run(101,42,TRUE,2)
lines(x, market$HI, col="#CC00CC", lwd=2)
legend("topright", 
       legend=c("No antitrust", 
                as.expression(bquote(kappa == 0.2)), 
                as.expression(bquote(kappa == 0.5)),
                as.expression(bquote(kappa == 1.5)), 
                as.expression(bquote(kappa == 2))),
       col=lines_colors, 
       lty=1, 
       lwd=2,
       bty="n",      
       cex=0.8)
