# Complete Model with Antitrust and Antimonopoly
options(error=recover)
options(warn=2)

# RUN
run <- function(nIter = 100, nFirm = 8, setSeed = FALSE, kap = 1) {
  param_list <- setPara(setSeed, nFirm)
  list2env(param_list, envir = .GlobalEnv)
  firms  <<- setFirms(nFirm)
  market <<- setMarket(nFirm)
  outTech <<- list(c(max(firms$A),firms$A))
  outMS   <<- list(firms$q/sum(firms$q))
  outID   <<- list(c(1:nFirm))
  for (time in c(2:nIter)) iterate(time, kap)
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
    rin  = 0.5025*(an*cc/dL) * (2 * nFirm - 1) / (nFirm - 1),
    rim  = (0.5025*am*cc/dL) * (2 * nFirm - 1) / (nFirm - 1),
    
    # The mean productivity level of the frontier is reduced, as well as its growth rate
    # Less technologically dynamic environment
    tL   = 0.016,
    tG   = 0.005,
    
    tSd  = 0.01,
    Bank = 1,
    K    = 2* dL * (nFirm - 1) / (cc * (2 * nFirm - 1)),
    
    # MA parameters
    nMax  = 5,          # Max number of new firms
    nExo  = 0.1,        # Exogenous entry probability
    nPro  = 3,        # Profit elasticity of entry rate
    newS  = 0.75,       # Average entry size
    newSd = 0.75,       # Average std dev of entry size
    newA  = 0.75,       # Average tech level of new firms
    newAd = 1.4,          # Ave std dev of tech level of new firms
    minEntK = 2* dL * (nFirm - 1) / (2*nFirm* cc * (2 * nFirm - 1)),        # Min K stock of new firms
    minEntA = 0.1,      # Min tech level of new firms
    minNFirm   = 0,
    
    # NEW PARAMETER FOR LOBBY PRESSION
    lambda= 0.1#0.0594
  )
}

# Firms now possess an id to identify them when exiting market 
# and to allow for mergers
setFirms <- function(nFirm) {
  firms <- data.frame(matrix(0, nrow=nFirm, ncol=9))
  names(firms) <- c("id", "k", "A", "q", "profit", "negP", "I", "MS", "exitTh")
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
MA <- function(fs, kap, time) {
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
  for (i in seq_len(nrow(acquirers))) {
    acquiring <- acquirers[i, ]
    target <- all_firms[all_firms$id == acquiring$merge, ]
    if (nrow(target) == 0) next
    AA <- acquiring$A
    AT <- target$A
    AF <- (acquiring$A ^ alpha) * (target$A ^ (1 - alpha))
    if (AF > (acquiring$A + target$A)/2) {
      if (antitrust(all_firms, acquiring, target, kap, time) == 1){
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
        fuse_ids  <- c(fuse_ids, acquiring$id, target$id)
        cat("acquiring: ", acquiring$id, "\n")
        cat("target: ", target$id, "\n")
        print('MERGE')
        print("")
        all_firms <- rbind(
          all_firms[!(all_firms$id %in% c(acquiring$id, target$id)), ],
          newFirm
        )
      }
    }
  }
  all_firms$merge     <- NULL
  all_firms$acquiring <- NULL
  firms <<- all_firms
}

# ANTIMONOPOLY function
antimonopoly <- function(time){
  maxMS = 0.5
  i <- which(firms$MS >= maxMS)[1]
  if (!is.na(i)) {
    cat("Time of antimonopoly intervention: ", time)
    print("Firm under antimonopoly intervention:")
    print("")
    print(firms[i,])
    spl <- runif(1,0.3,0.7)
    newk <- c(firms$k[i]*spl, firms$k[i]*(1-spl))
    newA <- rep(firms$A[i], 2)
    newId <-max(firms$id)+(1:2)
    newq <- newProfit <- newI <- newMS<- newNegP <-rep(0, 2)
    newTH <-sample(3:10, 2, replace = TRUE)
    newFirms <- data.frame(newId, newk, newA, newq, newProfit, newNegP, newI, newMS, newTH)
    names(newFirms) <- c("id", "k", "A", "q", "profit", "negP", "I", "MS", "exitTh")
    print("New Firms established:")
    print(newFirms)
    print("")
    firms <<- rbind(firms[-i,], newFirms)
  }
}

# ANTITRUST function
antitrust <- function(firms, acquiring, target, kap, time){
  MS_other <- firms$MS[!(firms$id %in% c(acquiring$id, target$id))]
  MS_merged <- acquiring$MS + target$MS
  HHI_pre <- sum(firms$MS^2)
  HHI_post <- sum(MS_other^2)+MS_merged^2
  DELTA_HHI <- HHI_post-HHI_pre
  if((HHI_post/kap) < 0.15 | (DELTA_HHI/kap) < 0.01){
    return(1)
  }
  else{
    if(rbinom(1, 1, prob=(lambda)) == TRUE){
      return(1)
    }
    else{
      print("MERGE BLOCKED!")
      cat("Time of attempted merge: ", time, "\n")
      cat("potential acquirer: ", acquiring$id, "\n")
      cat("potential target: ", target$id, "\n")
      cat("\n")
      return(0)}
  }
}


# Iterate has been updated
iterate <- function(time, kap) {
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
  
  # M&A take place
  MA(firms, kap, time)

  # Exit firms
  exitFirms()
  
  # Enter new firms
  enterFirms()
  
  # ANTIMONOPOLY intervenes
  antimonopoly(time)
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
simul <- function(nRuns, nIter, kap, v) {
  iterations <- matrix(0, nrow = nIter, ncol = nRuns)
  for (i in 1:nRuns) {
    run(nIter, 42, FALSE, kap)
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
  return(ensemble$mean)
}


ensemble_AT_02 <- simul(500,101,0.2,"invSh")
ensemble_AT_05 <- simul(500,101,0.5,"invSh")
ensemble_AT_15 <- simul(500,101,1.5,"invSh")
ensemble_AT_20 <- simul(500,101,2,"invSh")
#ensemble_AT_01 <- simul(100,101,0.1,"A")
#ensemble_AT_2  <- simul(100,101,2,"A")
ensemble_MA <- as.data.frame(ensemble_MA)
ensemble_invSh <- data.frame(
  MA    = ensemble_MA$mean,
  AT_02 = ensemble_AT_02,
  AT_05 = ensemble_AT_05,
  #AT_1  = ensemble_AT_1,
  AT_15 = ensemble_AT_15,
  AT_20  = ensemble_AT_20
)
#ensemble_A_diff <- ensemble_A-ensemble_A$MA
#ensemble_P_diff <- ensemble_P-ensemble_P$MA
ensemble_K_diff <- ensemble_K-ensemble_K$MA

# Plot for MAvAT prices
n_kappa <- ncol(ensemble_P) - 1
base_colors <- c(
  "#FF6600",
  "#0047AB",
  "#00CC00",
  "#CC00CC"
)
lines_colors <- rep("", ncol(ensemble_P))
is_MA <- colnames(ensemble_P) == "MA"
lines_colors[is_MA] <- "red"
lines_colors[!is_MA] <- base_colors
line_width <- ifelse(is_MA, 4, 1.5)

plot(1:nrow(ensemble_P), ensemble_P[,1], type="n", main="Prices", xlab="Time", ylab="Price", ylim=range(ensemble_P))

for (i in 1:ncol(ensemble_P)) {
  lines(1:nrow(ensemble_P), ensemble_P[,i], col=lines_colors[i], lwd=line_width[i])
}

legend("topright", 
       legend=c("No antitrust", 
                as.expression(bquote(kappa == 0.2)), 
                as.expression(bquote(kappa == 0.5)),
                as.expression(bquote(kappa == 1.5)), 
                as.expression(bquote(kappa == 2))),
       col=lines_colors, 
       lty=1, 
       lwd=line_width,
       bty="n",      
       cex=0.8)


# plot(1:nrow(ensemble_P), ensemble_P[,1], type="n", main="Prices", xlab="Time", ylab="Price", ylim=range(ensemble_P))
# for (i in 1:ncol(ensemble_P)) {
#   is_MA <- colnames(ensemble_P)[i] == "MA"
#   lines(1:nrow(ensemble_P), ensemble_P[,i], col=if(is_MA) "red" else palette()[1+i%%8], lwd=if(is_MA) 4 else 1.5)
# }
# legend("topright", legend=c("No antitrust", as.expression(bquote(kappa == 0.1)), as.expression(bquote(kappa == 0.3)),
#                            as.expression(bquote(kappa == 1.5)), as.expression(bquote(kappa == 2))),
#        col=ifelse(colnames(ensemble_P)=="MA", "red", palette()[1+(1:ncol(ensemble_P)%%8)]), lty=1, lwd=ifelse(colnames(ensemble_P)=="MA", 4, 1.5))




# Plot for MAvAT tech
n_kappa <- ncol(ensemble_A) - 1
base_colors <- c(
  "#FF6600",
  "#0047AB",
  "#00CC00",
  "#CC00CC"
)
lines_colors <- rep("", ncol(ensemble_A))
is_MA <- colnames(ensemble_A) == "MA"
lines_colors[is_MA] <- "red"
lines_colors[!is_MA] <- base_colors
line_width <- ifelse(is_MA, 4, 1.5)

plot(1:nrow(ensemble_A), ensemble_A[,1], type="n", main="MAvAT average Productivities", xlab="Time", ylab="Average productivity", ylim=range(ensemble_A))

for (i in 1:ncol(ensemble_A)) {
  lines(1:nrow(ensemble_A), ensemble_A[,i], col=lines_colors[i], lwd=line_width[i])
}

legend("topleft", 
       legend=c("No antitrust", 
                as.expression(bquote(kappa == 0.2)), 
                as.expression(bquote(kappa == 0.5)),
                as.expression(bquote(kappa == 1.5)), 
                as.expression(bquote(kappa == 2))),
       col=lines_colors, 
       lty=1, 
       lwd=line_width,
       bty="n",      
       cex=0.8)

# plot(1:nrow(ensemble_A), ensemble_A[,1], type="n", main="Technological level", xlab="Time", ylab="Price", ylim=range(ensemble_A))
# for (i in 1:ncol(ensemble_A)) {
#   is_MA <- colnames(ensemble_A)[i] == "MA"
#   lines(1:nrow(ensemble_A), ensemble_A[,i], col=if(is_MA) "red" else palette()[1+i%%8], lwd=if(is_MA) 3 else 1)
# }
# legend("topleft", legend=c("No antitrust", as.expression(bquote(kappa == 0.1)), as.expression(bquote(kappa == 0.3)),
#                            as.expression(bquote(kappa == 1)), as.expression(bquote(kappa == 1.5)), as.expression(bquote(kappa == 2))),
#        col=ifelse(colnames(ensemble_A_diff)=="MA", "red", palette()[1+(1:ncol(ensemble_A_diff)%%8)]), lty=1, lwd=ifelse(colnames(ensemble_A_diff)=="MA", 3, 1))



# MAvAT tech differences
n_kappa <- ncol(ensemble_A_diff) - 1
base_colors <- c(
  "#FF6600",
  "#0047AB",
  "#00CC00",
  "#CC00CC"
)
lines_colors <- rep("", ncol(ensemble_A_diff))
is_MA <- colnames(ensemble_A_diff) == "MA"
lines_colors[is_MA] <- "red"
lines_colors[!is_MA] <- base_colors
line_width <- ifelse(is_MA, 4, 1.5)

plot(1:nrow(ensemble_A_diff), ensemble_A_diff[,1], type="n", main="MAvAT average Productivities", xlab="Time", ylab="Average productivity", ylim=range(ensemble_A_diff))

for (i in 1:ncol(ensemble_A_diff)) {
  lines(1:nrow(ensemble_A_diff), ensemble_A_diff[,i], col=lines_colors[i], lwd=line_width[i])
}

legend("topleft", 
       legend=c("No antitrust", 
                as.expression(bquote(kappa == 0.2)), 
                as.expression(bquote(kappa == 0.5)),
                as.expression(bquote(kappa == 1.5)), 
                as.expression(bquote(kappa == 2))),
       col=lines_colors, 
       lty=1, 
       lwd=line_width,
       bty="n",      
       cex=0.8)

# plot(1:nrow(ensemble_P_diff), ensemble_P_diff[,1], type="n", main="Prices differences", xlab="Time", ylab="Price differences from No antitrust", ylim=range(ensemble_P_diff))
# for (i in 1:ncol(ensemble_P_diff)) {
#   is_MA <- colnames(ensemble_P_diff)[i] == "MA"
#   lines(1:nrow(ensemble_P_diff), ensemble_P_diff[,i], col=if(is_MA) "red" else palette()[1+i%%8], lwd=if(is_MA) 3 else 1)
# }
# legend("bottomleft", legend=c("No antitrust", as.expression(bquote(kappa == 0.1)), as.expression(bquote(kappa == 0.3)),
#                               as.expression(bquote(kappa == 1.5)), as.expression(bquote(kappa == 2))),
#        col=ifelse(colnames(ensemble_P_diff)=="MA", "red", palette()[1+(1:ncol(ensemble_P_diff)%%8)]), lty=1, lwd=ifelse(colnames(ensemble_P_diff)=="MA", 3, 1))



# Plot for differences in prices in the MAvAT
n_kappa <- ncol(ensemble_P_diff) - 1
base_colors <- c(
  "#FF6600",
  "#0047AB",
  "#00CC00",
  "#CC00CC"
)
lines_colors <- rep("", ncol(ensemble_P_diff))
is_MA <- colnames(ensemble_P_diff) == "MA"
lines_colors[is_MA] <- "red"
lines_colors[!is_MA] <- base_colors
line_width <- ifelse(is_MA, 4, 2)

plot(1:nrow(ensemble_P_diff), ensemble_P_diff[,1], type="n", main="MAvAT price differences", xlab="Time", ylab="Price", ylim=range(ensemble_P_diff))

for (i in 1:ncol(ensemble_P_diff)) {
  lines(1:nrow(ensemble_P_diff), ensemble_P_diff[,i], col=lines_colors[i], lwd=line_width[i])
}

legend("bottomleft", 
       legend=c("No antitrust", 
                as.expression(bquote(kappa == 0.2)), 
                as.expression(bquote(kappa == 0.5)),
                as.expression(bquote(kappa == 1.5)), 
                as.expression(bquote(kappa == 2))),
       col=lines_colors, 
       lty=1, 
       lwd=line_width,
       bty="n",      
       cex=0.8)

# plot(1:nrow(ensemble_A_diff), ensemble_A_diff[,1], type="n", main="Tech differences", xlab="Time", ylab="Productivity differences from No antitrust", ylim=range(ensemble_A_diff))
# for (i in 1:ncol(ensemble_A_diff)) {
#   is_MA <- colnames(ensemble_A_diff)[i] == "MA"
#   lines(1:nrow(ensemble_A_diff), ensemble_A_diff[,i], col=if(is_MA) "red" else palette()[1+i%%8], lwd=if(is_MA) 3 else 1)
# }
# legend("topleft", legend=c("No antitrust", as.expression(bquote(kappa == 0.1)), as.expression(bquote(kappa == 0.3)),
#                            as.expression(bquote(kappa == 1)), as.expression(bquote(kappa == 1.5)), as.expression(bquote(kappa == 2))),
#                                          col=ifelse(colnames(ensemble_A_diff)=="MA", "red", palette()[1+(1:ncol(ensemble_A_diff)%%8)]), lty=1, lwd=ifelse(colnames(ensemble_A_diff)=="MA", 3, 1))


# Plot for capital in the MAvAT
n_kappa <- ncol(ensemble_K) - 1
base_colors <- c(
  "#FF6600",
  "#0047AB",
  "#00CC00",
  "#CC00CC"
)
lines_colors <- rep("", ncol(ensemble_K))
is_MA <- colnames(ensemble_K) == "MA"
lines_colors[is_MA] <- "red"
lines_colors[!is_MA] <- base_colors
line_width <- ifelse(is_MA, 4, 1.5)

plot(1:nrow(ensemble_K), ensemble_K[,1], type="n", xlab="Time", ylab="Capital stock", ylim=range(ensemble_K))

for (i in 1:ncol(ensemble_K)) {
  lines(1:nrow(ensemble_K), ensemble_K[,i], col=lines_colors[i], lwd=line_width[i])
}

legend("bottomleft", 
       legend=c("No antitrust", 
                as.expression(bquote(kappa == 0.2)), 
                as.expression(bquote(kappa == 0.5)),
                as.expression(bquote(kappa == 1.5)), 
                as.expression(bquote(kappa == 2))),
       col=lines_colors, 
       lty=1, 
       lwd=line_width,
       bty="n",      
       cex=0.8)


# Plot for number of firms in the MAvAT
n_kappa <- ncol(ensemble_N) - 1
base_colors <- c(
  "#FF6600",
  "#0047AB",
  "#00CC00",
  "#CC00CC"
)
lines_colors <- rep("", ncol(ensemble_N))
is_MA <- colnames(ensemble_N) == "MA"
lines_colors[is_MA] <- "red"
lines_colors[!is_MA] <- base_colors
line_width <- ifelse(is_MA, 4, 1.5)

plot(1:nrow(ensemble_N), ensemble_N[,1], type="n", main="MAvAT number of firms", xlab="Time", ylab="Number of firms", ylim=range(ensemble_N))

for (i in 1:ncol(ensemble_N)) {
  lines(1:nrow(ensemble_N), ensemble_N[,i], col=lines_colors[i], lwd=line_width[i])
}

legend("topright", 
       legend=c("No antitrust", 
                as.expression(bquote(kappa == 0.2)), 
                as.expression(bquote(kappa == 0.5)),
                as.expression(bquote(kappa == 1.5)), 
                as.expression(bquote(kappa == 2))),
       col=lines_colors, 
       lty=1, 
       lwd=line_width,
       bty="n",      
       cex=0.8)

# Plot for MAvAT profits
plot(1:nrow(ensemble_Profit), ensemble_N[,1], type="n", main="MAvAT profits", xlab="Time", ylab="Profit", ylim=range(ensemble_Profit))

for (i in 1:ncol(ensemble_Profit)) {
  lines(1:nrow(ensemble_Profit), ensemble_Profit[,i], col=lines_colors[i], lwd=line_width[i])
}

legend("topleft", 
       legend=c("No antitrust", 
                as.expression(bquote(kappa == 0.2)), 
                as.expression(bquote(kappa == 0.5)),
                as.expression(bquote(kappa == 1.5)), 
                as.expression(bquote(kappa == 2))),
       col=lines_colors, 
       lty=1, 
       lwd=line_width,
       bty="n",      
       cex=0.8)

# MAvAT investment
plot(1:nrow(ensemble_invSh), ensemble_invSh[,1], type="n", xlab="Time", ylab="Investment share of capital", ylim=range(ensemble_invSh))

for (i in 1:ncol(ensemble_invSh)) {
  lines(1:nrow(ensemble_invSh), ensemble_invSh[,i], col=lines_colors[i], lwd=line_width[i])
}

legend("topleft", 
       legend=c("No antitrust", 
                as.expression(bquote(kappa == 0.2)), 
                as.expression(bquote(kappa == 0.5)),
                as.expression(bquote(kappa == 1.5)), 
                as.expression(bquote(kappa == 2))),
       col=lines_colors, 
       lty=1, 
       lwd=line_width,
       bty="n",      
       cex=0.8)





# We use collec to create the various metrics of interest
collec <- function(variables, labels, nRuns, nIter, kap) {
  results <- lapply(variables, function(v) matrix(0, nrow = nIter, ncol = nRuns + 2))
  names(results) <- labels
  for (i in 1:nRuns) {
    run(nIter, 42, FALSE, kap)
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

rerun <- function(nRuns, nIter, kap) {
  out <- collec(
    variables = c(
      # 1. Best practice productivity (tF)
      "outTech[, 1]",
      # 2. Average productivity (capital-weighted)
      "market$A",
      # 3. Price
      "market$P",
      # 4. HI (equivalent number of firms, capital-weighted)
      "market$HI",
      # 5. Price dec
      "abs(market$P / market$P[1])",
      # 6. Price cost ratio
      "market$P*market$A/cc",
      # 7. Consumer surplus
      "market$CS"
    ),
    labels = c(
      "best practice", "average productivity", "price", "HI",  "price decrease",
      "price cost ratio", "consumer surplus"
    ),
    nRuns, nIter, kap
  )
  
  best_prac     <<- out[["best practice"]]
  av_prod       <<- out[["average productivity"]]
  price         <<- out[["price"]]
  HI            <<- out[["HI"]]
  price_dec     <<- out[["price decrease"]]
  pcr           <<- out[["price cost ratio"]]
  cs_surpls     <<- out[["consumer surplus"]]
}

# candle_kappa is the tool for montecarlo
candle_kappa <- function(nRuns = 100, nIter = 101, kapSeq = seq(0.1,2,0.1)) {
  varNames <- c(
    "best_prac", "av_prod", "price", "HI",  "price_dec", "pcr", "cs_surpls"
  )
  store <- lapply(varNames, function(v) list(
    means = numeric(length(kapSeq)),
    sds   = numeric(length(kapSeq))
  ))
  names(store) <- varNames
  
  for (idx in seq_along(kapSeq)) {
    kS <- kapSeq[idx]
    cat("kappa =", kS, "\n")
    rerun(nRuns, nIter, kS)
    
    for (v in varNames) {
      mat   <- get(v, envir = .GlobalEnv)
      nRows <- nrow(mat)
      store[[v]]$means[idx] <- mat[nRows, nRuns + 1]
      store[[v]]$sds[idx]   <- mat[nRows, nRuns + 2]
    }
  }
  
  candle_data <<- list(store = store, Seq = kapSeq, nRuns = nRuns)
  cat("Finished.\n")
  invisible(candle_data)
}

#candle creates candlestick plots
candle <- function(
    varName,
    ylab = NULL,
    main = NULL,
    col1 = rgb(0.5, 0.5, 0.5, 0.35),
    col2 = rgb(0.5, 0.5, 0.5, 0.2)
) {
  # if (!exists("candle_data")) stop("Execute first candle_collect().")
  kapSeq <- candle_data$Seq
  means   <- candle_data$store[[varName]]$means
  sds     <- candle_data$store[[varName]]$sds
  ymin <- min(means - 2 * sds, na.rm = TRUE)
  ymax <- max(means + 2 * sds, na.rm = TRUE)
  ypad <- (ymax - ymin) * 0.01
  if (is.null(ylab)) ylab <- varName
  if (is.null(main)) main <- paste("Candle plot:", varName)
  plot(kapSeq, means, type = "n",
       xlim = c(min(kapSeq) - 0.05, max(kapSeq) + 0.5),
       ylim = c(ymin - ypad, ymax + ypad),
       xlab = "kappa", ylab = ylab)
  hw <- 0.04
  for (idx in seq_along(kapSeq)) {
    xc <- kapSeq[idx]; m <- means[idx]; s <- sds[idx]
    rect(xc - hw, m - 2*s, xc + hw, m + 2*s, col = col2, border = NA)
    rect(xc - hw, m - s,   xc + hw, m + s,   col = col1, border = NA)
  }
  points(kapSeq, means, pch = 19, cex = 0.7, col = "black")
  invisible(list(kapSeq = kapSeq, means = means, sds = sds))
  legend("topright",
         legend = c("Ensemble Mean", "±1 SD Band", "±2 SD Band"),
         col = c("black", NA, NA),
         pch = c(16, NA, NA),
         fill = c(NA, adjustcolor("grey", 0.65), adjustcolor("grey", 0.4)),
         border = NA,
         bty = "n",
         cex = 1)
}

candle_filtered <- function(
    varName,
    maxKap = 2,
    ylab = NULL,
    main = NULL,
    col1 = rgb(0.5, 0.5, 0.5, 0.35),
    col2 = rgb(0.5, 0.5, 0.5, 0.2)
) {
  indices <- which(candle_data$Seq <= maxKap)
  kapSeq  <- candle_data$Seq[indices]
  means   <- candle_data$store[[varName]]$means[indices]
  sds     <- candle_data$store[[varName]]$sds[indices]
  ymin <- min(means - sds, na.rm = TRUE)
  ymax <- max(means + sds, na.rm = TRUE)
  ypad <- (ymax - ymin) * 0.01
  if (is.null(ylab)) ylab <- varName
  if (is.null(main)) main <- paste("Candle plot (Filtered):", varName)
  plot(kapSeq, means, type = "n",
       xlim = c(min(kapSeq) - 0.05, max(kapSeq) + 0.05),
       ylim = c(ymin - ypad, ymax + ypad),
       xlab = expression(kappa), ylab = ylab, main = main)
  hw <- (kapSeq[2] - kapSeq[1]) * 0.4
  for (idx in seq_along(kapSeq)) {
    xc <- kapSeq[idx]; m <- means[idx]; s <- sds[idx]
    rect(xc - hw, m - s,   xc + hw, m + s,   col = col1, border = NA)
  }
  points(kapSeq, means, pch = 19, cex = 0.7, col = "black")
  legend("topleft", legend = c("Mean", "±1 SD"),
         fill = c(NA, col1), border = NA, bty = "n",
         pch = c(19, NA), col = c("black", NA))
}


# --- USE ---
# A single call collects everything:
#candle_kappa(nRuns = 500, nIter = 101, kapSeq = seq(0.1,2,0.1))

# Plot the candlestick for selected variable:
candle_filtered("best_prac",     ylab = "Best practice productivity")
candle_filtered("av_prod",       ylab = "Average productivity")
candle_filtered("HI",            ylab = "Equivalent number of firms (1/HHI)")
candle_filtered("price",         ylab = "Price")
candle_filtered("price_dec",  ylab = "Price decrease")
candle_filtered("pcr",  ylab = "Price cost ratio")
candle_filtered("cs_surpls",  ylab = "Consumer surplus")

#Saving for future reproduction
saveRDS(candle_data, "candle_data.rds")