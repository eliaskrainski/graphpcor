
library(INLA)
library(graphpcor)

cc <- matrix(c( 1.0,  0.8, -0.5, -0.3,
                0.8,  1.0, -0.4,  0.2,
               -0.5, -0.4,  1.0,  0.5,
               -0.3,  0.2,  0.5,  1.0), 4)

sigmas <- c(2, 1, 0.5, 0.1)
(V <- diag(sigmas) %*% cc %*% diag(sigmas))

(uV <- chol(V))
(Q <- chol2inv(uV))
(uQ <- chol(Q))

theta1 <- c(log(diag(uQ)), t(uQ)[lower.tri(uQ)])
theta1

n <- nrow(V)
dof <- n+2

RR <- diag(sigmas) %*% toeplitz(n:1/n) %*% diag(sigmas)
RR
R <- c(diag(RR), RR[lower.tri(RR)])

W <- cgeneric(
    model = "Wishart",
    n = n,
    dof = dof,
    R = R
)

W

cgeneric_graph(W, optimize = TRUE)
cgeneric_graph(W)
cgeneric_initial(W)
cgeneric_prior(W, theta = theta1)
cgeneric_Q(W, theta = theta1)
all.equal(V, solve(as.matrix(cgeneric_Q(W, theta = theta1))))

(theta0 <- c(-log(diag(V)),
             log((1 + cc[lower.tri(cc)]) / (1 -cc[lower.tri(cc)]))))

th02v <- function(th,n){
    v <- diag(n)
    v[lower.tri(v)] <- 2*exp(th[-(1:n)])/(1+exp(th[-(1:n)]))-1
    v <- v+t(v)-diag(n)
    s <- exp(-th/2)
    diag(s,n)%*%v%*%diag(s,n)
}

all.equal(V, th02v(theta0,n))

dat0 <- data.frame(
    i = 1:n,
    y = rep(NA, n)
)

cinla <- list(int.strategy = 'eb')
cfam <- list(hyper = list(prec = list(initial = 10, fixed = TRUE)))
cmode0 <- list(theta = theta0, fixed = TRUE)
cmode1 <- list(theta = theta1, fixed = TRUE)

fit0 <- inla(
    y ~ 0 + f(i, model = paste0('iid', n, 'd'), order = n, n = n*1,
              hyper = list(theta1 = list(param = c(dof, R)))),
    data = dat0,
    control.family = cfam,
    control.inla = cinla,
    control.mode = cmode0
)

fit1 <- inla(
    y ~ 0 + f(i, model = 'iidkd', order = n, n = n*1,
              hyper = list(theta1 = list(param = c(dof, R)))),
    data = dat0,
    control.family = cfam,
    control.inla = cinla,
    control.mode = cmode1
)

fit2 <- inla(
    y ~ 0 + f(i, model = W),
    data = dat0,
    control.family = cfam,
    control.inla = cinla,
    control.mode = cmode1
)

inla_Q <- function(r) {
    r$.args$control.inla$int.strategy = 'eb'
    r$.args$control.compute$config = TRUE
    inla.rerun(r)$misc$configs$config[[1]]$Q
}

pp3 <- list(inla_Q(fit0),
            inla_Q(fit1),
            inla_Q(fit2))

pp3[[1]]

c(q12=all.equal(pp3[[1]], pp3[[2]]),
  q13=all.equal(pp3[[1]], pp3[[3]]))

cbind(fit0$mlik, fit1$mlik, fit2$mlik)

###
nrep <- 10
xx <- matrix(rnorm(nrep * n), nrep) %*% uV
str(xx)

dat1 <- data.frame(
    i = rep(1:n, each = nrep),
    r = rep(1:nrep, n),
    y = as.vector(xx)
)
str(dat1)

fit0r <- inla(
    y ~ 0 + f(i, model = paste0('iid',n,'d'), order = n, n = n, replicate = r,
              hyper = list(theta1 = list(param = c(dof, R)))),
    data = dat1,
    control.family = cfam,
    control.inla = cinla
)

fit1r <- inla(
    y ~ 0 + f(i, model = 'iidkd', order = n, n = n, replicate = r,
              hyper = list(theta1 = list(param = c(dof, R)))),
    data = dat1,
    control.family = cfam,
    control.inla = cinla,
    control.mode = list(theta = theta1)
)

fit2r <- inla(
    y ~ 0 + f(i, model = W, replicate = r),
    data = dat1,
    control.family = cfam,
    control.inla = cinla, 
    control.mode = list(theta = theta1)
)

fne <- c(grep("evaluations = ", fit0r$logfile, value = TRUE),
         grep("evaluations = ", fit1r$logfile, value = TRUE),
         grep("evaluations = ", fit2r$logfile, value = TRUE))
fne

fn <- as.integer(sapply(strsplit(fne, "= "), tail, 1))
fn

c(fit0r$cpu.used["Total"],
  fit1r$cpu.used["Total"],
  fit2r$cpu.used["Total"]) / fn

cbind(fit0r$mlik, fit1r$mlik, fit2r$mlik)

rbind(fit2r$mode$theta, fit1r$mode$theta)

(fit2r$mode$theta - fit1r$mode$theta)/abs(fit1r$mode$theta)

-1 + fit1r$summary.hyperpar[, 2] / fit2r$summary.hyperpar[, 2]

outfl <- 'W7comparesimulations.txt'
cat("m fn cpu tt thmae thmse\n", file = outfl)

inla.setOption(smtp = 'taucs', num.threads = 14, inla.call='remote')

for(isim in 1:20) {

    cat('simulation', isim, '\n')
    
### p = 7
    p <- 7
    (m.p <- p * (p-1)/2)
    
    thp <- rnorm(p+m.p, c(p:1/p, rnorm(m.p)))
    Lp <- diag(exp(thp[1:p])); Lp[lower.tri(Lp)] <- tail(thp,m.p)
    Lp
    Qp <- tcrossprod(Lp)
    
    round(solve(Qp)*100)
    round(cov(xx <- t(solve(t(Lp), matrix(rnorm(p*nrep), p))))*100)
    
    dof.p <- 2 + p
    RRm <- chol2inv(t(Lp)) ##toeplitz(p:1/p)
    Rm <- c(diag(RRm), RRm[lower.tri(RRm)])
    
    Wpo <- cgeneric("Wishart", n = p, dof = dof.p, R=Rm, useBartlett = FALSE)
    Wp <- cgeneric("Wishart", n = p, dof = dof.p, R=Rm, useBartlett = TRUE)
    
    cbind(old=c(Wpo$f$cgeneric$data$ints$useBartlett,
                Wp$f$cgeneric$data$ints$useBartlett),
          new=c(Wpo$f$cgeneric$data$doubles$lcprior,
                Wp$f$cgeneric$data$doubles$lcprior))
    
    datp <- data.frame(
        i = rep(1:p, each = nrep),
        r = rep(1:nrep, p),
        y = as.vector(xx)
    )

    cmdp <- list(theta = thp, restart = TRUE)

    t0 <- Sys.time()
    fitp <- inla(
        y ~ 0 + f(i, model = 'iidkd', order = p, n = p, replicate = r,
                  hyper = list(theta1 = list(param = c(dof.p, Rm)))), 
        data = datp,
        control.family = cfam,
        control.inla = cinla,
        control.mode = cmdp
    )

    t1 <- Sys.time()

    fitWpo <- inla(
        y ~ 0 + f(i, model = Wpo, replicate = r),
        data = datp,
        control.family = cfam,
        control.inla = cinla,
        control.mode = cmdp
    )
    
    t2 <- Sys.time()
    
    fitWp <- inla(
        y ~ 0 + f(i, model = Wp, replicate = r),
        data = datp,
        control.family = cfam,
        control.inla = cinla,
        control.mode = cmdp
    )
    
    ddt <- as.numeric(diff(c(t0, t1, t2, Sys.time())))
    ddt
    
    fnp0 <- c(grep("evaluations = ", fitp$logfile, value = TRUE),
              grep("evaluations = ", fitWpo$logfile, value = TRUE),
              grep("evaluations = ", fitWp$logfile, value = TRUE))
    fnp0
    fnp <- as.integer(sapply(strsplit(fnp0, "= "), tail, 1))
    fnp
    
    cat(1, fnp[1], fitp$cpu.used[["Total"]], ddt[1],
        mean(abs(fitp$mode$theta - thp)), sd(fitp$mode$theta - thp),
        "\n", file = outfl, append = TRUE)
    cat(2, fnp[2], fitWpo$cpu.used[["Total"]], ddt[2],
        mean(abs(fitWpo$mode$theta - thp)), sd(fitWpo$mode$theta - thp),
        "\n", file = outfl, append = TRUE)
    cat(3, fnp[3], fitWp$cpu.used[["Total"]], ddt[3],
        mean(abs(fitWp$mode$theta - thp)), sd(fitWp$mode$theta - thp),
        "\n", file = outfl, append = TRUE)

}

c(fitp$cpu.used["Total"],
  fitWpo$cpu.used["Total"], 
  fitWp$cpu.used["Total"])

c(fitp$cpu.used["Total"],
  fitWpo$cpu.used["Total"], 
  fitWp$cpu.used["Total"]) / fnp

cbind(fitp$mlik, fitWpo$mlik, fitWp$mlik)
cbind(fitWpo$mlik, fitWp$mlik) - fitp$mlik[,1]

cor(data.frame(i=fitp$mode$theta, 
               cWo=fitWpo$mode$theta,
               cW =fitWp$mode$theta))

#plot(fitp$mode$theta, thp, asp = 1)
#points(fitWpo$mode$theta, thp, pch = 8, col = 2)
#points(fitWp$mode$theta, thp, pch = 3, col = 4)

summary((fitp$mode$theta - fitWp$mode$theta)/abs(fitWp$mode$theta))
summary(-1 + fitp$summary.hyperpar[, 2] / fitWp$summary.hyperpar[, 2])

if(FALSE) {

    ors <- read.table(outfl, header = TRUE)
    ors$sim <- rep(1:(nrow(ors)/3), each = 3)
    ors$option <- factor(ors[,1])
    ors$solver <- rep(c('stiles', 'taucs'), c(20, max(ors$sim)-20))

    summary(ors)

    sapply(ors[2:6], tapply, ors$solver, mean)

    sapply(ors[2:6], tapply, ors$m, mean)
    tapply(ors[,2]/ors[,3], ors$m, mean)
    tapply(ors[,2]/ors[,4], ors$m, mean)

    library(ggplot2)
    library(ggpubr)

    gg0 <- ggplot(ors, aes(x=option, fill=option)) +
        theme_minimal() + scale_y_log10() 

    ggarrange(gg0 + geom_boxplot(aes(y = fn)),
              gg0 + geom_boxplot(aes(y = thmae)),
              gg0 + geom_boxplot(aes(y = thmse)),
              gg0 + geom_boxplot(aes(y = fn/cpu)))
    
    or1 <- ors[ors[,1]==1, 2:6]
    dfr2 <- ors[ors[,1]==2, 2:6]/or1
    dfr <- ors[ors[,1]==3, 2:6]/or1

    apply(dfr2,2,summary)
    apply(dfr,2,summary)

    gg1 <- ggplot(dfr) + theme_minimal() +
        geom_abline(intercept = 0, slope = 0) + scale_y_log10()

    ggarrange(gg1 + geom_boxplot(aes(y=fn)), 
              gg1 + geom_boxplot(aes(y=cpu/fn)),
              gg1 + geom_boxplot(aes(y=cpu)),
              gg1 + geom_boxplot(aes(y=tt)),
              gg1 + geom_boxplot(aes(y=thmae)),
              gg1 + geom_boxplot(aes(y=thmse)))
        
}

detach("package:graphpcor", unload = TRUE)
library(graphpcor)

