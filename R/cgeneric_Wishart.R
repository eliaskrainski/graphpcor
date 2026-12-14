#' Build an `cgeneric` to implement the Wishart
#' prior for a precision matrix.
#' @param n integer to define the size of the precision matrix
#' @param dof degrees of freedom model parameter \eqn{\nu}
#' @param R lower triangle of the scale matrix parameter
#' @param ... additional arguments passed on to
#' [INLAtools::cgeneric()], such as `debug`,
#' `shlib`, `useINLAprecomp` and `useBartlett`
#' where `useBartlett` is a logical to indicate if it is to
#' use the Bartlett decomposition when computing the prior.
#' @details
#' Parametrization:
#' \eqn{Q(\theta)=L(\theta)L(\theta)'},
#'
#' where \eqn{L(\theta)_{ii} = \exp(\theta_i)} and
#' \eqn{L(\theta)_{ij}=\theta_{k}},
#' for \eqn{k=n+(j-1)(2n-j)/2+i-j}.
#'
#' For a random \eqn{n\times n} precision matrix \eqn{Q},
#' given the parameters \eqn{\nu} and \eqn{R},
#' respectively scalar degree of freedom and the _inverse_
#' scale \eqn{n\times n} matrix the Wishart density is
#' \deqn{|Q|^{(n-\nu-1)/2}\textrm{e}^{-tr(RQ)/2}|R|^{\nu/2}2^{-n\nu/2}\Gamma_n(\nu/2)^{-1}}
#'
#' Using the Bartlett decomposition
#'  \deqn{p(\theta)=c\exp\{-tr(R L(\theta)L(\theta)')/2+\sum_{i=1}^n(\nu-i+1)\theta_i \}}
#'  where \eqn{c=2^{(n-n\nu/2)}|R|^{\nu/2}/\Gamma_n(\nu/2)}.
#' @return a `cgeneric`, [cgeneric()] object.
cgeneric_Wishart <-
  function(n,
           dof,
           R,
           ...) {

    dotArgs <- list(...)
    if(is.null(dotArgs$debug)) {
      dotArgs$debug <- FALSE
    }

    stopifnot(n>=1)
    stopifnot(dof>(n+1))
    stopifnot(length(R) == (n*(n+1)/2))
    M <- as.integer(length(R))

    if(dotArgs$debug) {
      cat("N = ", n, ", M = ", M, "\n")
    }

    if(is.null(dotArgs$useBartlett)) {
      useBartlett <- TRUE
    } else {
      useBartlett <- dotArgs$useBartlett
    }

    if(is.null(dotArgs$shlib)) {
      if(dotArgs$debug){
        cat("searching shlib...\n")
      }
      vs <- "26.03.19"
      ivs <- packageCheck(
        name = "INLA",
        minimum_version = vs) >= vs
      if(is.na(ivs) | (ivs>"26.08.07")) {
        dotArgs$useINLAprecomp <- FALSE
      }
      dotArgs$shlib <-
        INLAtools::cgeneric_shlib_path(
          package = "graphpcor",
          useINLAprecomp = dotArgs$useINLAprecomp,
          debug = dotArgs$debug
        )
    }

    rr <- diag(R[1:n], nrow = n, ncol = n)
    if(n>1) {
      il <- (n+1):M
      rr[lower.tri(rr, diag = FALSE)] <- R[il]
      rr <- t(rr)
      rr[lower.tri(rr, diag = FALSE)] <- R[il]
      ur <- chol(rr)
      hldetr <- sum(log(diag(ur)))
    } else {
      hldetr <- log(rr[1])
    }

    lcprior <- dof*hldetr -
      0.5*dof*n*log(2.0) -
      0.25*n*(n-1)*log(pi) -
      sum(lgamma((dof+1-(1:n))/2))

    if(useBartlett) {
      lcprior <- lcprior + n * log(2.0)
    }

    if(dotArgs$debug) {
      cat('hldet = ', hldetr, ', log const = ', lcprior, '\n')
    }

    if(packageVersion("INLA")<='26.12.14') {
      cmodel = "inla_cgeneric_Wishart_dev"
    } else {
      cmodel = "inla_cgeneric_Wishart"
    }

    the_model <- do.call(
      what = INLAtools::cgenericBuilder,
      args = list(
          model = cmodel,
          n = as.integer(n),
          debug = as.integer(dotArgs$debug), ## 1
          useBartlett = as.integer(useBartlett), ## 2
          shlib = dotArgs$shlib,
          dof = as.numeric(dof),
          R = as.numeric(rr),
          lcprior = as.double(lcprior)
      ))

    return(the_model)

}
