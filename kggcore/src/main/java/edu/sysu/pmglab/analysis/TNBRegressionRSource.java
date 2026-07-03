package edu.sysu.pmglab.analysis;

public enum TNBRegressionRSource {

    /**
     * The R source code for nummber
     */
    INSTANCE;
//    public String sourceCodeR = "#note: the functions are modified based on the  zerotrunc functions in the “countreg” R package https://r-forge.r-project.org/R/?group_id=522\n" +
//            "#Please also acknowledge countreg package if you use our codes.\n" +
//            "\n" +
//            "zerotrunc <-\n" +
//            "  function(formula,\n" +
//            "           data,\n" +
//            "           subset,\n" +
//            "           na.action,\n" +
//            "           weights,\n" +
//            "           offset,\n" +
//            "           truncPoint = 0,\n" +
//            "           dist = c(\"poisson\", \"negbin\", \"geometric\", \"negbin-extended\"),\n" +
//            "           theta = Inf,\n" +
//            "           control = zerotrunc.control(...),\n" +
//            "           model = TRUE,\n" +
//            "           y = TRUE,\n" +
//            "           x = FALSE,\n" +
//            "           ...)\n" +
//            "  {\n" +
//            "    ## set up likelihood components\n" +
//            "    llPoisson <- function(parms) {\n" +
//            "      mu <- as.vector(exp(X %*% parms + offset))  \n" +
//            "      sum(weights * (\n" +
//            "        dpois(Y, lambda = mu, log = TRUE) - ppois(\n" +
//            "          0,\n" +
//            "          lambda = mu,\n" +
//            "          lower.tail = FALSE,  #if TRUE (default), probabilities are P[X ≤ x], otherwise, P[X > x].\n" +
//            "          log.p = TRUE  #if TRUE, probabilities p are given as log(p).\n" +
//            "        )\n" +
//            "      ))\n" +
//            "    }\n" +
//            "    \n" +
//            "    \n" +
//            "    \n" +
//            "    llNegBin <- function(parms) {\n" +
//            "      ## parameters\n" +
//            "      mu <- as.vector(exp(X %*% parms[1:k] + offset))\n" +
//            "      theta <- exp(parms[k + 1])\n" +
//            "      sum(weights * suppressWarnings(\n" +
//            "        dnbinom(\n" +
//            "          Y,\n" +
//            "          size = theta,\n" +
//            "          mu = mu,\n" +
//            "          log = TRUE\n" +
//            "        ) -\n" +
//            "          pnbinom(\n" +
//            "            0,\n" +
//            "            #An alternative parametrization (often used in ecology) is by the mean mu (see above), and size, the dispersion parameter,\n" +
//            "            #where prob = size/(size+mu). The variance is mu + mu^2/size in this parametrization.\n" +
//            "            #pnbinom(0,...,lower.tail = FALSE , log.p = TRUE)指的是log(P(X>=1))\n" +
//            "            size = theta,\n" +
//            "            mu = mu,\n" +
//            "            lower.tail = FALSE,\n" +
//            "            log.p = TRUE\n" +
//            "          )\n" +
//            "      ))\n" +
//            "    }\n" +
//            "    \n" +
//            "    llGeom <- function(parms)\n" +
//            "      llNegBin(c(parms, 0))\n" +
//            "    \n" +
//            "    llNBFixed <- function(parms)\n" +
//            "      llNegBin(c(parms, log(theta)))\n" +
//            "    \n" +
//            "    llNBExtended <- function(parms) {\n" +
//            "      ## parameters\n" +
//            "      mu <- as.vector(exp(X %*% parms[1:k] + offset))\n" +
//            "      theta <- exp(parms[k + 1])\n" +
//            "      sum(weights * suppressWarnings(\n" +
//            "        dnbinom(\n" +
//            "          Y,\n" +
//            "          size = theta,\n" +
//            "          mu = mu,\n" +
//            "          log = TRUE\n" +
//            "        ) -\n" +
//            "          pnbinom(\n" +
//            "            truncPoint,\n" +
//            "            size = theta,\n" +
//            "            mu = mu,\n" +
//            "            lower.tail = FALSE,\n" +
//            "            log.p = TRUE\n" +
//            "          )\n" +
//            "      ))\n" +
//            "    }\n" +
//            "    \n" +
//            "    gradPoisson <- function(parms) {\n" +
//            "      eta <- as.vector(X %*% parms + offset)\n" +
//            "      mu <- exp(eta)\n" +
//            "      colSums(((Y - mu) - exp(\n" +
//            "        ppois(0, lambda = mu, log.p = TRUE) -\n" +
//            "          ppois(\n" +
//            "            0,\n" +
//            "            lambda = mu,\n" +
//            "            lower.tail = FALSE,\n" +
//            "            log.p = TRUE\n" +
//            "          ) + eta\n" +
//            "      )) * weights * X)\n" +
//            "    }\n" +
//            "    \n" +
//            "    gradGeom <- function(parms) {\n" +
//            "      eta <- as.vector(X %*% parms + offset)\n" +
//            "      mu <- exp(eta)\n" +
//            "      colSums(((Y - mu * (Y + 1) / (mu + 1)) -\n" +
//            "                 exp(\n" +
//            "                   pnbinom(\n" +
//            "                     0,\n" +
//            "                     mu = mu,\n" +
//            "                     size = 1,\n" +
//            "                     log.p = TRUE\n" +
//            "                   ) -\n" +
//            "                     pnbinom(\n" +
//            "                       0,\n" +
//            "                       mu = mu,\n" +
//            "                       size = 1,\n" +
//            "                       lower.tail = FALSE,\n" +
//            "                       log.p = TRUE\n" +
//            "                     ) -\n" +
//            "                     log(mu + 1) + eta\n" +
//            "                 )) * weights * X)\n" +
//            "    }\n" +
//            "    \n" +
//            "    gradNegBin <- function(parms) {\n" +
//            "      eta <- as.vector(X %*% parms[1:k] + offset)\n" +
//            "      mu <- exp(eta)\n" +
//            "      theta <- exp(parms[k + 1])\n" +
//            "      logratio <- pnbinom(0,\n" +
//            "                          mu = mu,\n" +
//            "                          size = theta,\n" +
//            "                          log.p = TRUE) -\n" +
//            "        pnbinom(\n" +
//            "          0,\n" +
//            "          mu = mu,\n" +
//            "          size = theta,\n" +
//            "          lower.tail = FALSE,\n" +
//            "          log.p = TRUE\n" +
//            "        )\n" +
//            "      rval <- colSums(((Y - mu * (Y + theta) / (mu + theta)) -\n" +
//            "                         exp(\n" +
//            "                           logratio + log(theta) - log(mu + theta) + eta\n" +
//            "                         )) * weights * X)\n" +
//            "      rval2 <- sum((\n" +
//            "        digamma(Y + theta) - digamma(theta) +\n" +
//            "          log(theta) - log(mu + theta) + 1 - (Y + theta) / (mu + theta) +\n" +
//            "          exp(logratio) * (log(theta) - log(mu + theta) + 1 - theta /\n" +
//            "                             (mu + theta))\n" +
//            "      ) * weights) * theta\n" +
//            "      c(rval, rval2)\n" +
//            "    }\n" +
//            "    \n" +
//            "    gradNBFixed <- function(parms) {\n" +
//            "      eta <- as.vector(X %*% parms + offset)\n" +
//            "      mu <- exp(eta)\n" +
//            "      logratio <- pnbinom(0,\n" +
//            "                          mu = mu,\n" +
//            "                          size = theta,\n" +
//            "                          log.p = TRUE) -\n" +
//            "        pnbinom(\n" +
//            "          0,\n" +
//            "          mu = mu,\n" +
//            "          size = theta,\n" +
//            "          lower.tail = FALSE,\n" +
//            "          log.p = TRUE\n" +
//            "        )\n" +
//            "      colSums(((Y - mu * (Y + theta) / (mu + theta)) -\n" +
//            "                 exp(\n" +
//            "                   logratio + log(theta) - log(mu + theta) + eta\n" +
//            "                 )) * weights * X)\n" +
//            "    }\n" +
//            "    gradNBExtended <- function(parms) {\n" +
//            "      eta <- as.vector(X %*% parms[1:k] + offset)\n" +
//            "      mu <- exp(eta)\n" +
//            "      theta <- exp(parms[k + 1])\n" +
//            "      \n" +
//            "      derivation <-\n" +
//            "        sapply(seq(0, truncPoint), function(i) {\n" +
//            "          (i - mu * (i + theta) / (mu + theta)) * dnbinom(i, mu = mu, size = theta)\n" +
//            "        })\n" +
//            "      \n" +
//            "      derivation <- if (is.null(dim(derivation))) {\n" +
//            "        sum(derivation)\n" +
//            "      } else{\n" +
//            "        apply(derivation, 1, sum)\n" +
//            "      }\n" +
//            "      # set offset\n" +
//            "      difflogtrunc <-\n" +
//            "        derivation / (pnbinom(truncPoint,\n" +
//            "                              mu = mu,\n" +
//            "                              size = theta,\n" +
//            "                              lower.tail = FALSE)+1/(4*n))\n" +
//            "      # difflogtrunc <-\n" +
//            "      #   derivation / pnbinom(truncPoint,\n" +
//            "      #                         mu = mu,\n" +
//            "      #                         size = theta,\n" +
//            "      #                         lower.tail = FALSE)\n" +
//            "      rval <-\n" +
//            "        colSums(((Y - mu * (Y + theta) / (mu + theta)) + difflogtrunc) * weights * X)\n" +
//            "      \n" +
//            "      derivation2 <- sapply(seq(0, truncPoint),\n" +
//            "                            function(i) {\n" +
//            "                              (\n" +
//            "                                digamma(i + theta) - digamma(theta) +\n" +
//            "                                  log(theta) - log(mu + theta) + 1 - (i + theta) / (mu + theta)\n" +
//            "                              ) * dnbinom(i, mu = mu, size = theta)\n" +
//            "                            })\n" +
//            "      derivation2 <- if (is.null(dim(derivation2))) {\n" +
//            "        sum(derivation2)\n" +
//            "      } else{\n" +
//            "        apply(derivation2, 1, sum)\n" +
//            "      }\n" +
//            "      #set offset\n" +
//            "      difflogtrunc2 <-\n" +
//            "        derivation2 / (pnbinom(truncPoint,\n" +
//            "                               mu = mu,\n" +
//            "                               size = theta,\n" +
//            "                               lower.tail = FALSE)+1/(4*n))\n" +
//            "      # difflogtrunc2 <-\n" +
//            "      #   derivation2 / pnbinom(truncPoint,\n" +
//            "      #                          mu = mu,\n" +
//            "      #                          size = theta,\n" +
//            "      #                          lower.tail = FALSE)\n" +
//            "      rval2 <- sum((\n" +
//            "        digamma(Y + theta) - digamma(theta) +\n" +
//            "          log(theta) - log(mu + theta) + 1 - (Y + theta) / (mu + theta) +\n" +
//            "          difflogtrunc2\n" +
//            "      ) * weights) * theta\n" +
//            "      c(rval, rval2)\n" +
//            "    }\n" +
//            "    \n" +
//            "    ## dist/theta processing\n" +
//            "    if (!missing(theta)) {\n" +
//            "      if (!missing(dist))\n" +
//            "        warning(\"supply either 'theta' or 'dist' but not both, 'dist' is ignored\")\n" +
//            "      if (!is.null(theta) && theta <= 0)\n" +
//            "        stop(\"theta has to be > 0\")\n" +
//            "      dist <- if (is.null(theta)) {\n" +
//            "        \"negbin\"\n" +
//            "      } else if (!is.finite(theta)) {\n" +
//            "        \"poisson\"\n" +
//            "      } else if (isTRUE(all.equal(theta, 1))) {\n" +
//            "        \"geometric\"\n" +
//            "      } else {\n" +
//            "        \"negbin-fixed\"\n" +
//            "      }\n" +
//            "    } else {\n" +
//            "      dist <- match.arg(dist)\n" +
//            "      theta <- switch(\n" +
//            "        dist,\n" +
//            "        \"poisson\" = Inf,\n" +
//            "        \"geometric\" = 1,\n" +
//            "        \"negbin\" = NULL,\n" +
//            "        \"negbin-extended\" = NULL\n" +
//            "      )\n" +
//            "    }\n" +
//            "    \n" +
//            "    ## collect likelihood components\n" +
//            "    llfun <- switch(\n" +
//            "      dist,\n" +
//            "      \"poisson\" = llPoisson,\n" +
//            "      \"geometric\" = llGeom,\n" +
//            "      \"negbin\" = llNegBin,\n" +
//            "      \"negbin-fixed\" = llNBFixed,\n" +
//            "      \"negbin-extended\" = llNBExtended\n" +
//            "    )\n" +
//            "    grad <- switch(\n" +
//            "      dist,\n" +
//            "      \"poisson\" = gradPoisson,\n" +
//            "      \"geometric\" = gradGeom,\n" +
//            "      \"negbin\" = gradNegBin,\n" +
//            "      \"negbin-fixed\" = gradNBFixed,\n" +
//            "      \"negbin-extended\" = gradNBExtended\n" +
//            "    )\n" +
//            "    \n" +
//            "    ## call and formula\n" +
//            "    cl <- match.call()\n" +
//            "    if (missing(data))\n" +
//            "      data <- environment(formula)\n" +
//            "    mf <- match.call(expand.dots = FALSE)\n" +
//            "    m <-\n" +
//            "      match(c(\"formula\", \"data\", \"subset\", \"na.action\", \"weights\", \"offset\"),\n" +
//            "            names(mf),\n" +
//            "            0)\n" +
//            "    mf <- mf[c(1, m)]\n" +
//            "    #  print(mf)\n" +
//            "    mf$drop.unused.levels <- TRUE\n" +
//            "    \n" +
//            "    ## call model.frame()\n" +
//            "    mf[[1]] <- as.name(\"model.frame\")\n" +
//            "    # print(mf)\n" +
//            "    mf <- eval(mf, parent.frame())\n" +
//            "    #print(mf)\n" +
//            "    \n" +
//            "    ## extract terms, model matrices, response\n" +
//            "    mt <- terms(formula, data = data)\n" +
//            "    X <- model.matrix(mt, mf)\n" +
//            "    Y <- model.response(mf, \"numeric\")\n" +
//            "    \n" +
//            "    ## sanity checks\n" +
//            "    if (length(Y) < 1)\n" +
//            "      stop(\"empty model\")\n" +
//            "    if (any(Y < 0))\n" +
//            "      stop(\"invalid dependent variable, negative counts\")\n" +
//            "    if (any(Y == 0))\n" +
//            "      stop(\"invalid dependent variable, no zeros allowed\")\n" +
//            "    if (!isTRUE(all.equal(as.vector(Y), as.integer(round(Y + 0.001)))))\n" +
//            "      stop(\"invalid dependent variable, non-integer values\")\n" +
//            "    Y <- as.integer(round(Y + 0.001))\n" +
//            "    \n" +
//            "    ## convenience variables\n" +
//            "    n <- length(Y)\n" +
//            "    k <- NCOL(X)\n" +
//            "    \n" +
//            "    ## weights and offset\n" +
//            "    weights <- model.weights(mf)\n" +
//            "    if (is.null(weights))\n" +
//            "      weights <- 1\n" +
//            "    if (length(weights) == 1)\n" +
//            "      weights <- rep(weights, n)\n" +
//            "    weights <- as.vector(weights)\n" +
//            "    names(weights) <- rownames(mf)\n" +
//            "    \n" +
//            "    offset <- model.offset(mf)\n" +
//            "    if (is.null(offset))\n" +
//            "      offset <- 0\n" +
//            "    if (length(offset) == 1)\n" +
//            "      offset <- rep(offset, n)\n" +
//            "    offset <- as.vector(offset)\n" +
//            "    \n" +
//            "    ## starting values\n" +
//            "    start <- control$start\n" +
//            "    start_theta <- NULL\n" +
//            "    if (!is.null(start)) {\n" +
//            "      if (dist != \"negbin\" && dist != \"negbin-extended\") {\n" +
//            "        start_theta <- NULL\n" +
//            "        if (length(start) != k) {\n" +
//            "          warning(\"invalid starting values, model coefficients not correctly specified\")\n" +
//            "          start <- NULL\n" +
//            "        }\n" +
//            "      } else {\n" +
//            "        if (length(start) == k + 1) {\n" +
//            "          start_theta <- start[k + 1]\n" +
//            "          start <- start[1:k]\n" +
//            "        } else if (length(start) == k) {\n" +
//            "          start_theta <- NULL\n" +
//            "        } else {\n" +
//            "          warning(\"invalid starting values, model coefficients not correctly specified\")\n" +
//            "          start <- start_theta <- NULL\n" +
//            "        }\n" +
//            "      }\n" +
//            "    }\n" +
//            "    \n" +
//            "    ## default starting values\n" +
//            "    if (is.null(start))\n" +
//            "      start <-\n" +
//            "      glm.fit(X,\n" +
//            "              Y,\n" +
//            "              family = poisson(),\n" +
//            "              weights = weights,\n" +
//            "              offset = offset)$coefficients\n" +
//            "    if (is.null(start_theta))\n" +
//            "      start_theta <- 1\n" +
//            "    if (dist == \"negbin\" ||\n" +
//            "        dist == \"negbin-extended\")\n" +
//            "      start <- c(start, log(start_theta))\n" +
//            "    \n" +
//            "    ## model fitting\n" +
//            "    ## control parameters\n" +
//            "    method <- control$method\n" +
//            "    hessian <- control$hessian\n" +
//            "    ocontrol <- control\n" +
//            "    control$method <- control$hessian <- control$start <- NULL\n" +
//            "    \n" +
//            "    ## ML estimation\n" +
//            "    fit <- optim(\n" +
//            "      fn = llfun,\n" +
//            "      gr = grad,\n" +
//            "      par = start,\n" +
//            "      method = method,\n" +
//            "      #set lower bound\n" +
//            "      #lower = c(rep(-exp(5),k),log(0.00001)),\n" +
//            "      hessian = hessian,\n" +
//            "      control = control\n" +
//            "    )\n" +
//            "    \n" +
//            "    ## coefficients\n" +
//            "    cf <- fit$par[1:k]\n" +
//            "    if (dist == \"negbin\" ||\n" +
//            "        dist == \"negbin-extended\")\n" +
//            "      theta <- as.vector(exp(fit$par[k + 1]))\n" +
//            "    names(cf) <- colnames(X)\n" +
//            "    \n" +
//            "    ## covariances\n" +
//            "    library(MASS)\n" +
//            "    vc <- -ginv(as.matrix(fit$hessian))\n" +
//            "    #vc <- -solve(as.matrix(fit$hessian))\n" +
//            "    if (dist == \"negbin\" || dist == \"negbin-extended\") {\n" +
//            "      SE.logtheta <- as.vector(sqrt(diag(vc)[k + 1]))\n" +
//            "      vc <- vc[-(k + 1),-(k + 1), drop = FALSE]\n" +
//            "    } else {\n" +
//            "      SE.logtheta <- NULL\n" +
//            "    }\n" +
//            "    colnames(vc) <- rownames(vc) <- colnames(X)\n" +
//            "    \n" +
//            "    ## fitted and residuals\n" +
//            "    mu <- exp(X %*% cf + offset)[, 1]\n" +
//            "    p0 <-\n" +
//            "      if (dist == \"poisson\")\n" +
//            "        ppois(0,\n" +
//            "              lambda = mu,\n" +
//            "              lower.tail = FALSE,\n" +
//            "              log.p = TRUE)\n" +
//            "    else\n" +
//            "      pnbinom(\n" +
//            "        truncPoint,\n" +
//            "        size = theta,\n" +
//            "        mu = mu,\n" +
//            "        lower.tail = FALSE,\n" +
//            "        log.p = TRUE\n" +
//            "      )\n" +
//            "    Yhat <- exp(log(mu) - p0)\n" +
//            "    res <- sqrt(weights) * (Y - Yhat)\n" +
//            "    \n" +
//            "    ## effective observations\n" +
//            "    nobs <- sum(weights > 0) ## = n - sum(weights == 0)\n" +
//            "    \n" +
//            "    rval <- list(\n" +
//            "      coefficients = cf,\n" +
//            "      residuals = res,\n" +
//            "      fitted.values = Yhat,\n" +
//            "      optim = fit,\n" +
//            "      method = method,\n" +
//            "      control = control,\n" +
//            "      start = start,\n" +
//            "      weights = if (identical(as.vector(weights), rep(1, n)))\n" +
//            "        NULL\n" +
//            "      else\n" +
//            "        weights,\n" +
//            "      offset = if (identical(offset, rep(0, n)))\n" +
//            "        NULL\n" +
//            "      else\n" +
//            "        offset,\n" +
//            "      n = nobs,\n" +
//            "      df.null = nobs - 1 - (dist == \"negbin\" ||\n" +
//            "                              dist == \"negbin-extended\"),\n" +
//            "      df.residual = nobs - k - (dist == \"negbin\" ||\n" +
//            "                                  dist == \"negbin-extended\"),\n" +
//            "      terms = mt,\n" +
//            "      theta = theta,\n" +
//            "      SE.logtheta = SE.logtheta,\n" +
//            "      loglik = fit$value,\n" +
//            "      vcov = vc,\n" +
//            "      dist = dist,\n" +
//            "      converged = fit$convergence < 1,\n" +
//            "      call = cl,\n" +
//            "      formula = formula,\n" +
//            "      levels = .getXlevels(mt, mf),\n" +
//            "      contrasts = attr(X, \"contrasts\")\n" +
//            "    )\n" +
//            "    if (model)\n" +
//            "      rval$model <- mf\n" +
//            "    if (y)\n" +
//            "      rval$y <- Y\n" +
//            "    if (x)\n" +
//            "      rval$x <- X\n" +
//            "    \n" +
//            "    class(rval) <- \"zerotrunc\"\n" +
//            "    return(rval)\n" +
//            "  }\n" +
//            "\n" +
//            "zerotrunc.control <-\n" +
//            "  #function(method = \"L-BFGS-B\",\n" +
//            "  function(method = \"BFGS\",\n" +
//            "           maxit = 10000,\n" +
//            "           start = NULL,\n" +
//            "           ...) {\n" +
//            "    rval <- list(method = method,\n" +
//            "                 maxit = maxit,\n" +
//            "                 start = start)\n" +
//            "    rval <- c(rval, list(...))\n" +
//            "    if (!is.null(rval$fnscale))\n" +
//            "      warning(\"fnscale must not be modified\")\n" +
//            "    rval$fnscale <- -1\n" +
//            "    if (!is.null(rval$hessian))\n" +
//            "      warning(\"hessian must not be modified\")\n" +
//            "    rval$hessian <- TRUE\n" +
//            "    if (is.null(rval$reltol))\n" +
//            "      rval$reltol <- .Machine$double.eps ^ (1 / 1.6)\n" +
//            "    rval\n" +
//            "  }\n" +
//            "\n" +
//            "coef.zerotrunc <- function(object, ...) {\n" +
//            "  object$coefficients\n" +
//            "}\n" +
//            "\n" +
//            "vcov.zerotrunc <- function(object, ...) {\n" +
//            "  object$vcov\n" +
//            "}\n" +
//            "\n" +
//            "logLik.zerotrunc <- function(object, ...) {\n" +
//            "  structure(\n" +
//            "    object$loglik,\n" +
//            "    df = object$n - object$df.residual,\n" +
//            "    nobs = object$n,\n" +
//            "    class = \"logLik\"\n" +
//            "  )\n" +
//            "}\n" +
//            "\n" +
//            "nobs.zerotrunc <- function(object, ...)\n" +
//            "  object$n\n" +
//            "\n" +
//            "print.zerotrunc <-\n" +
//            "  function(x, digits = max(3, getOption(\"digits\") - 3), ...)\n" +
//            "  {\n" +
//            "    if (x$dist == \"negbin-fixed\") {\n" +
//            "      dist <- \"negbin\"\n" +
//            "      fixed <- TRUE\n" +
//            "    } else {\n" +
//            "      dist <- x$dist\n" +
//            "      fixed <- FALSE\n" +
//            "    }\n" +
//            "    \n" +
//            "    cat(\"\\nCall:\", deparse(x$call, width.cutoff = floor(getOption(\"width\") * 0.85)), \"\", sep = \"\\n\")\n" +
//            "    \n" +
//            "    if (!x$converged) {\n" +
//            "      cat(\"model did not converge\\n\")\n" +
//            "    } else {\n" +
//            "      cat(paste(\"Coefficients (truncated \", dist, \" with log link):\\n\", sep = \"\"))\n" +
//            "      print.default(format(x$coefficients, digits = digits),\n" +
//            "                    print.gap = 2,\n" +
//            "                    quote = FALSE)\n" +
//            "      cat(\"\\n\")\n" +
//            "      if (dist == \"negbin\" ||\n" +
//            "          dist == \"negbin-extended\")\n" +
//            "        cat(paste(\n" +
//            "          ifelse(fixed, \"Theta (fixed) =\", \"Theta =\"),\n" +
//            "          round(x$theta, digits),\n" +
//            "          \"\\n\\n\"\n" +
//            "        ))\n" +
//            "    }\n" +
//            "    \n" +
//            "    invisible(x)\n" +
//            "  }\n" +
//            "\n" +
//            "summary.zerotrunc <- function(object, truncPoint = 0,  ...)\n" +
//            "{\n" +
//            "  ## deviance residuals\n" +
//            "  object$residuals <-\n" +
//            "    residuals(object, truncPoint = truncPoint, type = \"deviance\")\n" +
//            "  \n" +
//            "  ## compute z statistics\n" +
//            "  cf <- object$coefficients\n" +
//            "  se <- sqrt(abs(diag(object$vcov)))\n" +
//            "  k <- length(cf)\n" +
//            "  \n" +
//            "  if (object$dist == \"negbin\" || object$dist == \"negbin-extended\") {\n" +
//            "    cf <- c(cf, \"Log(theta)\" = as.vector(log(object$theta)))\n" +
//            "    se <- c(se, object$SE.logtheta)\n" +
//            "  }\n" +
//            "  zstat <- cf / se\n" +
//            "  pval <- 2 * pnorm(-abs(zstat))\n" +
//            "  cf <- cbind(cf, se, zstat, pval)\n" +
//            "  colnames(cf) <- c(\"Estimate\", \"Std. Error\", \"z value\", \"Pr(>|z|)\")\n" +
//            "  object$coefficients <- cf\n" +
//            "  \n" +
//            "  ## number of iterations\n" +
//            "  object$iterations <- tail(na.omit(object$optim$count), 1)\n" +
//            "  \n" +
//            "  ## delete some slots\n" +
//            "  object$fitted.values <-\n" +
//            "    object$terms <- object$model <- object$y <-\n" +
//            "    object$x <-\n" +
//            "    object$levels <- object$contrasts <- object$start <- NULL\n" +
//            "  \n" +
//            "  ## return\n" +
//            "  class(object) <- \"summary.zerotrunc\"\n" +
//            "  object\n" +
//            "}\n" +
//            "\n" +
//            "print.summary.zerotrunc <-\n" +
//            "  function(x, digits = max(3, getOption(\"digits\") - 3), ...)\n" +
//            "  {\n" +
//            "    cat(\"\\nCall:\", deparse(x$call, width.cutoff = floor(getOption(\"width\") * 0.85)), \"\", sep = \"\\n\")\n" +
//            "    \n" +
//            "    if (!x$converged) {\n" +
//            "      cat(\"model did not converge\\n\")\n" +
//            "    } else {\n" +
//            "      if (x$dist == \"negbin-fixed\") {\n" +
//            "        dist <- \"negbin\"\n" +
//            "        fixed <- TRUE\n" +
//            "      } else {\n" +
//            "        dist <- x$dist\n" +
//            "        fixed <- FALSE\n" +
//            "      }\n" +
//            "      \n" +
//            "      cat(\"Deviance residuals:\\n\")\n" +
//            "      print(structure(\n" +
//            "        quantile(x$residuals),\n" +
//            "        names = c(\"Min\", \"1Q\", \"Median\", \"3Q\", \"Max\")\n" +
//            "      ), digits = digits, ...)\n" +
//            "      \n" +
//            "      cat(paste(\"\\nCoefficients (truncated \", dist, \" with log link):\\n\", sep = \"\"))\n" +
//            "      printCoefmat(x$coefficients, digits = digits, ...)\n" +
//            "      \n" +
//            "      if (dist == \"negbin\" ||\n" +
//            "          dist == \"negbin-extended\")\n" +
//            "        cat(paste(\n" +
//            "          ifelse(fixed, \"\\nTheta (fixed) =\", \"\\nTheta =\"),\n" +
//            "          round(x$theta, digits)\n" +
//            "        ))\n" +
//            "      cat(paste(\n" +
//            "        \"\\nNumber of iterations in\",\n" +
//            "        x$method,\n" +
//            "        \"optimization:\",\n" +
//            "        x$iterations,\n" +
//            "        \"\\n\"\n" +
//            "      ))\n" +
//            "      cat(\n" +
//            "        \"Log-likelihood:\",\n" +
//            "        formatC(x$loglik, digits = digits),\n" +
//            "        \"on\",\n" +
//            "        x$n - x$df.residual,\n" +
//            "        \"Df\\n\"\n" +
//            "      )\n" +
//            "    }\n" +
//            "    \n" +
//            "    invisible(x)\n" +
//            "  }\n" +
//            "\n" +
//            "terms.zerotrunc <- function(x, ...) {\n" +
//            "  x$terms\n" +
//            "}\n" +
//            "\n" +
//            "model.frame.zerotrunc <- function(formula, ...) {\n" +
//            "  if (!is.null(formula$model))\n" +
//            "    return(formula$model)\n" +
//            "  NextMethod()\n" +
//            "}\n" +
//            "\n" +
//            "model.matrix.zerotrunc <- function(object, ...) {\n" +
//            "  rval <- if (!is.null(object$x))\n" +
//            "    object$x\n" +
//            "  else\n" +
//            "    model.matrix(object$terms, model.frame(object), contrasts = object$contrasts)\n" +
//            "  return(rval)\n" +
//            "}\n" +
//            "\n" +
//            "predict.zerotrunc <-\n" +
//            "  function(object,\n" +
//            "           newdata,\n" +
//            "           truncPoint = 0,\n" +
//            "           type = c(\"response\", \"prob\", \"count\", \"zero\"),\n" +
//            "           na.action = na.pass,\n" +
//            "           ...)\n" +
//            "  {\n" +
//            "    type <- match.arg(type)\n" +
//            "    ## if no new data supplied\n" +
//            "    if (missing(newdata)) {\n" +
//            "      if (type != \"response\") {\n" +
//            "        if (!is.null(object$x)) {\n" +
//            "          X <- object$x\n" +
//            "        } else if (!is.null(object$model)) {\n" +
//            "          X <-\n" +
//            "            model.matrix(object$terms, object$model, contrasts = object$contrasts)\n" +
//            "        } else {\n" +
//            "          stop(\"predicted probabilities cannot be computed with missing newdata\")\n" +
//            "        }\n" +
//            "        offset <-\n" +
//            "          if (is.null(object$offset))\n" +
//            "            rep(0, NROW(X))\n" +
//            "        else\n" +
//            "          object$offset\n" +
//            "      } else {\n" +
//            "        return(object$fitted.values)\n" +
//            "      }\n" +
//            "    } else {\n" +
//            "      mf <-\n" +
//            "        model.frame(\n" +
//            "          delete.response(object$terms),\n" +
//            "          newdata,\n" +
//            "          na.action = na.action,\n" +
//            "          xlev = object$levels\n" +
//            "        )\n" +
//            "      X <-\n" +
//            "        model.matrix(delete.response(object$terms), mf, contrasts = object$contrasts)\n" +
//            "      offset <- if (!is.null(off.num <-\n" +
//            "                             attr(object$terms, \"offset\")))\n" +
//            "        eval(attr(object$terms, \"variables\")[[off.num + 1]], newdata)\n" +
//            "      else if (!is.null(object$offset))\n" +
//            "        eval(object$call$offset, newdata)\n" +
//            "      if (is.null(offset))\n" +
//            "        offset <- rep(0, NROW(X))\n" +
//            "    }\n" +
//            "    \n" +
//            "    mu <- exp(X %*% object$coefficients + offset)[, 1]\n" +
//            "    ptrunc <-\n" +
//            "      if (object$dist == \"poisson\")\n" +
//            "        ppois(0,\n" +
//            "              lambda = mu,\n" +
//            "              lower.tail = FALSE,\n" +
//            "              log.p = TRUE)\n" +
//            "    else\n" +
//            "      pnbinom(\n" +
//            "        truncPoint,\n" +
//            "        size = object$theta,\n" +
//            "        mu = mu,\n" +
//            "        lower.tail = FALSE,\n" +
//            "        log.p = TRUE\n" +
//            "      )\n" +
//            "    \n" +
//            "    if (type == \"response\")\n" +
//            "      rval <- exp(log(mu) - ptrunc)\n" +
//            "    if (type == \"count\")\n" +
//            "      rval <- mu\n" +
//            "    if (type == \"zero\")\n" +
//            "      rval <- exp(ptrunc)\n" +
//            "    \n" +
//            "    ## predicted probabilities\n" +
//            "    if (type == \"prob\") {\n" +
//            "      y <-\n" +
//            "        if (!is.null(object$y))\n" +
//            "          object$y\n" +
//            "      else\n" +
//            "        model.response(model.frame(object))\n" +
//            "      yUnique <- 1:max(y)\n" +
//            "      nUnique <- length(yUnique)\n" +
//            "      rval <- matrix(NA, nrow = length(mu), ncol = nUnique)\n" +
//            "      dimnames(rval) <- list(rownames(X), yUnique)\n" +
//            "      \n" +
//            "      if (object$dist == \"poisson\") {\n" +
//            "        for (i in 1:nUnique)\n" +
//            "          rval[, i] <-\n" +
//            "            exp(dpois(yUnique[i], lambda = mu, log = TRUE) - ptrunc)\n" +
//            "      } else {\n" +
//            "        for (i in 1:nUnique)\n" +
//            "          rval[, i] <-\n" +
//            "            exp(dnbinom(\n" +
//            "              yUnique[i],\n" +
//            "              mu = mu,\n" +
//            "              size = object$theta,\n" +
//            "              log = TRUE\n" +
//            "            ) - ptrunc)\n" +
//            "      }\n" +
//            "    }\n" +
//            "    \n" +
//            "    rval\n" +
//            "  }\n" +
//            "\n" +
//            "fitted.zerotrunc <- function(object, ...) {\n" +
//            "  object$fitted.values\n" +
//            "}\n" +
//            "\n" +
//            "residuals.zerotrunc <-\n" +
//            "  function(object,\n" +
//            "           truncPoint = 0,\n" +
//            "           type = c(\"deviance\", \"pearson\", \"response\"),\n" +
//            "           ...) {\n" +
//            "    type <- match.arg(type)\n" +
//            "    res <- object$residuals\n" +
//            "    wts <- object$weights\n" +
//            "    if (is.null(wts))\n" +
//            "      wts <- 1\n" +
//            "    \n" +
//            "    switch(\n" +
//            "      type,\n" +
//            "      \n" +
//            "      \"response\" = {\n" +
//            "        return(res)\n" +
//            "      },\n" +
//            "      \n" +
//            "      \"pearson\" = {\n" +
//            "        mu <- predict(object, truncPoint = truncPoint, type = \"count\")\n" +
//            "        p0 <- mu / object$fitted.values\n" +
//            "        theta1 <- 1 / object$theta\n" +
//            "        vv <- (mu + (1 + 1 / object$theta - 1 / p0) * mu ^ 2) / p0\n" +
//            "        return(res / sqrt(vv))\n" +
//            "      },\n" +
//            "      \n" +
//            "      \"deviance\" = {\n" +
//            "        yhat <- object$fitted.values\n" +
//            "        y <- yhat + object$residuals / sqrt(wts)\n" +
//            "        \n" +
//            "        mu <-predict(object, type = \"count\", truncPoint = truncPoint)\n" +
//            "        theta <- object$theta\n" +
//            "        \n" +
//            "        if (object$dist == \"poisson\") {\n" +
//            "          mu2y <-\n" +
//            "            function(mu)\n" +
//            "              mu / ifelse(mu > 0, ppois(0, lambda = mu, lower.tail = FALSE), 1)\n" +
//            "          y2mu <- function(y) {\n" +
//            "            yunique <- sort(unique(y))\n" +
//            "            munique <- sapply(yunique,\n" +
//            "                              function(z)\n" +
//            "                                uniroot(function(mu)\n" +
//            "                                  z - mu2y(mu), interval = c(0, z))$root)\n" +
//            "            munique[factor(y, levels = yunique)]\n" +
//            "          }\n" +
//            "          \n" +
//            "          ll <- function(mu) {\n" +
//            "            dpois(y, lambda = mu, log = TRUE) -\n" +
//            "              ppois(0,\n" +
//            "                    lambda = mu,\n" +
//            "                    lower.tail = FALSE,\n" +
//            "                    log.p = TRUE)\n" +
//            "          }\n" +
//            "        } else {\n" +
//            "          mu2y <- function(mu) {\n" +
//            "            derivation3 <-\n" +
//            "              sapply(seq(0, truncPoint), function(i) {\n" +
//            "                (i - mu) * dnbinom(i, mu = mu, size = theta)\n" +
//            "              })\n" +
//            "            \n" +
//            "            derivation3 <- if (is.null(dim(derivation3))) {\n" +
//            "              sum(derivation3)\n" +
//            "            } else{\n" +
//            "              apply(derivation3, 1, sum)\n" +
//            "            }\n" +
//            "            \n" +
//            "            difflogtrunc3 <-\n" +
//            "              derivation3 / ifelse(mu > 0,\n" +
//            "                                   pnbinom(\n" +
//            "                                     truncPoint,\n" +
//            "                                     size = theta,\n" +
//            "                                     mu = mu,\n" +
//            "                                     lower.tail = FALSE\n" +
//            "                                   ),\n" +
//            "                                   1)\n" +
//            "            mu - difflogtrunc3\n" +
//            "          }\n" +
//            "          y2mu <- function(y) {\n" +
//            "            yunique <- sort(unique(y))\n" +
//            "            \n" +
//            "            munique <- sapply(yunique, function(z) {\n" +
//            "              f <- function(mu)   z - mu2y(mu)\n" +
//            "              #print(uniroot(f, interval = c(0, z))$root)\n" +
//            "              # ifelse(f(truncPoint) * f(z) < 0, uniroot(f, interval = c(truncPoint, z))$root, mu)\n" +
//            "              ifelse(f(0) * f(z) < 0, uniroot(f, interval = c(0, z))$root, mu)\n" +
//            "            })\n" +
//            "            \n" +
//            "            munique[factor(y, levels = yunique)]\n" +
//            "          }\n" +
//            "          ll <- function(mu) {\n" +
//            "            dnbinom(y,\n" +
//            "                    size = theta,\n" +
//            "                    mu = mu,\n" +
//            "                    log = TRUE) -  pnbinom(\n" +
//            "                      truncPoint,\n" +
//            "                      size = theta,\n" +
//            "                      mu = mu,\n" +
//            "                      lower.tail = FALSE,\n" +
//            "                      log.p = TRUE\n" +
//            "                    )\n" +
//            "          }\n" +
//            "        }\n" +
//            "        \n" +
//            "        return(sqrt(wts) * sign(y - yhat) * sqrt(2 * abs(ll(y2mu(y)) - ll(mu))))\n" +
//            "      }\n" +
//            "    )\n" +
//            "  }\n" +
//            "\n" +
//            "predprob.zerotrunc <- function(obj, truncPoint, ...) {\n" +
//            "  predict(obj, truncPoint, type = \"prob\", ...)\n" +
//            "}\n" +
//            "\n" +
//            "extractAIC.zerotrunc <- function(fit, scale = NULL, k = 2, ...) {\n" +
//            "  c(attr(logLik(fit), \"df\"), AIC(fit, k = k))\n" +
//            "}\n" +
//            "\n" +
//            "estfun.zerotrunc <- function(x, truncPoint = 0, ...) {\n" +
//            "  ## extract data\n" +
//            "  Y <- if (is.null(x$y))\n" +
//            "    model.response(model.frame(x))\n" +
//            "  else\n" +
//            "    x$y\n" +
//            "  X <- model.matrix(x)\n" +
//            "  beta <- coef(x)\n" +
//            "  theta <- x$theta\n" +
//            "  offset <- if (is.null(x$offset))\n" +
//            "    0\n" +
//            "  else\n" +
//            "    x$offset\n" +
//            "  wts <- weights(x)\n" +
//            "  if (is.null(wts))\n" +
//            "    wts <- 1\n" +
//            "  \n" +
//            "  ## count component: working residuals\n" +
//            "  eta <- as.vector(X %*% beta + offset)\n" +
//            "  mu <- exp(eta)\n" +
//            "  \n" +
//            "  wres <- as.numeric(Y > 0) * switch(\n" +
//            "    x$dist,\n" +
//            "    \"poisson\" = {\n" +
//            "      (Y - mu) - exp(\n" +
//            "        ppois(0, lambda = mu, log.p = TRUE) -\n" +
//            "          ppois(\n" +
//            "            0,\n" +
//            "            lambda = mu,\n" +
//            "            lower.tail = FALSE,\n" +
//            "            log.p = TRUE\n" +
//            "          ) + eta\n" +
//            "      )\n" +
//            "    },\n" +
//            "    \"geometric\" = {\n" +
//            "      (Y - mu * (Y + 1) / (mu + 1)) - exp(\n" +
//            "        pnbinom(\n" +
//            "          0,\n" +
//            "          mu = mu,\n" +
//            "          size = 1,\n" +
//            "          log.p = TRUE\n" +
//            "        ) -\n" +
//            "          pnbinom(\n" +
//            "            0,\n" +
//            "            mu = mu,\n" +
//            "            size = 1,\n" +
//            "            lower.tail = FALSE,\n" +
//            "            log.p = TRUE\n" +
//            "          ) - log(mu + 1) + eta\n" +
//            "      )\n" +
//            "    },\n" +
//            "    \"negbin\" = {\n" +
//            "      (Y - mu * (Y + theta) / (mu + theta)) - exp(\n" +
//            "        pnbinom(\n" +
//            "          0,\n" +
//            "          mu = mu,\n" +
//            "          size = theta,\n" +
//            "          log.p = TRUE\n" +
//            "        ) -\n" +
//            "          pnbinom(\n" +
//            "            0,\n" +
//            "            mu = mu,\n" +
//            "            size = theta,\n" +
//            "            lower.tail = FALSE,\n" +
//            "            log.p = TRUE\n" +
//            "          ) +\n" +
//            "          log(theta) - log(mu + theta) + eta\n" +
//            "      )\n" +
//            "    },\n" +
//            "    \"negbin-extended\" = {\n" +
//            "      derivation4 <-\n" +
//            "        sapply(seq(0, truncPoint), function(k) {\n" +
//            "          (k - mu * (k + theta) / (mu + theta)) * dnbinom(k, mu = mu, size = theta)\n" +
//            "        })\n" +
//            "      derivation4 <-\n" +
//            "        if (is.null(dim(derivation4))) {\n" +
//            "          sum(derivation4)\n" +
//            "        } else{\n" +
//            "          apply(derivation4, 1, sum)\n" +
//            "        }\n" +
//            "      difflogtrunc4 <-\n" +
//            "        derivation4 / pnbinom(truncPoint,\n" +
//            "                              mu = mu,\n" +
//            "                              size = theta,\n" +
//            "                              lower.tail = FALSE)\n" +
//            "      ((Y - mu * (Y + theta) / (mu + theta)) - difflogtrunc4)\n" +
//            "    }\n" +
//            "  )\n" +
//            "  \n" +
//            "  ## compute gradient from data\n" +
//            "  rval <- cbind(wres * wts * X)\n" +
//            "  colnames(rval) <- names(beta)\n" +
//            "  rownames(rval) <- rownames(X)\n" +
//            "  return(rval)\n" +
//            "}\n" +
//            "\n" +
//            "getSummary.zerotrunc <- function(obj, alpha = 0.05, ...) {\n" +
//            "  ## extract summary object\n" +
//            "  s <- summary(obj)\n" +
//            "  \n" +
//            "  ## coefficient matrix and confidence interval\n" +
//            "  ## compute confidence interval manually to include Log(theta)\n" +
//            "  cf <- cbind(\n" +
//            "    s$coefficients,\n" +
//            "    s$coefficients[, 1] + qnorm(alpha / 2) * s$coefficients[, 2],\n" +
//            "    s$coefficients[, 1] + qnorm(1 - alpha / 2) * s$coefficients[, 2]\n" +
//            "  )\n" +
//            "  colnames(cf) <- c(\"est\", \"se\", \"stat\", \"p\", \"lwr\", \"upr\")\n" +
//            "  \n" +
//            "  ## further summary statistics\n" +
//            "  sstat <- c(\n" +
//            "    \"theta\" = s$theta,\n" +
//            "    \"N\" = nobs(obj),\n" +
//            "    \"logLik\" = as.vector(logLik(obj)),\n" +
//            "    \"AIC\" = AIC(obj),\n" +
//            "    \"BIC\" = BIC(obj)\n" +
//            "  )\n" +
//            "  \n" +
//            "  ## return everything\n" +
//            "  return(\n" +
//            "    list(\n" +
//            "      coef = cf,\n" +
//            "      sumstat = sstat,\n" +
//            "      contrasts = obj$contrasts,\n" +
//            "      xlevels = obj$levels,\n" +
//            "      call = obj$call\n" +
//            "    )\n" +
//            "  )\n" +
//            "}\n" +
//            "\n" +
//            "summarySimple.zerotrunc <- function(object, ...)\n" +
//            "{\n" +
//            "  ## pearson residuals\n" +
//            "  #object$residuals <- residuals(object, type = \"pearson\")\n" +
//            "  \n" +
//            "  ## compute z statistics\n" +
//            "  cf <- object$coefficients\n" +
//            "  se <- sqrt(diag(object$vcov))\n" +
//            "  k <- length(cf)\n" +
//            "  \n" +
//            "  if (object$dist == \"negbin\") {\n" +
//            "    cf <- c(cf, \"Log(theta)\" = as.vector(log(object$theta)))\n" +
//            "    se <- c(se, object$SE.logtheta)\n" +
//            "  }\n" +
//            "  zstat <- cf / se\n" +
//            "  pval <- 2 * pnorm(-abs(zstat))\n" +
//            "  #cf <- cbind(cf, se, zstat, pval)\n" +
//            "  len = length(cf)\n" +
//            "  txt <- \"  Variable\\tEstimate\\tStd. Error\\tz value\\tPr(>|z|)\"\n" +
//            "  for (i in 1:len) {\n" +
//            "    txt1 <-\n" +
//            "      paste(paste(\"  \", names(cf)[i], sep = \"\"), cf[i], se[i], zstat[i], pval[i], sep =\n" +
//            "              \"\\t\")\n" +
//            "    txt <- paste(txt, txt1, sep = \"\\n\")\n" +
//            "  }\n" +
//            "  txt1 <- paste(\"  Theta =\", object$theta)\n" +
//            "  txt <- paste(txt, txt1, sep = \"\\n\")\n" +
//            "  txt1 <- paste(\"  Log-likelihood: \", object$loglik)\n" +
//            "  txt <- paste(txt, txt1, sep = \"\\n\")\n" +
//            "  txt1 <- paste(\"  AIC: \", AIC(object))\n" +
//            "  txt <- paste(txt, txt1, sep = \"\\n\")\n" +
//            "  \n" +
//            "  ## number of iterations\n" +
//            "  object$iterations <- tail(na.omit(object$optim$count), 1)\n" +
//            "  txt1 <-\n" +
//            "    paste(\"  Number of iterations in BFGS optimization: \",\n" +
//            "          object$iterations)\n" +
//            "  txt <- paste(txt, txt1, sep = \"\\n\")\n" +
//            "  \n" +
//            "  ## delete some slots\n" +
//            "  object$fitted.values <-\n" +
//            "    object$terms <- object$model <- object$y <-\n" +
//            "    object$x <-\n" +
//            "    object$levels <- object$contrasts <- object$start <- NULL\n" +
//            "  \n" +
//            "  \n" +
//            "  ## return\n" +
//            "  txt\n" +
//            "}\n" +
//            "\n" +
//            "\n" +
//            "residuals.zrnbFull <- function(znbr, dfull, truncPoint = 0,type = c(\"deviance\", \"pearson\", \"response\")) {\n" +
//            "  #X <- dfull[, 1:dim(dfull)[2]]\n" +
//            "  #X[, 1] <- 1\n" +
//            "   X2<-dfull[,names(znbr$coefficients)[2:length(znbr$coefficients)]]\n" +
//            "   X1<-rep(1,dim(X2)[1])\n" +
//            "   X<-data.frame(X1,X2);\n" +
//            "   \n" +
//            "  y <- dfull[, 1]  \n" +
//            "  wts <- 1\n" +
//            "  \n" +
//            "\n" +
//            "\n" +
//            "  X <- data.matrix(X)\n" +
//            "  cf <- matrix(znbr$coefficients,\n" +
//            "           nrow = length(znbr$coefficients),\n" +
//            "           ncol = 1)\n" +
//            "  mu <- exp(X %*% cf)\n" +
//            "  \n" +
//            "  theta <- znbr$theta\n" +
//            "  p0 <-pnbinom(\n" +
//            "      truncPoint,\n" +
//            "      size = theta,\n" +
//            "      mu = mu,\n" +
//            "      lower.tail = FALSE,\n" +
//            "      log.p = TRUE\n" +
//            "    )\n" +
//            "  \n" +
//            "  \n" +
//            "  yhat <- exp(log(mu) - p0)\n" +
//            "  res <- (y - yhat)\n" +
//            "  \n" +
//            "   switch(\n" +
//            "      type,\n" +
//            "      \n" +
//            "      \"response\" = {\n" +
//            "        return(res)\n" +
//            "      },\n" +
//            "  \n" +
//            "  \n" +
//            "   \"pearson\" = {        \n" +
//            "        p0 <- mu / yhat\n" +
//            "        theta1 <- 1 / theta\n" +
//            "        vv <- (mu + (1 + 1 / theta - 1 / p0) * mu ^ 2) / p0\n" +
//            "        return(res / sqrt(vv))\n" +
//            "      },\n" +
//            "\n" +
//            "  \"deviance\" = {\n" +
//            "   mu2y <- function(mu) {\n" +
//            "    derivation3 <-\n" +
//            "      sapply(seq(0, truncPoint), function(i) {\n" +
//            "        (i - mu) * dnbinom(i, mu = mu, size = theta)\n" +
//            "      })\n" +
//            "    derivation3 <- if (is.null(dim(derivation3))) {\n" +
//            "      sum(derivation3)\n" +
//            "    } else{\n" +
//            "      apply(derivation3, 1, sum)\n" +
//            "    }\n" +
//            "    difflogtrunc3 <-\n" +
//            "      derivation3 / ifelse(mu > 0,\n" +
//            "                           pnbinom(\n" +
//            "                             truncPoint,\n" +
//            "                             size = theta,\n" +
//            "                             mu = mu,\n" +
//            "                             lower.tail = FALSE\n" +
//            "                           ),\n" +
//            "                           1)\n" +
//            "    mu - difflogtrunc3\n" +
//            "  }\n" +
//            "  y2mu <- function(y) {\n" +
//            "    yunique <- sort(unique(y))\n" +
//            "    munique <- sapply(yunique, function(z) {\n" +
//            "      f <- function(mu)\n" +
//            "        z - mu2y(mu)\n" +
//            "      #ifelse(f(0) * f(z) < 0,print(\" \") , print(\"0\"))\n" +
//            "      ifelse(f(0) * f(z) < 0, uniroot(f, interval = c(0, z))$root, mu)\n" +
//            "    })\n" +
//            "    \n" +
//            "    munique[factor(y, levels = yunique)]\n" +
//            "  }\n" +
//            "  \n" +
//            "  ll <- function(mu) {\n" +
//            "    dnbinom(y,\n" +
//            "            size = theta,\n" +
//            "            mu = mu,\n" +
//            "            log = TRUE) -\n" +
//            "      pnbinom(\n" +
//            "        truncPoint,\n" +
//            "        size = theta,\n" +
//            "        mu = mu,\n" +
//            "        lower.tail = FALSE,\n" +
//            "        log.p = TRUE\n" +
//            "      )\n" +
//            "  }\n" +
//            "  \n" +
//            "  return(sqrt(wts) * sign(y - yhat) * sqrt(2 * abs(ll(y2mu(y)) - ll(mu))))\n" +
//            "}\n" +
//            "    )\n" +
//            "\n" +
//            "}\n" +
//            "\n" +
//            "residuals.possionFull <- function(possion, dfull, truncPoint = 0) {\n" +
//            "  X <- dfull[, 1:dim(dfull)[2]]\n" +
//            "  X[, 1] <- 1\n" +
//            "  \n" +
//            "  y <- dfull[, 1]\n" +
//            "  \n" +
//            "  wts <- 1\n" +
//            "  \n" +
//            "  X <- data.matrix(X)\n" +
//            "  cf <-\n" +
//            "    matrix(possion$coefficients,\n" +
//            "           nrow = length(possion$coefficients),\n" +
//            "           ncol = 1)\n" +
//            "  mu <- exp(X %*% cf)\n" +
//            "  \n" +
//            "  p0 <-\n" +
//            "    ppois(\n" +
//            "      truncPoint,\n" +
//            "      lambda = mu,\n" +
//            "      lower.tail = FALSE,\n" +
//            "      log.p = TRUE\n" +
//            "    )\n" +
//            "  \n" +
//            "  yhat <- exp(log(mu) - p0)\n" +
//            "  res <- (y - yhat)\n" +
//            "  \n" +
//            "  mu2y <-\n" +
//            "    function(mu)\n" +
//            "      mu / ifelse(mu > 0, ppois(truncPoint, lambda = mu, lower.tail = FALSE), 1)\n" +
//            "  y2mu <- function(y) {\n" +
//            "    yunique <- sort(unique(y))\n" +
//            "    munique <- sapply(yunique,\n" +
//            "                      function(z)\n" +
//            "                        uniroot(function(mu)\n" +
//            "                          z - mu2y(mu), interval = c(0, z))$root)\n" +
//            "    munique[factor(y, levels = yunique)]\n" +
//            "  }\n" +
//            "  ll <- function(mu) {\n" +
//            "    dpois(y, lambda = mu, log = TRUE) -\n" +
//            "      ppois(\n" +
//            "        truncPoint,\n" +
//            "        lambda = mu,\n" +
//            "        lower.tail = FALSE,\n" +
//            "        log.p = TRUE\n" +
//            "      )\n" +
//            "  }\n" +
//            "  \n" +
//            "  return(sqrt(wts) * sign(y - yhat) * sqrt(2 * abs(ll(y2mu(\n" +
//            "    y\n" +
//            "  )) - ll(mu))))\n" +
//            "}\n" +
//            "\n";
//

    //codes add rqr and reformatted
    public String sourceCodeR0 = "#note: the functions are modified based on the  zerotrunc functions in the “countreg” R package https://r-forge.r-project.org/R/?group_id=522\n" +
            "#Please also acknowledge countreg package if you use our codes.\n" +
            "\n" +
            "zerotrunc <-\n" +
            "  function(formula,\n" +
            "           data,\n" +
            "           subset,\n" +
            "           na.action,\n" +
            "           weights,\n" +
            "           offset,\n" +
            "           truncPoint = 0,\n" +
            "           dist = c(\"poisson\", \"negbin\", \"geometric\", \"negbin-extended\"),\n" +
            "           theta = Inf,\n" +
            "           control = zerotrunc.control(...),\n" +
            "           model = TRUE,\n" +
            "           y = TRUE,\n" +
            "           x = FALSE,\n" +
            "           ...)\n" +
            "  {\n" +
            "    ## set up likelihood components\n" +
            "    llPoisson <- function(parms) {\n" +
            "      mu <- as.vector(exp(X %*% parms + offset))\n" +
            "      sum(weights * (\n" +
            "        dpois(Y, lambda = mu, log = TRUE) - ppois(\n" +
            "          0,\n" +
            "          lambda = mu,\n" +
            "          lower.tail = FALSE,\n" +
            "          #if TRUE (default), probabilities are P[X ≤ x], otherwise, P[X > x].\n" +
            "          log.p = TRUE  #if TRUE, probabilities p are given as log(p).\n" +
            "        )\n" +
            "      ))\n" +
            "    }\n" +
            "    \n" +
            "    \n" +
            "    \n" +
            "    llNegBin <- function(parms) {\n" +
            "      ## parameters\n" +
            "      mu <- as.vector(exp(X %*% parms[1:k] + offset))\n" +
            "      theta <- exp(parms[k + 1])\n" +
            "      sum(weights * suppressWarnings(\n" +
            "        dnbinom(\n" +
            "          Y,\n" +
            "          size = theta,\n" +
            "          mu = mu,\n" +
            "          log = TRUE\n" +
            "        ) -\n" +
            "          pnbinom(\n" +
            "            0,\n" +
            "            #An alternative parametrization (often used in ecology) is by the mean mu (see above), and size, the dispersion parameter,\n" +
            "            #where prob = size/(size+mu). The variance is mu + mu^2/size in this parametrization.\n" +
            "            #pnbinom(0,...,lower.tail = FALSE , log.p = TRUE)指的是log(P(X>=1))\n" +
            "            size = theta,\n" +
            "            mu = mu,\n" +
            "            lower.tail = FALSE,\n" +
            "            log.p = TRUE\n" +
            "          )\n" +
            "      ))\n" +
            "    }\n" +
            "    \n" +
            "    llGeom <- function(parms)\n" +
            "      llNegBin(c(parms, 0))\n" +
            "    \n" +
            "    llNBFixed <- function(parms)\n" +
            "      llNegBin(c(parms, log(theta)))\n" +
            "    \n" +
            "    llNBExtended <- function(parms) {\n" +
            "      ## parameters\n" +
            "      mu <- as.vector(exp(X %*% parms[1:k] + offset))\n" +
            "      theta <- exp(parms[k + 1])\n" +
            "      sum(weights * suppressWarnings(\n" +
            "        dnbinom(\n" +
            "          Y,\n" +
            "          size = theta,\n" +
            "          mu = mu,\n" +
            "          log = TRUE\n" +
            "        ) -\n" +
            "          pnbinom(\n" +
            "            truncPoint,\n" +
            "            size = theta,\n" +
            "            mu = mu,\n" +
            "            lower.tail = FALSE,\n" +
            "            log.p = TRUE\n" +
            "          )\n" +
            "      ))\n" +
            "    }\n" +
            "    \n" +
            "    gradPoisson <- function(parms) {\n" +
            "      eta <- as.vector(X %*% parms + offset)\n" +
            "      mu <- exp(eta)\n" +
            "      colSums(((Y - mu) - exp(\n" +
            "        ppois(0, lambda = mu, log.p = TRUE) -\n" +
            "          ppois(\n" +
            "            0,\n" +
            "            lambda = mu,\n" +
            "            lower.tail = FALSE,\n" +
            "            log.p = TRUE\n" +
            "          ) + eta\n" +
            "      )) * weights * X)\n" +
            "    }\n" +
            "    \n" +
            "    gradGeom <- function(parms) {\n" +
            "      eta <- as.vector(X %*% parms + offset)\n" +
            "      mu <- exp(eta)\n" +
            "      colSums(((Y - mu * (Y + 1) / (mu + 1)) -\n" +
            "                 exp(\n" +
            "                   pnbinom(\n" +
            "                     0,\n" +
            "                     mu = mu,\n" +
            "                     size = 1,\n" +
            "                     log.p = TRUE\n" +
            "                   ) -\n" +
            "                     pnbinom(\n" +
            "                       0,\n" +
            "                       mu = mu,\n" +
            "                       size = 1,\n" +
            "                       lower.tail = FALSE,\n" +
            "                       log.p = TRUE\n" +
            "                     ) -\n" +
            "                     log(mu + 1) + eta\n" +
            "                 )) * weights * X)\n" +
            "    }\n" +
            "    \n" +
            "    gradNegBin <- function(parms) {\n" +
            "      eta <- as.vector(X %*% parms[1:k] + offset)\n" +
            "      mu <- exp(eta)\n" +
            "      theta <- exp(parms[k + 1])\n" +
            "      logratio <- pnbinom(0,\n" +
            "                          mu = mu,\n" +
            "                          size = theta,\n" +
            "                          log.p = TRUE) -\n" +
            "        pnbinom(\n" +
            "          0,\n" +
            "          mu = mu,\n" +
            "          size = theta,\n" +
            "          lower.tail = FALSE,\n" +
            "          log.p = TRUE\n" +
            "        )\n" +
            "      rval <- colSums(((Y - mu * (Y + theta) / (mu + theta)) -\n" +
            "                         exp(\n" +
            "                           logratio + log(theta) - log(mu + theta) + eta\n" +
            "                         )) * weights * X)\n" +
            "      rval2 <- sum((\n" +
            "        digamma(Y + theta) - digamma(theta) +\n" +
            "          log(theta) - log(mu + theta) + 1 - (Y + theta) / (mu + theta) +\n" +
            "          exp(logratio) * (log(theta) - log(mu + theta) + 1 - theta /\n" +
            "                             (mu + theta))\n" +
            "      ) * weights) * theta\n" +
            "      c(rval, rval2)\n" +
            "    }\n" +
            "    \n" +
            "    gradNBFixed <- function(parms) {\n" +
            "      eta <- as.vector(X %*% parms + offset)\n" +
            "      mu <- exp(eta)\n" +
            "      logratio <- pnbinom(0,\n" +
            "                          mu = mu,\n" +
            "                          size = theta,\n" +
            "                          log.p = TRUE) -\n" +
            "        pnbinom(\n" +
            "          0,\n" +
            "          mu = mu,\n" +
            "          size = theta,\n" +
            "          lower.tail = FALSE,\n" +
            "          log.p = TRUE\n" +
            "        )\n" +
            "      colSums(((Y - mu * (Y + theta) / (mu + theta)) -\n" +
            "                 exp(\n" +
            "                   logratio + log(theta) - log(mu + theta) + eta\n" +
            "                 )) * weights * X)\n" +
            "    }\n" +
            "    gradNBExtended <- function(parms) {\n" +
            "      eta <- as.vector(X %*% parms[1:k] + offset)\n" +
            "      mu <- exp(eta)\n" +
            "      theta <- exp(parms[k + 1])\n" +
            "      \n" +
            "      derivation <-\n" +
            "        sapply(seq(0, truncPoint), function(i) {\n" +
            "          (i - mu * (i + theta) / (mu + theta)) * dnbinom(i, mu = mu, size = theta)\n" +
            "        })\n" +
            "      \n" +
            "      derivation <- if (is.null(dim(derivation))) {\n" +
            "        sum(derivation)\n" +
            "      } else{\n" +
            "        apply(derivation, 1, sum)\n" +
            "      }\n" +
            "      # set offset\n" +
            "      difflogtrunc <-\n" +
            "        derivation / (pnbinom(\n" +
            "          truncPoint,\n" +
            "          mu = mu,\n" +
            "          size = theta,\n" +
            "          lower.tail = FALSE\n" +
            "        ) + 1 / (4 * n))\n" +
            "      # difflogtrunc <-\n" +
            "      #   derivation / pnbinom(truncPoint,\n" +
            "      #                         mu = mu,\n" +
            "      #                         size = theta,\n" +
            "      #                         lower.tail = FALSE)\n" +
            "      rval <-\n" +
            "        colSums(((Y - mu * (Y + theta) / (mu + theta)) + difflogtrunc) * weights * X)\n" +
            "      \n" +
            "      derivation2 <- sapply(seq(0, truncPoint),\n" +
            "                            function(i) {\n" +
            "                              (\n" +
            "                                digamma(i + theta) - digamma(theta) +\n" +
            "                                  log(theta) - log(mu + theta) + 1 - (i + theta) / (mu + theta)\n" +
            "                              ) * dnbinom(i, mu = mu, size = theta)\n" +
            "                            })\n" +
            "      derivation2 <- if (is.null(dim(derivation2))) {\n" +
            "        sum(derivation2)\n" +
            "      } else{\n" +
            "        apply(derivation2, 1, sum)\n" +
            "      }\n" +
            "      #set offset\n" +
            "      difflogtrunc2 <-\n" +
            "        derivation2 / (pnbinom(\n" +
            "          truncPoint,\n" +
            "          mu = mu,\n" +
            "          size = theta,\n" +
            "          lower.tail = FALSE\n" +
            "        ) + 1 / (4 * n))\n" +
            "      # difflogtrunc2 <-\n" +
            "      #   derivation2 / pnbinom(truncPoint,\n" +
            "      #                          mu = mu,\n" +
            "      #                          size = theta,\n" +
            "      #                          lower.tail = FALSE)\n" +
            "      rval2 <- sum((\n" +
            "        digamma(Y + theta) - digamma(theta) +\n" +
            "          log(theta) - log(mu + theta) + 1 - (Y + theta) / (mu + theta) +\n" +
            "          difflogtrunc2\n" +
            "      ) * weights) * theta\n" +
            "      c(rval, rval2)\n" +
            "    }\n" +
            "    \n" +
            "    ## dist/theta processing\n" +
            "    if (!missing(theta)) {\n" +
            "      if (!missing(dist))\n" +
            "        warning(\"supply either 'theta' or 'dist' but not both, 'dist' is ignored\")\n" +
            "      if (!is.null(theta) && theta <= 0)\n" +
            "        stop(\"theta has to be > 0\")\n" +
            "      dist <- if (is.null(theta)) {\n" +
            "        \"negbin\"\n" +
            "      } else if (!is.finite(theta)) {\n" +
            "        \"poisson\"\n" +
            "      } else if (isTRUE(all.equal(theta, 1))) {\n" +
            "        \"geometric\"\n" +
            "      } else {\n" +
            "        \"negbin-fixed\"\n" +
            "      }\n" +
            "    } else {\n" +
            "      dist <- match.arg(dist)\n" +
            "      theta <- switch(\n" +
            "        dist,\n" +
            "        \"poisson\" = Inf,\n" +
            "        \"geometric\" = 1,\n" +
            "        \"negbin\" = NULL,\n" +
            "        \"negbin-extended\" = NULL\n" +
            "      )\n" +
            "    }\n" +
            "    \n" +
            "    ## collect likelihood components\n" +
            "    llfun <- switch(\n" +
            "      dist,\n" +
            "      \"poisson\" = llPoisson,\n" +
            "      \"geometric\" = llGeom,\n" +
            "      \"negbin\" = llNegBin,\n" +
            "      \"negbin-fixed\" = llNBFixed,\n" +
            "      \"negbin-extended\" = llNBExtended\n" +
            "    )\n" +
            "    grad <- switch(\n" +
            "      dist,\n" +
            "      \"poisson\" = gradPoisson,\n" +
            "      \"geometric\" = gradGeom,\n" +
            "      \"negbin\" = gradNegBin,\n" +
            "      \"negbin-fixed\" = gradNBFixed,\n" +
            "      \"negbin-extended\" = gradNBExtended\n" +
            "    )\n" +
            "    \n" +
            "    ## call and formula\n" +
            "    cl <- match.call()\n" +
            "    if (missing(data))\n" +
            "      data <- environment(formula)\n" +
            "    mf <- match.call(expand.dots = FALSE)\n" +
            "    m <-\n" +
            "      match(c(\"formula\", \"data\", \"subset\", \"na.action\", \"weights\", \"offset\"),\n" +
            "            names(mf),\n" +
            "            0)\n" +
            "    mf <- mf[c(1, m)]\n" +
            "    #  print(mf)\n" +
            "    mf$drop.unused.levels <- TRUE\n" +
            "    \n" +
            "    ## call model.frame()\n" +
            "    mf[[1]] <- as.name(\"model.frame\")\n" +
            "    # print(mf)\n" +
            "    mf <- eval(mf, parent.frame())\n" +
            "    #print(mf)\n" +
            "    \n" +
            "    ## extract terms, model matrices, response\n" +
            "    mt <- terms(formula, data = data)\n" +
            "    X <- model.matrix(mt, mf)\n" +
            "    Y <- model.response(mf, \"numeric\")\n" +
            "    \n" +
            "    ## sanity checks\n" +
            "    if (length(Y) < 1)\n" +
            "      stop(\"empty model\")\n" +
            "    if (any(Y < 0))\n" +
            "      stop(\"invalid dependent variable, negative counts\")\n" +
            "    if (any(Y == 0))\n" +
            "      stop(\"invalid dependent variable, no zeros allowed\")\n" +
            "    if (!isTRUE(all.equal(as.vector(Y), as.integer(round(Y + 0.001)))))\n" +
            "      stop(\"invalid dependent variable, non-integer values\")\n" +
            "    Y <- as.integer(round(Y + 0.001))\n" +
            "    \n" +
            "    ## convenience variables\n" +
            "    n <- length(Y)\n" +
            "    k <- NCOL(X)\n" +
            "    \n" +
            "    ## weights and offset\n" +
            "    weights <- model.weights(mf)\n" +
            "    if (is.null(weights))\n" +
            "      weights <- 1\n" +
            "    if (length(weights) == 1)\n" +
            "      weights <- rep(weights, n)\n" +
            "    weights <- as.vector(weights)\n" +
            "    names(weights) <- rownames(mf)\n" +
            "    \n" +
            "    offset <- model.offset(mf)\n" +
            "    if (is.null(offset))\n" +
            "      offset <- 0\n" +
            "    if (length(offset) == 1)\n" +
            "      offset <- rep(offset, n)\n" +
            "    offset <- as.vector(offset)\n" +
            "    \n" +
            "    ## starting values\n" +
            "    start <- control$start\n" +
            "    start_theta <- NULL\n" +
            "    if (!is.null(start)) {\n" +
            "      if (dist != \"negbin\" && dist != \"negbin-extended\") {\n" +
            "        start_theta <- NULL\n" +
            "        if (length(start) != k) {\n" +
            "          warning(\"invalid starting values, model coefficients not correctly specified\")\n" +
            "          start <- NULL\n" +
            "        }\n" +
            "      } else {\n" +
            "        if (length(start) == k + 1) {\n" +
            "          start_theta <- start[k + 1]\n" +
            "          start <- start[1:k]\n" +
            "        } else if (length(start) == k) {\n" +
            "          start_theta <- NULL\n" +
            "        } else {\n" +
            "          warning(\"invalid starting values, model coefficients not correctly specified\")\n" +
            "          start <- start_theta <- NULL\n" +
            "        }\n" +
            "      }\n" +
            "    }\n" +
            "    \n" +
            "    ## default starting values\n" +
            "    if (is.null(start))\n" +
            "      start <-\n" +
            "      glm.fit(X,\n" +
            "              Y,\n" +
            "              family = poisson(),\n" +
            "              weights = weights,\n" +
            "              offset = offset)$coefficients\n" +
            "    if (is.null(start_theta))\n" +
            "      start_theta <- 1\n" +
            "    if (dist == \"negbin\" ||\n" +
            "        dist == \"negbin-extended\")\n" +
            "      start <- c(start, log(start_theta))\n" +
            "    \n" +
            "    ## model fitting\n" +
            "    ## control parameters\n" +
            "    method <- control$method\n" +
            "    hessian <- control$hessian\n" +
            "    ocontrol <- control\n" +
            "    control$method <- control$hessian <- control$start <- NULL\n" +
            "    \n" +
            "    ## ML estimation\n" +
            "    fit <- optim(\n" +
            "      fn = llfun,\n" +
            "      gr = grad,\n" +
            "      par = start,\n" +
            "      method = method,\n" +
            "      #set lower bound\n" +
            "      #lower = c(rep(-exp(5),k),log(0.00001)),\n" +
            "      hessian = hessian,\n" +
            "      control = control\n" +
            "    )\n" +
            "    \n" +
            "    ## coefficients\n" +
            "    cf <- fit$par[1:k]\n" +
            "    if (dist == \"negbin\" ||\n" +
            "        dist == \"negbin-extended\")\n" +
            "      theta <- as.vector(exp(fit$par[k + 1]))\n" +
            "    names(cf) <- colnames(X)\n" +
            "    \n" +
            "    ## covariances\n" +
            "    library(MASS)\n" +
            "    vc <- -ginv(as.matrix(fit$hessian))\n" +
            "    #vc <- -solve(as.matrix(fit$hessian))\n" +
            "    if (dist == \"negbin\" || dist == \"negbin-extended\") {\n" +
            "      SE.logtheta <- as.vector(sqrt(diag(vc)[k + 1]))\n" +
            "      vc <- vc[-(k + 1),-(k + 1), drop = FALSE]\n" +
            "    } else {\n" +
            "      SE.logtheta <- NULL\n" +
            "    }\n" +
            "    colnames(vc) <- rownames(vc) <- colnames(X)\n" +
            "    \n" +
            "    ## fitted and residuals\n" +
            "    mu <- exp(X %*% cf + offset)[, 1]\n" +
            "    p0 <-\n" +
            "      if (dist == \"poisson\")\n" +
            "        ppois(0,\n" +
            "              lambda = mu,\n" +
            "              lower.tail = FALSE,\n" +
            "              log.p = TRUE)\n" +
            "    else\n" +
            "      pnbinom(\n" +
            "        truncPoint,\n" +
            "        size = theta,\n" +
            "        mu = mu,\n" +
            "        lower.tail = FALSE,\n" +
            "        log.p = TRUE\n" +
            "      )\n" +
            "    Yhat <- exp(log(mu) - p0)\n" +
            "    res <- sqrt(weights) * (Y - Yhat)\n" +
            "    \n" +
            "    ## effective observations\n" +
            "    nobs <- sum(weights > 0) ## = n - sum(weights == 0)\n" +
            "    \n" +
            "    rval <- list(\n" +
            "      coefficients = cf,\n" +
            "      residuals = res,\n" +
            "      fitted.values = Yhat,\n" +
            "      optim = fit,\n" +
            "      method = method,\n" +
            "      control = control,\n" +
            "      start = start,\n" +
            "      weights = if (identical(as.vector(weights), rep(1, n)))\n" +
            "        NULL\n" +
            "      else\n" +
            "        weights,\n" +
            "      offset = if (identical(offset, rep(0, n)))\n" +
            "        NULL\n" +
            "      else\n" +
            "        offset,\n" +
            "      n = nobs,\n" +
            "      df.null = nobs - 1 - (dist == \"negbin\" ||\n" +
            "                              dist == \"negbin-extended\"),\n" +
            "      df.residual = nobs - k - (dist == \"negbin\" ||\n" +
            "                                  dist == \"negbin-extended\"),\n" +
            "      terms = mt,\n" +
            "      theta = theta,\n" +
            "      SE.logtheta = SE.logtheta,\n" +
            "      loglik = fit$value,\n" +
            "      vcov = vc,\n" +
            "      dist = dist,\n" +
            "      converged = fit$convergence < 1,\n" +
            "      call = cl,\n" +
            "      formula = formula,\n" +
            "      levels = .getXlevels(mt, mf),\n" +
            "      contrasts = attr(X, \"contrasts\")\n" +
            "    )\n" +
            "    if (model)\n" +
            "      rval$model <- mf\n" +
            "    if (y)\n" +
            "      rval$y <- Y\n" +
            "    if (x)\n" +
            "      rval$x <- X\n" +
            "    \n" +
            "    class(rval) <- \"zerotrunc\"\n" +
            "    return(rval)\n" +
            "  }\n" +
            "\n" +
            "zerotrunc.control <-\n" +
            "  #function(method = \"L-BFGS-B\",\n" +
            "  function(method = \"BFGS\",\n" +
            "           maxit = 10000,\n" +
            "           start = NULL,\n" +
            "           ...) {\n" +
            "    rval <- list(method = method,\n" +
            "                 maxit = maxit,\n" +
            "                 start = start)\n" +
            "    rval <- c(rval, list(...))\n" +
            "    if (!is.null(rval$fnscale))\n" +
            "      warning(\"fnscale must not be modified\")\n" +
            "    rval$fnscale <- -1\n" +
            "    if (!is.null(rval$hessian))\n" +
            "      warning(\"hessian must not be modified\")\n" +
            "    rval$hessian <- TRUE\n" +
            "    if (is.null(rval$reltol))\n" +
            "      rval$reltol <- .Machine$double.eps ^ (1 / 1.6)\n" +
            "    rval\n" +
            "  }\n" +
            "\n" +
            "coef.zerotrunc <- function(object, ...) {\n" +
            "  object$coefficients\n" +
            "}\n" +
            "\n" +
            "vcov.zerotrunc <- function(object, ...) {\n" +
            "  object$vcov\n" +
            "}\n" +
            "\n" +
            "logLik.zerotrunc <- function(object, ...) {\n" +
            "  structure(\n" +
            "    object$loglik,\n" +
            "    df = object$n - object$df.residual,\n" +
            "    nobs = object$n,\n" +
            "    class = \"logLik\"\n" +
            "  )\n" +
            "}\n" +
            "\n" +
            "nobs.zerotrunc <- function(object, ...)\n" +
            "  object$n\n" +
            "\n" +
            "print.zerotrunc <-\n" +
            "  function(x, digits = max(3, getOption(\"digits\") - 3), ...)\n" +
            "  {\n" +
            "    if (x$dist == \"negbin-fixed\") {\n" +
            "      dist <- \"negbin\"\n" +
            "      fixed <- TRUE\n" +
            "    } else {\n" +
            "      dist <- x$dist\n" +
            "      fixed <- FALSE\n" +
            "    }\n" +
            "    \n" +
            "    cat(\"\\nCall:\", deparse(x$call, width.cutoff = floor(getOption(\"width\") * 0.85)), \"\", sep = \"\\n\")\n" +
            "    \n" +
            "    if (!x$converged) {\n" +
            "      cat(\"model did not converge\\n\")\n" +
            "    } else {\n" +
            "      cat(paste(\"Coefficients (truncated \", dist, \" with log link):\\n\", sep = \"\"))\n" +
            "      print.default(format(x$coefficients, digits = digits),\n" +
            "                    print.gap = 2,\n" +
            "                    quote = FALSE)\n" +
            "      cat(\"\\n\")\n" +
            "      if (dist == \"negbin\" ||\n" +
            "          dist == \"negbin-extended\")\n" +
            "        cat(paste(\n" +
            "          ifelse(fixed, \"Theta (fixed) =\", \"Theta =\"),\n" +
            "          round(x$theta, digits),\n" +
            "          \"\\n\\n\"\n" +
            "        ))\n" +
            "    }\n" +
            "    \n" +
            "    invisible(x)\n" +
            "  }\n" +
            "\n" +
            "summary.zerotrunc <- function(object, truncPoint = 0,  ...)\n" +
            "{\n" +
            "  ## deviance residuals\n" +
            "  object$residuals <-\n" +
            "    residuals(object, truncPoint = truncPoint, type = \"deviance\")\n" +
            "  \n" +
            "  ## compute z statistics\n" +
            "  cf <- object$coefficients\n" +
            "  se <- sqrt(abs(diag(object$vcov)))\n" +
            "  k <- length(cf)\n" +
            "  \n" +
            "  if (object$dist == \"negbin\" ||\n" +
            "      object$dist == \"negbin-extended\") {\n" +
            "    cf <- c(cf, \"Log(theta)\" = as.vector(log(object$theta)))\n" +
            "    se <- c(se, object$SE.logtheta)\n" +
            "  }\n" +
            "  zstat <- cf / se\n" +
            "  pval <- 2 * pnorm(-abs(zstat))\n" +
            "  cf <- cbind(cf, se, zstat, pval)\n" +
            "  colnames(cf) <-\n" +
            "    c(\"Estimate\", \"Std. Error\", \"z value\", \"Pr(>|z|)\")\n" +
            "  object$coefficients <- cf\n" +
            "  \n" +
            "  ## number of iterations\n" +
            "  object$iterations <- tail(na.omit(object$optim$count), 1)\n" +
            "  \n" +
            "  ## delete some slots\n" +
            "  object$fitted.values <-\n" +
            "    object$terms <- object$model <- object$y <-\n" +
            "    object$x <-\n" +
            "    object$levels <- object$contrasts <- object$start <- NULL\n" +
            "  \n" +
            "  ## return\n" +
            "  class(object) <- \"summary.zerotrunc\"\n" +
            "  object\n" +
            "}\n" +
            "\n" +
            "print.summary.zerotrunc <-\n" +
            "  function(x, digits = max(3, getOption(\"digits\") - 3), ...)\n" +
            "  {\n" +
            "    cat(\"\\nCall:\", deparse(x$call, width.cutoff = floor(getOption(\"width\") * 0.85)), \"\", sep = \"\\n\")\n" +
            "    \n" +
            "    if (!x$converged) {\n" +
            "      cat(\"model did not converge\\n\")\n" +
            "    } else {\n" +
            "      if (x$dist == \"negbin-fixed\") {\n" +
            "        dist <- \"negbin\"\n" +
            "        fixed <- TRUE\n" +
            "      } else {\n" +
            "        dist <- x$dist\n" +
            "        fixed <- FALSE\n" +
            "      }\n" +
            "      \n" +
            "      cat(\"Deviance residuals:\\n\")\n" +
            "      print(structure(\n" +
            "        quantile(x$residuals),\n" +
            "        names = c(\"Min\", \"1Q\", \"Median\", \"3Q\", \"Max\")\n" +
            "      ), digits = digits, ...)\n" +
            "      \n" +
            "      cat(paste(\"\\nCoefficients (truncated \", dist, \" with log link):\\n\", sep = \"\"))\n" +
            "      printCoefmat(x$coefficients, digits = digits, ...)\n" +
            "      \n" +
            "      if (dist == \"negbin\" ||\n" +
            "          dist == \"negbin-extended\")\n" +
            "        cat(paste(\n" +
            "          ifelse(fixed, \"\\nTheta (fixed) =\", \"\\nTheta =\"),\n" +
            "          round(x$theta, digits)\n" +
            "        ))\n" +
            "      cat(paste(\n" +
            "        \"\\nNumber of iterations in\",\n" +
            "        x$method,\n" +
            "        \"optimization:\",\n" +
            "        x$iterations,\n" +
            "        \"\\n\"\n" +
            "      ))\n" +
            "      cat(\n" +
            "        \"Log-likelihood:\",\n" +
            "        formatC(x$loglik, digits = digits),\n" +
            "        \"on\",\n" +
            "        x$n - x$df.residual,\n" +
            "        \"Df\\n\"\n" +
            "      )\n" +
            "    }\n" +
            "    \n" +
            "    invisible(x)\n" +
            "  }\n" +
            "\n" +
            "terms.zerotrunc <- function(x, ...) {\n" +
            "  x$terms\n" +
            "}\n" +
            "\n" +
            "model.frame.zerotrunc <- function(formula, ...) {\n" +
            "  if (!is.null(formula$model))\n" +
            "    return(formula$model)\n" +
            "  NextMethod()\n" +
            "}\n" +
            "\n" +
            "model.matrix.zerotrunc <- function(object, ...) {\n" +
            "  rval <- if (!is.null(object$x))\n" +
            "    object$x\n" +
            "  else\n" +
            "    model.matrix(object$terms, model.frame(object), contrasts = object$contrasts)\n" +
            "  return(rval)\n" +
            "}\n" +
            "\n" +
            "predict.zerotrunc <-\n" +
            "  function(object,\n" +
            "           newdata,\n" +
            "           truncPoint = 0,\n" +
            "           type = c(\"response\", \"prob\", \"count\", \"zero\"),\n" +
            "           na.action = na.pass,\n" +
            "           ...)\n" +
            "  {\n" +
            "    type <- match.arg(type)\n" +
            "    ## if no new data supplied\n" +
            "    if (missing(newdata)) {\n" +
            "      if (type != \"response\") {\n" +
            "        if (!is.null(object$x)) {\n" +
            "          X <- object$x\n" +
            "        } else if (!is.null(object$model)) {\n" +
            "          X <-\n" +
            "            model.matrix(object$terms, object$model, contrasts = object$contrasts)\n" +
            "        } else {\n" +
            "          stop(\"predicted probabilities cannot be computed with missing newdata\")\n" +
            "        }\n" +
            "        offset <-\n" +
            "          if (is.null(object$offset))\n" +
            "            rep(0, NROW(X))\n" +
            "        else\n" +
            "          object$offset\n" +
            "      } else {\n" +
            "        return(object$fitted.values)\n" +
            "      }\n" +
            "    } else {\n" +
            "      mf <-\n" +
            "        model.frame(\n" +
            "          delete.response(object$terms),\n" +
            "          newdata,\n" +
            "          na.action = na.action,\n" +
            "          xlev = object$levels\n" +
            "        )\n" +
            "      X <-\n" +
            "        model.matrix(delete.response(object$terms), mf, contrasts = object$contrasts)\n" +
            "      offset <- if (!is.null(off.num <-\n" +
            "                             attr(object$terms, \"offset\")))\n" +
            "        eval(attr(object$terms, \"variables\")[[off.num + 1]], newdata)\n" +
            "      else if (!is.null(object$offset))\n" +
            "        eval(object$call$offset, newdata)\n" +
            "      if (is.null(offset))\n" +
            "        offset <- rep(0, NROW(X))\n" +
            "    }\n" +
            "    \n" +
            "    mu <- exp(X %*% object$coefficients + offset)[, 1]\n" +
            "    ptrunc <-\n" +
            "      if (object$dist == \"poisson\")\n" +
            "        ppois(0,\n" +
            "              lambda = mu,\n" +
            "              lower.tail = FALSE,\n" +
            "              log.p = TRUE)\n" +
            "    else\n" +
            "      pnbinom(\n" +
            "        truncPoint,\n" +
            "        size = object$theta,\n" +
            "        mu = mu,\n" +
            "        lower.tail = FALSE,\n" +
            "        log.p = TRUE\n" +
            "      )\n" +
            "    \n" +
            "    if (type == \"response\")\n" +
            "      rval <- exp(log(mu) - ptrunc)\n" +
            "    if (type == \"count\")\n" +
            "      rval <- mu\n" +
            "    if (type == \"zero\")\n" +
            "      rval <- exp(ptrunc)\n" +
            "    \n" +
            "    ## predicted probabilities\n" +
            "    if (type == \"prob\") {\n" +
            "      y <-\n" +
            "        if (!is.null(object$y))\n" +
            "          object$y\n" +
            "      else\n" +
            "        model.response(model.frame(object))\n" +
            "      yUnique <- 1:max(y)\n" +
            "      nUnique <- length(yUnique)\n" +
            "      rval <- matrix(NA, nrow = length(mu), ncol = nUnique)\n" +
            "      dimnames(rval) <- list(rownames(X), yUnique)\n" +
            "      \n" +
            "      if (object$dist == \"poisson\") {\n" +
            "        for (i in 1:nUnique)\n" +
            "          rval[, i] <-\n" +
            "            exp(dpois(yUnique[i], lambda = mu, log = TRUE) - ptrunc)\n" +
            "      } else {\n" +
            "        for (i in 1:nUnique)\n" +
            "          rval[, i] <-\n" +
            "            exp(dnbinom(\n" +
            "              yUnique[i],\n" +
            "              mu = mu,\n" +
            "              size = object$theta,\n" +
            "              log = TRUE\n" +
            "            ) - ptrunc)\n" +
            "      }\n" +
            "    }\n" +
            "    \n" +
            "    rval\n" +
            "  }\n" +
            "\n" +
            "fitted.zerotrunc <- function(object, ...) {\n" +
            "  object$fitted.values\n" +
            "}\n" +
            "\n" +
            "\n" +
            "predprob.zerotrunc <- function(obj, truncPoint, ...) {\n" +
            "  predict(obj, truncPoint, type = \"prob\", ...)\n" +
            "}\n" +
            "\n" +
            "extractAIC.zerotrunc <-\n" +
            "  function(fit, scale = NULL, k = 2, ...) {\n" +
            "    c(attr(logLik(fit), \"df\"), AIC(fit, k = k))\n" +
            "  }\n" +
            "\n" +
            "estfun.zerotrunc <- function(x, truncPoint = 0, ...) {\n" +
            "  ## extract data\n" +
            "  Y <- if (is.null(x$y))\n" +
            "    model.response(model.frame(x))\n" +
            "  else\n" +
            "    x$y\n" +
            "  X <- model.matrix(x)\n" +
            "  beta <- coef(x)\n" +
            "  theta <- x$theta\n" +
            "  offset <- if (is.null(x$offset))\n" +
            "    0\n" +
            "  else\n" +
            "    x$offset\n" +
            "  wts <- weights(x)\n" +
            "  if (is.null(wts))\n" +
            "    wts <- 1\n" +
            "  \n" +
            "  ## count component: working residuals\n" +
            "  eta <- as.vector(X %*% beta + offset)\n" +
            "  mu <- exp(eta)\n" +
            "  \n" +
            "  wres <- as.numeric(Y > 0) * switch(\n" +
            "    x$dist,\n" +
            "    \"poisson\" = {\n" +
            "      (Y - mu) - exp(\n" +
            "        ppois(0, lambda = mu, log.p = TRUE) -\n" +
            "          ppois(\n" +
            "            0,\n" +
            "            lambda = mu,\n" +
            "            lower.tail = FALSE,\n" +
            "            log.p = TRUE\n" +
            "          ) + eta\n" +
            "      )\n" +
            "    },\n" +
            "    \"geometric\" = {\n" +
            "      (Y - mu * (Y + 1) / (mu + 1)) - exp(\n" +
            "        pnbinom(\n" +
            "          0,\n" +
            "          mu = mu,\n" +
            "          size = 1,\n" +
            "          log.p = TRUE\n" +
            "        ) -\n" +
            "          pnbinom(\n" +
            "            0,\n" +
            "            mu = mu,\n" +
            "            size = 1,\n" +
            "            lower.tail = FALSE,\n" +
            "            log.p = TRUE\n" +
            "          ) - log(mu + 1) + eta\n" +
            "      )\n" +
            "    },\n" +
            "    \"negbin\" = {\n" +
            "      (Y - mu * (Y + theta) / (mu + theta)) - exp(\n" +
            "        pnbinom(\n" +
            "          0,\n" +
            "          mu = mu,\n" +
            "          size = theta,\n" +
            "          log.p = TRUE\n" +
            "        ) -\n" +
            "          pnbinom(\n" +
            "            0,\n" +
            "            mu = mu,\n" +
            "            size = theta,\n" +
            "            lower.tail = FALSE,\n" +
            "            log.p = TRUE\n" +
            "          ) +\n" +
            "          log(theta) - log(mu + theta) + eta\n" +
            "      )\n" +
            "    },\n" +
            "    \"negbin-extended\" = {\n" +
            "      derivation4 <-\n" +
            "        sapply(seq(0, truncPoint), function(k) {\n" +
            "          (k - mu * (k + theta) / (mu + theta)) * dnbinom(k, mu = mu, size = theta)\n" +
            "        })\n" +
            "      derivation4 <-\n" +
            "        if (is.null(dim(derivation4))) {\n" +
            "          sum(derivation4)\n" +
            "        } else{\n" +
            "          apply(derivation4, 1, sum)\n" +
            "        }\n" +
            "      difflogtrunc4 <-\n" +
            "        derivation4 / pnbinom(truncPoint,\n" +
            "                              mu = mu,\n" +
            "                              size = theta,\n" +
            "                              lower.tail = FALSE)\n" +
            "      ((Y - mu * (Y + theta) / (mu + theta)) - difflogtrunc4)\n" +
            "    }\n" +
            "  )\n" +
            "  \n" +
            "  ## compute gradient from data\n" +
            "  rval <- cbind(wres * wts * X)\n" +
            "  colnames(rval) <- names(beta)\n" +
            "  rownames(rval) <- rownames(X)\n" +
            "  return(rval)\n" +
            "}\n" +
            "\n" +
            "getSummary.zerotrunc <- function(obj, alpha = 0.05, ...) {\n" +
            "  ## extract summary object\n" +
            "  s <- summary(obj)\n" +
            "  \n" +
            "  ## coefficient matrix and confidence interval\n" +
            "  ## compute confidence interval manually to include Log(theta)\n" +
            "  cf <- cbind(\n" +
            "    s$coefficients,\n" +
            "    s$coefficients[, 1] + qnorm(alpha / 2) * s$coefficients[, 2],\n" +
            "    s$coefficients[, 1] + qnorm(1 - alpha / 2) * s$coefficients[, 2]\n" +
            "  )\n" +
            "  colnames(cf) <- c(\"est\", \"se\", \"stat\", \"p\", \"lwr\", \"upr\")\n" +
            "  \n" +
            "  ## further summary statistics\n" +
            "  sstat <- c(\n" +
            "    \"theta\" = s$theta,\n" +
            "    \"N\" = nobs(obj),\n" +
            "    \"logLik\" = as.vector(logLik(obj)),\n" +
            "    \"AIC\" = AIC(obj),\n" +
            "    \"BIC\" = BIC(obj)\n" +
            "  )\n" +
            "  \n" +
            "  ## return everything\n" +
            "  return(\n" +
            "    list(\n" +
            "      coef = cf,\n" +
            "      sumstat = sstat,\n" +
            "      contrasts = obj$contrasts,\n" +
            "      xlevels = obj$levels,\n" +
            "      call = obj$call\n" +
            "    )\n" +
            "  )\n" +
            "}\n" +
            "\n" +
            "summarySimple.zerotrunc <- function(object, ...)\n" +
            "{\n" +
            "  ## pearson residuals\n" +
            "  #object$residuals <- residuals(object, type = \"pearson\")\n" +
            "  \n" +
            "  ## compute z statistics\n" +
            "  cf <- object$coefficients\n" +
            "  se <- sqrt(diag(object$vcov))\n" +
            "  k <- length(cf)\n" +
            "  \n" +
            "  if (object$dist == \"negbin\") {\n" +
            "    cf <- c(cf, \"Log(theta)\" = as.vector(log(object$theta)))\n" +
            "    se <- c(se, object$SE.logtheta)\n" +
            "  }\n" +
            "  zstat <- cf / se\n" +
            "  pval <- 2 * pnorm(-abs(zstat))\n" +
            "  #cf <- cbind(cf, se, zstat, pval)\n" +
            "  len = length(cf)\n" +
            "  txt <- \"  Variable\\tEstimate\\tStd. Error\\tz value\\tPr(>|z|)\"\n" +
            "  for (i in 1:len) {\n" +
            "    txt1 <-\n" +
            "      paste(paste(\"  \", names(cf)[i], sep = \"\"), cf[i], se[i], zstat[i], pval[i], sep =\n" +
            "              \"\\t\")\n" +
            "    txt <- paste(txt, txt1, sep = \"\\n\")\n" +
            "  }\n" +
            "  txt1 <- paste(\"  Theta =\", object$theta)\n" +
            "  txt <- paste(txt, txt1, sep = \"\\n\")\n" +
            "  txt1 <- paste(\"  Log-likelihood: \", object$loglik)\n" +
            "  txt <- paste(txt, txt1, sep = \"\\n\")\n" +
            "  txt1 <- paste(\"  AIC: \", AIC(object))\n" +
            "  txt <- paste(txt, txt1, sep = \"\\n\")\n" +
            "  \n" +
            "  ## number of iterations\n" +
            "  object$iterations <- tail(na.omit(object$optim$count), 1)\n" +
            "  txt1 <-\n" +
            "    paste(\"  Number of iterations in BFGS optimization: \",\n" +
            "          object$iterations)\n" +
            "  txt <- paste(txt, txt1, sep = \"\\n\")\n" +
            "  \n" +
            "  ## delete some slots\n" +
            "  object$fitted.values <-\n" +
            "    object$terms <- object$model <- object$y <-\n" +
            "    object$x <-\n" +
            "    object$levels <- object$contrasts <- object$start <- NULL\n" +
            "  \n" +
            "  \n" +
            "  ## return\n" +
            "  txt\n" +
            "}\n" +
            "\n" +
            "\n" +
            "# Function to compute residuals for zero-truncated negative binomial regression\n" +
            "residuals.zrnbFull <- function(znbr, dfull, truncPoint = 0, type = c(\"deviance\", \"pearson\", \"response\",\"rqr\")) {\n" +
            "  # Extracting relevant columns from the dataframe\n" +
            "  X2 <- dfull[, names(znbr$coefficients)[2:length(znbr$coefficients)]]\n" +
            "  X1 <- rep(1, dim(X2)[1])\n" +
            "  X <- data.frame(X1, X2)\n" +
            "  \n" +
            "  y <- dfull[, 1]\n" +
            "  wts <- 1\n" +
            "  \n" +
            "  # Computing mu\n" +
            "  X <- data.matrix(X)\n" +
            "  cf <- matrix(znbr$coefficients, nrow = length(znbr$coefficients), ncol = 1)\n" +
            "  mu <- exp(X %*% cf)\n" +
            "  theta <- znbr$theta\n" +
            "  \n" +
            "  # Computing p0\n" +
            "  p0 <- pnbinom(truncPoint, size = theta, mu = mu, lower.tail = FALSE, log.p = TRUE)\n" +
            "  \n" +
            "  # Computing yhat and residuals\n" +
            "  yhat <- exp(log(mu) - p0)\n" +
            "  res <- (y - yhat)\n" +
            "  \n" +
            "  # Switch case for different types of residuals\n" +
            "  switch(\n" +
            "    type,\n" +
            "    \n" +
            "    \"response\" = {\n" +
            "      return(res)\n" +
            "    },\n" +
            "    \n" +
            "    \"pearson\" = {\n" +
            "      p0 <- mu / yhat\n" +
            "      vv <- (mu + (1 + 1 / theta - 1 / p0) * mu ^ 2) / p0\n" +
            "      return(res / sqrt(vv))\n" +
            "    },\n" +
            "    \n" +
            "    \"deviance\" = {\n" +
            "      # Function to compute mu2y\n" +
            "      mu2y <- function(mu) {\n" +
            "        derivation3 <- sapply(seq(0, truncPoint), function(i) {\n" +
            "          (i - mu) * dnbinom(i, mu = mu, size = theta)\n" +
            "        })\n" +
            "        derivation3 <- if (is.null(dim(derivation3))) {\n" +
            "          sum(derivation3)\n" +
            "        } else{\n" +
            "          apply(derivation3, 1, sum)\n" +
            "        }\n" +
            "        difflogtrunc3 <- derivation3 / ifelse(mu > 0,\n" +
            "                                              pnbinom(truncPoint, size = theta, mu = mu, lower.tail = FALSE),\n" +
            "                                              1)\n" +
            "        mu - difflogtrunc3\n" +
            "      }\n" +
            "      # Function to compute y2mu\n" +
            "      y2mu <- function(y) {\n" +
            "        yunique <- sort(unique(y))\n" +
            "        munique <- sapply(yunique, function(z) {\n" +
            "          f <- function(mu) z - mu2y(mu)\n" +
            "          ifelse(f(0) * f(z) < 0, uniroot(f, interval = c(0, z))$root, mu)\n" +
            "        })\n" +
            "        munique[factor(y, levels = yunique)]\n" +
            "      }\n" +
            "      # Function to compute log likelihood\n" +
            "      ll <- function(mu) {\n" +
            "        dnbinom(y, size = theta, mu = mu, log = TRUE) -\n" +
            "          pnbinom(truncPoint, size = theta, mu = mu, lower.tail = FALSE, log.p = TRUE)\n" +
            "      }\n" +
            "      # Return deviance residuals\n" +
            "      return(sqrt(wts) * sign(y - yhat) * sqrt(2 * abs(ll(y2mu(y)) - ll(mu))))\n" +
            "    },\n" +
            "    \"rqr\" = {\n" +
            "      p0 <- pnbinom(truncPoint, size = theta, mu = mu)\n" +
            "      pdf <- function(y) {\n" +
            "                 (pnbinom(y, size = theta, mu = mu)-p0)/(1-p0)\n" +
            "      }\n" +
            "      a <- ifelse(y > truncPoint, pdf(y), 0)\n" +
            "      b <- ifelse(y+1 > truncPoint, pdf(y+1), 0)\n" +
            "      u <- runif(n = length(y), min = a, max = b)\n" +
            "      \n" +
            "      \n" +
            "      #1E-323 may be the minimal values for qnorm\n" +
            "      u[u<=1E-323]<-1E-323\n" +
            "      #get quantile close to 1\n" +
            "      a <- rep(0.1, length(u))\n" +
            "      u[is.na(u)] <- 1E-323\n" +
            "      a[u > 0.5] <- u[u > 0.5]\n" +
            "      a<-1-a\n" +
            "      a[a<=1E-323]<-1E-323\n" +
            "      \n" +
            "      a<--qnorm(a)\n" +
            "      u<- qnorm(u)\n" +
            "      u[u > 0] <- a[a>0]\n" +
            "      \n" +
            "      u\n" +
            "    }\n" +
            "  )\n" +
            "}\n" +
            "\n" +
            "\n" +
            "residuals.zerotrunc <-\n" +
            "  function(object,\n" +
            "           truncPoint = 0,\n" +
            "           type = c(\"deviance\", \"pearson\", \"response\",\"rqr\"),\n" +
            "           ...) {\n" +
            "    type <- match.arg(type)\n" +
            "    res <- object$residuals\n" +
            "    wts <- object$weights\n" +
            "    if (is.null(wts))\n" +
            "      wts <- 1\n" +
            "    \n" +
            "    switch(\n" +
            "      type,\n" +
            "      \n" +
            "      \"response\" = {\n" +
            "        return(res)\n" +
            "      },\n" +
            "      \n" +
            "      \"pearson\" = {\n" +
            "        mu <- predict(object, truncPoint = truncPoint, type = \"count\")\n" +
            "        p0 <- mu / object$fitted.values\n" +
            "        theta1 <- 1 / object$theta\n" +
            "        vv <-\n" +
            "          (mu + (1 + 1 / object$theta - 1 / p0) * mu ^ 2) / p0\n" +
            "        return(res / sqrt(vv))\n" +
            "      },\n" +
            "      \n" +
            "      \"deviance\" = {\n" +
            "        yhat <- object$fitted.values\n" +
            "        y <- yhat + object$residuals / sqrt(wts)\n" +
            "        \n" +
            "        mu <-\n" +
            "          predict(object, type = \"count\", truncPoint = truncPoint)\n" +
            "        theta <- object$theta\n" +
            "        \n" +
            "        if (object$dist == \"poisson\") {\n" +
            "          mu2y <-\n" +
            "            function(mu)\n" +
            "              mu / ifelse(mu > 0, ppois(0, lambda = mu, lower.tail = FALSE), 1)\n" +
            "          y2mu <- function(y) {\n" +
            "            yunique <- sort(unique(y))\n" +
            "            munique <- sapply(yunique,\n" +
            "                              function(z)\n" +
            "                                uniroot(function(mu)\n" +
            "                                  z - mu2y(mu), interval = c(0, z))$root)\n" +
            "            munique[factor(y, levels = yunique)]\n" +
            "          }\n" +
            "          \n" +
            "          ll <- function(mu) {\n" +
            "            dpois(y, lambda = mu, log = TRUE) -\n" +
            "              ppois(0,\n" +
            "                    lambda = mu,\n" +
            "                    lower.tail = FALSE,\n" +
            "                    log.p = TRUE)\n" +
            "          }\n" +
            "        } else {\n" +
            "          mu2y <- function(mu) {\n" +
            "            derivation3 <-\n" +
            "              sapply(seq(0, truncPoint), function(i) {\n" +
            "                (i - mu) * dnbinom(i, mu = mu, size = theta)\n" +
            "              })\n" +
            "            \n" +
            "            derivation3 <- if (is.null(dim(derivation3))) {\n" +
            "              sum(derivation3)\n" +
            "            } else{\n" +
            "              apply(derivation3, 1, sum)\n" +
            "            }\n" +
            "            \n" +
            "            difflogtrunc3 <-\n" +
            "              derivation3 / ifelse(mu > 0,\n" +
            "                                   pnbinom(\n" +
            "                                     truncPoint,\n" +
            "                                     size = theta,\n" +
            "                                     mu = mu,\n" +
            "                                     lower.tail = FALSE\n" +
            "                                   ),\n" +
            "                                   1)\n" +
            "            mu - difflogtrunc3\n" +
            "          }\n" +
            "          y2mu <- function(y) {\n" +
            "            yunique <- sort(unique(y))\n" +
            "            \n" +
            "            munique <- sapply(yunique, function(z) {\n" +
            "              f <- function(mu)\n" +
            "                z - mu2y(mu)\n" +
            "              #print(uniroot(f, interval = c(0, z))$root)\n" +
            "              # ifelse(f(truncPoint) * f(z) < 0, uniroot(f, interval = c(truncPoint, z))$root, mu)\n" +
            "              ifelse(f(0) * f(z) < 0, uniroot(f, interval = c(0, z))$root, mu)\n" +
            "            })\n" +
            "            \n" +
            "            munique[factor(y, levels = yunique)]\n" +
            "          }\n" +
            "          ll <- function(mu) {\n" +
            "            dnbinom(y,\n" +
            "                    size = theta,\n" +
            "                    mu = mu,\n" +
            "                    log = TRUE) -  pnbinom(\n" +
            "                      truncPoint,\n" +
            "                      size = theta,\n" +
            "                      mu = mu,\n" +
            "                      lower.tail = FALSE,\n" +
            "                      log.p = TRUE\n" +
            "                    )\n" +
            "          }\n" +
            "        }\n" +
            "        \n" +
            "        return(sqrt(wts) * sign(y - yhat) * sqrt(2 * abs(ll(y2mu(\n" +
            "          y\n" +
            "        )) - ll(mu))))\n" +
            "      },\n" +
            "      \n" +
            "      \"rqr\" = {\n" +
            "        #yhat <- object$fitted.values\n" +
            "        #y <- yhat + object$residuals / sqrt(wts)\n" +
            "        y <- object$y\n" +
            "        mu <- predict(object, type = \"count\", truncPoint = truncPoint)\n" +
            "        theta <- object$theta\n" +
            "        \n" +
            "        \n" +
            "        p0 <- pnbinom(truncPoint, size = theta, mu = mu)\n" +
            "        pdf <- function(y) {\n" +
            "          (pnbinom(y, size = theta, mu = mu)-p0)/(1-p0)\n" +
            "        }\n" +
            "        a <- ifelse(y > truncPoint, pdf(y), 0)\n" +
            "        b <- ifelse(y+1 > truncPoint, pdf(y+1), 0)\n" +
            "        u <- runif(n = length(y), min = a, max = b)\n" +
            "        \n" +
            "        #1E-323 may be the minimal values for qnorm\n" +
            "        u[u<=1E-323]<-1E-323\n" +
            "        #get quantile close to 1\n" +
            "        a <- rep(0.1, length(u))\n" +
            "        u[is.na(u)] <- 1E-323\n" +
            "        a[u > 0.5] <- u[u > 0.5]\n" +
            "        a<-1-a\n" +
            "        a[a<=1E-323]<-1E-323\n" +
            "        #print(paste(length(u),length(a),sep = \" \"))\n" +
            "        a<--qnorm(a)\n" +
            "        u<- qnorm(u)\n" +
            "        #print(paste(length(u),length(a),sep = \" \"))\n" +
            "        u[u > 0] <- a[a>0]\n" +
            "        \n" +
            "        u\n" +
            "      }\n" +
            "    )\n" +
            "  }\n" +
            "\n" +
            "residuals.possionFull <-\n" +
            "  function(possion, dfull, truncPoint = 0) {\n" +
            "    X <- dfull[, 1:dim(dfull)[2]]\n" +
            "    X[, 1] <- 1\n" +
            "    \n" +
            "    y <- dfull[, 1]\n" +
            "    \n" +
            "    wts <- 1\n" +
            "    \n" +
            "    X <- data.matrix(X)\n" +
            "    cf <-\n" +
            "      matrix(possion$coefficients,\n" +
            "             nrow = length(possion$coefficients),\n" +
            "             ncol = 1)\n" +
            "    mu <- exp(X %*% cf)\n" +
            "    \n" +
            "    p0 <-\n" +
            "      ppois(\n" +
            "        truncPoint,\n" +
            "        lambda = mu,\n" +
            "        lower.tail = FALSE,\n" +
            "        log.p = TRUE\n" +
            "      )\n" +
            "    \n" +
            "    yhat <- exp(log(mu) - p0)\n" +
            "    res <- (y - yhat)\n" +
            "    \n" +
            "    mu2y <-\n" +
            "      function(mu)\n" +
            "        mu / ifelse(mu > 0, ppois(truncPoint, lambda = mu, lower.tail = FALSE), 1)\n" +
            "    y2mu <- function(y) {\n" +
            "      yunique <- sort(unique(y))\n" +
            "      munique <- sapply(yunique,\n" +
            "                        function(z)\n" +
            "                          uniroot(function(mu)\n" +
            "                            z - mu2y(mu), interval = c(0, z))$root)\n" +
            "      munique[factor(y, levels = yunique)]\n" +
            "    }\n" +
            "    ll <- function(mu) {\n" +
            "      dpois(y, lambda = mu, log = TRUE) -\n" +
            "        ppois(\n" +
            "          truncPoint,\n" +
            "          lambda = mu,\n" +
            "          lower.tail = FALSE,\n" +
            "          log.p = TRUE\n" +
            "        )\n" +
            "    }\n" +
            "    \n" +
            "    return(sqrt(wts) * sign(y - yhat) * sqrt(2 * abs(ll(y2mu(\n" +
            "      y\n" +
            "    )) - ll(mu))))\n" +
            "  }\n";

    //Update the RQR, but it seems similar
   public final String sourceCodeR="# Note: The functions are modified based on the 'zerotrunc' functions in the 'countreg' R package.\n" +
            "# URL: https://r-forge.r-project.org/R/?group_id=522\n" +
            "# Please acknowledge the countreg package if you use these codes.\n" +
            "\n" +
            "# =========================================================================================\n" +
            "# SECTION 1: MAIN MODEL FITTING FUNCTION\n" +
            "# =========================================================================================\n" +
            "\n" +
            "zerotrunc <- function(formula, data, subset, na.action, weights, offset,\n" +
            "                      truncPoint = 0,\n" +
            "                      dist = c(\"poisson\", \"negbin\", \"geometric\", \"negbin-extended\"),\n" +
            "                      theta = Inf, control = zerotrunc.control(...),\n" +
            "                      model = TRUE, y = TRUE, x = FALSE, ...) {\n" +
            "  \n" +
            "  # ---------------------------------------------------------\n" +
            "  # 1.1 Define Likelihood Components\n" +
            "  # ---------------------------------------------------------\n" +
            "  llPoisson <- function(parms) {\n" +
            "    mu <- as.vector(exp(X %*% parms + offset))\n" +
            "    sum(weights * (dpois(Y, lambda = mu, log = TRUE) - \n" +
            "                   ppois(0, lambda = mu, lower.tail = FALSE, log.p = TRUE)))\n" +
            "  }\n" +
            "  \n" +
            "  llNegBin <- function(parms) {\n" +
            "    mu <- as.vector(exp(X %*% parms[1:k] + offset))\n" +
            "    theta <- exp(parms[k + 1])\n" +
            "    sum(weights * suppressWarnings(\n" +
            "      dnbinom(Y, size = theta, mu = mu, log = TRUE) -\n" +
            "      pnbinom(0, size = theta, mu = mu, lower.tail = FALSE, log.p = TRUE)\n" +
            "    ))\n" +
            "  }\n" +
            "  \n" +
            "  llGeom <- function(parms) llNegBin(c(parms, 0))\n" +
            "  \n" +
            "  llNBFixed <- function(parms) llNegBin(c(parms, log(theta)))\n" +
            "  \n" +
            "  llNBExtended <- function(parms) {\n" +
            "    mu <- as.vector(exp(X %*% parms[1:k] + offset))\n" +
            "    theta <- exp(parms[k + 1])\n" +
            "    sum(weights * suppressWarnings(\n" +
            "      dnbinom(Y, size = theta, mu = mu, log = TRUE) -\n" +
            "      pnbinom(truncPoint, size = theta, mu = mu, lower.tail = FALSE, log.p = TRUE)\n" +
            "    ))\n" +
            "  }\n" +
            "  \n" +
            "  # ---------------------------------------------------------\n" +
            "  # 1.2 Define Gradient Components\n" +
            "  # ---------------------------------------------------------\n" +
            "  gradPoisson <- function(parms) {\n" +
            "    eta <- as.vector(X %*% parms + offset)\n" +
            "    mu <- exp(eta)\n" +
            "    diff <- (Y - mu) - exp(ppois(0, lambda = mu, log.p = TRUE) - \n" +
            "                           ppois(0, lambda = mu, lower.tail = FALSE, log.p = TRUE) + eta)\n" +
            "    colSums(diff * weights * X)\n" +
            "  }\n" +
            "  \n" +
            "  gradGeom <- function(parms) {\n" +
            "    eta <- as.vector(X %*% parms + offset)\n" +
            "    mu <- exp(eta)\n" +
            "    diff <- (Y - mu * (Y + 1) / (mu + 1)) - \n" +
            "            exp(pnbinom(0, mu = mu, size = 1, log.p = TRUE) -\n" +
            "                pnbinom(0, mu = mu, size = 1, lower.tail = FALSE, log.p = TRUE) - \n" +
            "                log(mu + 1) + eta)\n" +
            "    colSums(diff * weights * X)\n" +
            "  }\n" +
            "  \n" +
            "  gradNegBin <- function(parms) {\n" +
            "    eta <- as.vector(X %*% parms[1:k] + offset)\n" +
            "    mu <- exp(eta)\n" +
            "    theta <- exp(parms[k + 1])\n" +
            "    logratio <- pnbinom(0, mu = mu, size = theta, log.p = TRUE) -\n" +
            "                pnbinom(0, mu = mu, size = theta, lower.tail = FALSE, log.p = TRUE)\n" +
            "                \n" +
            "    rval <- colSums(((Y - mu * (Y + theta) / (mu + theta)) - \n" +
            "                     exp(logratio + log(theta) - log(mu + theta) + eta)) * weights * X)\n" +
            "                     \n" +
            "    rval2 <- sum((digamma(Y + theta) - digamma(theta) +\n" +
            "                  log(theta) - log(mu + theta) + 1 - (Y + theta) / (mu + theta) +\n" +
            "                  exp(logratio) * (log(theta) - log(mu + theta) + 1 - theta / (mu + theta))\n" +
            "                 ) * weights) * theta\n" +
            "    c(rval, rval2)\n" +
            "  }\n" +
            "  \n" +
            "  gradNBFixed <- function(parms) {\n" +
            "    eta <- as.vector(X %*% parms + offset)\n" +
            "    mu <- exp(eta)\n" +
            "    logratio <- pnbinom(0, mu = mu, size = theta, log.p = TRUE) -\n" +
            "                pnbinom(0, mu = mu, size = theta, lower.tail = FALSE, log.p = TRUE)\n" +
            "    colSums(((Y - mu * (Y + theta) / (mu + theta)) - \n" +
            "             exp(logratio + log(theta) - log(mu + theta) + eta)) * weights * X)\n" +
            "  }\n" +
            "  \n" +
            "  gradNBExtended <- function(parms) {\n" +
            "    eta <- as.vector(X %*% parms[1:k] + offset)\n" +
            "    mu <- exp(eta)\n" +
            "    theta <- exp(parms[k + 1])\n" +
            "    \n" +
            "    # Derivation 1\n" +
            "    derivation <- sapply(seq(0, truncPoint), function(i) {\n" +
            "      (i - mu * (i + theta) / (mu + theta)) * dnbinom(i, mu = mu, size = theta)\n" +
            "    })\n" +
            "    derivation <- if (is.null(dim(derivation))) sum(derivation) else rowSums(derivation)\n" +
            "    difflogtrunc <- derivation / (pnbinom(truncPoint, mu = mu, size = theta, lower.tail = FALSE) + 1 / (4 * n))\n" +
            "    rval <- colSums(((Y - mu * (Y + theta) / (mu + theta)) + difflogtrunc) * weights * X)\n" +
            "    \n" +
            "    # Derivation 2\n" +
            "    derivation2 <- sapply(seq(0, truncPoint), function(i) {\n" +
            "      (digamma(i + theta) - digamma(theta) + log(theta) - log(mu + theta) + 1 - \n" +
            "      (i + theta) / (mu + theta)) * dnbinom(i, mu = mu, size = theta)\n" +
            "    })\n" +
            "    derivation2 <- if (is.null(dim(derivation2))) sum(derivation2) else rowSums(derivation2)\n" +
            "    difflogtrunc2 <- derivation2 / (pnbinom(truncPoint, mu = mu, size = theta, lower.tail = FALSE) + 1 / (4 * n))\n" +
            "    rval2 <- sum((digamma(Y + theta) - digamma(theta) + log(theta) - log(mu + theta) + 1 - \n" +
            "                  (Y + theta) / (mu + theta) + difflogtrunc2) * weights) * theta\n" +
            "    c(rval, rval2)\n" +
            "  }\n" +
            "  \n" +
            "  # ---------------------------------------------------------\n" +
            "  # 1.3 Distribution & Theta Processing\n" +
            "  # ---------------------------------------------------------\n" +
            "  if (!missing(theta)) {\n" +
            "    if (!missing(dist)) warning(\"Supply either 'theta' or 'dist' but not both, 'dist' is ignored\")\n" +
            "    if (!is.null(theta) && theta <= 0) stop(\"Theta has to be > 0\")\n" +
            "    dist <- if (is.null(theta)) \"negbin\"\n" +
            "            else if (!is.finite(theta)) \"poisson\"\n" +
            "            else if (isTRUE(all.equal(theta, 1))) \"geometric\"\n" +
            "            else \"negbin-fixed\"\n" +
            "  } else {\n" +
            "    dist <- match.arg(dist)\n" +
            "    theta <- switch(dist,\n" +
            "                    \"poisson\" = Inf,\n" +
            "                    \"geometric\" = 1,\n" +
            "                    \"negbin\" = NULL,\n" +
            "                    \"negbin-extended\" = NULL)\n" +
            "  }\n" +
            "  \n" +
            "  llfun <- switch(dist,\n" +
            "                  \"poisson\" = llPoisson, \"geometric\" = llGeom,\n" +
            "                  \"negbin\" = llNegBin, \"negbin-fixed\" = llNBFixed,\n" +
            "                  \"negbin-extended\" = llNBExtended)\n" +
            "                  \n" +
            "  grad <- switch(dist,\n" +
            "                 \"poisson\" = gradPoisson, \"geometric\" = gradGeom,\n" +
            "                 \"negbin\" = gradNegBin, \"negbin-fixed\" = gradNBFixed,\n" +
            "                 \"negbin-extended\" = gradNBExtended)\n" +
            "  \n" +
            "  # ---------------------------------------------------------\n" +
            "  # 1.4 Data Preparation & Sanity Checks\n" +
            "  # ---------------------------------------------------------\n" +
            "  cl <- match.call()\n" +
            "  if (missing(data)) data <- environment(formula)\n" +
            "  \n" +
            "  mf <- match.call(expand.dots = FALSE)\n" +
            "  m <- match(c(\"formula\", \"data\", \"subset\", \"na.action\", \"weights\", \"offset\"), names(mf), 0)\n" +
            "  mf <- mf[c(1, m)]\n" +
            "  mf$drop.unused.levels <- TRUE\n" +
            "  mf[[1]] <- as.name(\"model.frame\")\n" +
            "  mf <- eval(mf, parent.frame())\n" +
            "  \n" +
            "  mt <- terms(formula, data = data)\n" +
            "  X <- model.matrix(mt, mf)\n" +
            "  Y <- model.response(mf, \"numeric\")\n" +
            "  \n" +
            "  if (length(Y) < 1) stop(\"Empty model\")\n" +
            "  if (any(Y < 0)) stop(\"Invalid dependent variable: negative counts\")\n" +
            "  if (any(Y == 0)) stop(\"Invalid dependent variable: no zeros allowed\")\n" +
            "  if (!isTRUE(all.equal(as.vector(Y), as.integer(round(Y + 0.001))))) stop(\"Invalid dependent variable: non-integer values\")\n" +
            "  Y <- as.integer(round(Y + 0.001))\n" +
            "  \n" +
            "  n <- length(Y)\n" +
            "  k <- NCOL(X)\n" +
            "  \n" +
            "  weights <- model.weights(mf)\n" +
            "  if (is.null(weights)) weights <- rep(1, n)\n" +
            "  if (length(weights) == 1) weights <- rep(weights, n)\n" +
            "  weights <- as.vector(weights)\n" +
            "  names(weights) <- rownames(mf)\n" +
            "  \n" +
            "  offset <- model.offset(mf)\n" +
            "  if (is.null(offset)) offset <- rep(0, n)\n" +
            "  if (length(offset) == 1) offset <- rep(offset, n)\n" +
            "  offset <- as.vector(offset)\n" +
            "  \n" +
            "  # ---------------------------------------------------------\n" +
            "  # 1.5 Starting Values Initialization\n" +
            "  # ---------------------------------------------------------\n" +
            "  start <- control$start\n" +
            "  start_theta <- NULL\n" +
            "  if (!is.null(start)) {\n" +
            "    if (dist != \"negbin\" && dist != \"negbin-extended\") {\n" +
            "      start_theta <- NULL\n" +
            "      if (length(start) != k) {\n" +
            "        warning(\"Invalid starting values, model coefficients not correctly specified\")\n" +
            "        start <- NULL\n" +
            "      }\n" +
            "    } else {\n" +
            "      if (length(start) == k + 1) {\n" +
            "        start_theta <- start[k + 1]\n" +
            "        start <- start[1:k]\n" +
            "      } else if (length(start) == k) {\n" +
            "        start_theta <- NULL\n" +
            "      } else {\n" +
            "        warning(\"Invalid starting values, model coefficients not correctly specified\")\n" +
            "        start <- start_theta <- NULL\n" +
            "      }\n" +
            "    }\n" +
            "  }\n" +
            "  \n" +
            "  if (is.null(start)) {\n" +
            "    start <- glm.fit(X, Y, family = poisson(), weights = weights, offset = offset)$coefficients\n" +
            "  }\n" +
            "  if (is.null(start_theta)) start_theta <- 1\n" +
            "  if (dist %in% c(\"negbin\", \"negbin-extended\")) start <- c(start, log(start_theta))\n" +
            "  \n" +
            "  # ---------------------------------------------------------\n" +
            "  # 1.6 Optimization (ML Estimation)\n" +
            "  # ---------------------------------------------------------\n" +
            "  method <- control$method\n" +
            "  hessian <- control$hessian\n" +
            "  control$method <- control$hessian <- control$start <- NULL\n" +
            "  \n" +
            "  fit <- optim(fn = llfun, gr = grad, par = start, method = method, \n" +
            "               hessian = hessian, control = control)\n" +
            "  \n" +
            "  cf <- fit$par[1:k]\n" +
            "  if (dist %in% c(\"negbin\", \"negbin-extended\")) theta <- as.vector(exp(fit$par[k + 1]))\n" +
            "  names(cf) <- colnames(X)\n" +
            "  \n" +
            "  suppressMessages(library(MASS))\n" +
            "  vc <- -ginv(as.matrix(fit$hessian))\n" +
            "  \n" +
            "  if (dist %in% c(\"negbin\", \"negbin-extended\")) {\n" +
            "    SE.logtheta <- as.vector(sqrt(abs(diag(vc)[k + 1])))\n" +
            "    vc <- vc[-(k + 1), -(k + 1), drop = FALSE]\n" +
            "  } else {\n" +
            "    SE.logtheta <- NULL\n" +
            "  }\n" +
            "  colnames(vc) <- rownames(vc) <- colnames(X)\n" +
            "  \n" +
            "  mu <- exp(X %*% cf + offset)[, 1]\n" +
            "  p0 <- if (dist == \"poisson\") ppois(0, lambda = mu, lower.tail = FALSE, log.p = TRUE)\n" +
            "        else pnbinom(truncPoint, size = theta, mu = mu, lower.tail = FALSE, log.p = TRUE)\n" +
            "        \n" +
            "  Yhat <- exp(log(mu) - p0)\n" +
            "  res <- sqrt(weights) * (Y - Yhat)\n" +
            "  nobs <- sum(weights > 0)\n" +
            "  \n" +
            "  # ---------------------------------------------------------\n" +
            "  # 1.7 Wrap Up Result Object\n" +
            "  # ---------------------------------------------------------\n" +
            "  rval <- list(\n" +
            "    coefficients = cf, residuals = res, fitted.values = Yhat,\n" +
            "    optim = fit, method = method, control = control, start = start,\n" +
            "    weights = if (identical(as.vector(weights), rep(1, n))) NULL else weights,\n" +
            "    offset = if (identical(offset, rep(0, n))) NULL else offset,\n" +
            "    n = nobs,\n" +
            "    df.null = nobs - 1 - (dist %in% c(\"negbin\", \"negbin-extended\")),\n" +
            "    df.residual = nobs - k - (dist %in% c(\"negbin\", \"negbin-extended\")),\n" +
            "    terms = mt, theta = theta, SE.logtheta = SE.logtheta, loglik = fit$value,\n" +
            "    vcov = vc, dist = dist, converged = fit$convergence < 1,\n" +
            "    call = cl, formula = formula, levels = .getXlevels(mt, mf),\n" +
            "    contrasts = attr(X, \"contrasts\")\n" +
            "  )\n" +
            "  \n" +
            "  if (model) rval$model <- mf\n" +
            "  if (y) rval$y <- Y\n" +
            "  if (x) rval$x <- X\n" +
            "  \n" +
            "  class(rval) <- \"zerotrunc\"\n" +
            "  return(rval)\n" +
            "}\n" +
            "\n" +
            "# =========================================================================================\n" +
            "# SECTION 2: S3 METHODS FOR ZEROTRUNC OBJECTS\n" +
            "# =========================================================================================\n" +
            "\n" +
            "zerotrunc.control <- function(method = \"BFGS\", maxit = 10000, start = NULL, ...) {\n" +
            "  rval <- list(method = method, maxit = maxit, start = start, ...)\n" +
            "  if (!is.null(rval$fnscale)) warning(\"fnscale must not be modified\")\n" +
            "  rval$fnscale <- -1\n" +
            "  if (!is.null(rval$hessian)) warning(\"hessian must not be modified\")\n" +
            "  rval$hessian <- TRUE\n" +
            "  if (is.null(rval$reltol)) rval$reltol <- .Machine$double.eps^(1 / 1.6)\n" +
            "  return(rval)\n" +
            "}\n" +
            "\n" +
            "coef.zerotrunc <- function(object, ...) object$coefficients\n" +
            "vcov.zerotrunc <- function(object, ...) object$vcov\n" +
            "nobs.zerotrunc <- function(object, ...) object$n\n" +
            "fitted.zerotrunc <- function(object, ...) object$fitted.values\n" +
            "terms.zerotrunc <- function(x, ...) x$terms\n" +
            "\n" +
            "logLik.zerotrunc <- function(object, ...) {\n" +
            "  structure(object$loglik, df = object$n - object$df.residual, nobs = object$n, class = \"logLik\")\n" +
            "}\n" +
            "\n" +
            "print.zerotrunc <- function(x, digits = max(3, getOption(\"digits\") - 3), ...) {\n" +
            "  dist <- if (x$dist == \"negbin-fixed\") \"negbin\" else x$dist\n" +
            "  fixed <- (x$dist == \"negbin-fixed\")\n" +
            "  \n" +
            "  cat(\"\\nCall:\\n\", deparse(x$call, width.cutoff = floor(getOption(\"width\") * 0.85)), \"\\n\", sep = \"\")\n" +
            "  \n" +
            "  if (!x$converged) {\n" +
            "    cat(\"Model did not converge\\n\")\n" +
            "  } else {\n" +
            "    cat(paste0(\"Coefficients (truncated \", dist, \" with log link):\\n\"))\n" +
            "    print.default(format(x$coefficients, digits = digits), print.gap = 2, quote = FALSE)\n" +
            "    cat(\"\\n\")\n" +
            "    if (dist %in% c(\"negbin\", \"negbin-extended\")) {\n" +
            "      cat(paste0(ifelse(fixed, \"Theta (fixed) = \", \"Theta = \"), round(x$theta, digits), \"\\n\\n\"))\n" +
            "    }\n" +
            "  }\n" +
            "  invisible(x)\n" +
            "}\n" +
            "\n" +
            "summary.zerotrunc <- function(object, truncPoint = 0, ...) {\n" +
            "  object$residuals <- residuals(object, truncPoint = truncPoint, type = \"deviance\")\n" +
            "  \n" +
            "  cf <- object$coefficients\n" +
            "  se <- sqrt(abs(diag(object$vcov)))\n" +
            "  \n" +
            "  if (object$dist %in% c(\"negbin\", \"negbin-extended\")) {\n" +
            "    cf <- c(cf, \"Log(theta)\" = as.vector(log(object$theta)))\n" +
            "    se <- c(se, object$SE.logtheta)\n" +
            "  }\n" +
            "  \n" +
            "  zstat <- cf / se\n" +
            "  pval <- 2 * pnorm(-abs(zstat))\n" +
            "  cf <- cbind(\"Estimate\" = cf, \"Std. Error\" = se, \"z value\" = zstat, \"Pr(>|z|)\" = pval)\n" +
            "  \n" +
            "  object$coefficients <- cf\n" +
            "  object$iterations <- tail(na.omit(object$optim$count), 1)\n" +
            "  \n" +
            "  # Delete unnecessary slots to save space\n" +
            "  object$fitted.values <- object$terms <- object$model <- object$y <- object$x <- \n" +
            "  object$levels <- object$contrasts <- object$start <- NULL\n" +
            "  \n" +
            "  class(object) <- \"summary.zerotrunc\"\n" +
            "  return(object)\n" +
            "}\n" +
            "\n" +
            "print.summary.zerotrunc <- function(x, digits = max(3, getOption(\"digits\") - 3), ...) {\n" +
            "  cat(\"\\nCall:\\n\", deparse(x$call, width.cutoff = floor(getOption(\"width\") * 0.85)), \"\\n\", sep = \"\")\n" +
            "  \n" +
            "  if (!x$converged) {\n" +
            "    cat(\"Model did not converge\\n\")\n" +
            "  } else {\n" +
            "    dist <- if (x$dist == \"negbin-fixed\") \"negbin\" else x$dist\n" +
            "    fixed <- (x$dist == \"negbin-fixed\")\n" +
            "    \n" +
            "    cat(\"Deviance residuals:\\n\")\n" +
            "    print(structure(quantile(x$residuals), names = c(\"Min\", \"1Q\", \"Median\", \"3Q\", \"Max\")), digits = digits, ...)\n" +
            "    \n" +
            "    cat(paste0(\"\\nCoefficients (truncated \", dist, \" with log link):\\n\"))\n" +
            "    printCoefmat(x$coefficients, digits = digits, ...)\n" +
            "    \n" +
            "    if (dist %in% c(\"negbin\", \"negbin-extended\")) {\n" +
            "      cat(paste0(ifelse(fixed, \"\\nTheta (fixed) = \", \"\\nTheta = \"), round(x$theta, digits), \"\\n\"))\n" +
            "    }\n" +
            "    cat(paste0(\"\\nNumber of iterations in \", x$method, \" optimization: \", x$iterations, \"\\n\"))\n" +
            "    cat(paste0(\"Log-likelihood: \", formatC(x$loglik, digits = digits), \" on \", x$n - x$df.residual, \" Df\\n\"))\n" +
            "  }\n" +
            "  invisible(x)\n" +
            "}\n" +
            "\n" +
            "summarySimple.zerotrunc <- function(object, ...) {\n" +
            "  cf <- object$coefficients\n" +
            "  se <- sqrt(abs(diag(object$vcov)))\n" +
            "  \n" +
            "  if (object$dist == \"negbin\") {\n" +
            "    cf <- c(cf, \"Log(theta)\" = as.vector(log(object$theta)))\n" +
            "    se <- c(se, object$SE.logtheta)\n" +
            "  }\n" +
            "  zstat <- cf / se\n" +
            "  pval <- 2 * pnorm(-abs(zstat))\n" +
            "  \n" +
            "  txt <- \"  Variable\\tEstimate\\tStd. Error\\tz value\\tPr(>|z|)\"\n" +
            "  for (i in seq_along(cf)) {\n" +
            "    txt <- paste(txt, paste(paste0(\"  \", names(cf)[i]), cf[i], se[i], zstat[i], pval[i], sep = \"\\t\"), sep = \"\\n\")\n" +
            "  }\n" +
            "  \n" +
            "  txt <- paste(txt, paste(\"  Theta =\", object$theta), sep = \"\\n\")\n" +
            "  txt <- paste(txt, paste(\"  Log-likelihood: \", object$loglik), sep = \"\\n\")\n" +
            "  txt <- paste(txt, paste(\"  AIC: \", AIC(object)), sep = \"\\n\")\n" +
            "  \n" +
            "  object$iterations <- tail(na.omit(object$optim$count), 1)\n" +
            "  txt <- paste(txt, paste(\"  Number of iterations in BFGS optimization: \", object$iterations), sep = \"\\n\")\n" +
            "  \n" +
            "  return(txt)\n" +
            "}\n" +
            "\n" +
            "predict.zerotrunc <- function(object, newdata, truncPoint = 0, type = c(\"response\", \"prob\", \"count\", \"zero\"), na.action = na.pass, ...) {\n" +
            "  type <- match.arg(type)\n" +
            "  \n" +
            "  if (missing(newdata)) {\n" +
            "    if (type == \"response\") return(object$fitted.values)\n" +
            "    \n" +
            "    X <- if (!is.null(object$x)) object$x\n" +
            "         else if (!is.null(object$model)) model.matrix(object$terms, object$model, contrasts = object$contrasts)\n" +
            "         else stop(\"Predicted probabilities cannot be computed with missing newdata\")\n" +
            "    offset <- if (is.null(object$offset)) rep(0, NROW(X)) else object$offset\n" +
            "  } else {\n" +
            "    mf <- model.frame(delete.response(object$terms), newdata, na.action = na.action, xlev = object$levels)\n" +
            "    X <- model.matrix(delete.response(object$terms), mf, contrasts = object$contrasts)\n" +
            "    \n" +
            "    off.num <- attr(object$terms, \"offset\")\n" +
            "    offset <- if (!is.null(off.num)) eval(attr(object$terms, \"variables\")[[off.num + 1]], newdata)\n" +
            "              else if (!is.null(object$offset)) eval(object$call$offset, newdata)\n" +
            "    if (is.null(offset)) offset <- rep(0, NROW(X))\n" +
            "  }\n" +
            "  \n" +
            "  mu <- exp(X %*% object$coefficients + offset)[, 1]\n" +
            "  ptrunc <- if (object$dist == \"poisson\") ppois(0, lambda = mu, lower.tail = FALSE, log.p = TRUE)\n" +
            "            else pnbinom(truncPoint, size = object$theta, mu = mu, lower.tail = FALSE, log.p = TRUE)\n" +
            "  \n" +
            "  if (type == \"response\") return(exp(log(mu) - ptrunc))\n" +
            "  if (type == \"count\") return(mu)\n" +
            "  if (type == \"zero\") return(exp(ptrunc))\n" +
            "  \n" +
            "  if (type == \"prob\") {\n" +
            "    y <- if (!is.null(object$y)) object$y else model.response(model.frame(object))\n" +
            "    yUnique <- 1:max(y)\n" +
            "    rval <- matrix(NA, nrow = length(mu), ncol = length(yUnique), dimnames = list(rownames(X), yUnique))\n" +
            "    \n" +
            "    if (object$dist == \"poisson\") {\n" +
            "      for (i in seq_along(yUnique)) rval[, i] <- exp(dpois(yUnique[i], lambda = mu, log = TRUE) - ptrunc)\n" +
            "    } else {\n" +
            "      for (i in seq_along(yUnique)) rval[, i] <- exp(dnbinom(yUnique[i], mu = mu, size = object$theta, log = TRUE) - ptrunc)\n" +
            "    }\n" +
            "    return(rval)\n" +
            "  }\n" +
            "}\n" +
            "\n" +
            "# =========================================================================================\n" +
            "# SECTION 3: RESIDUALS COMPUTATION FUNCTIONS\n" +
            "# =========================================================================================\n" +
            "\n" +
            "# Helper function to compute mu2y robustly\n" +
            "compute_mu2y <- function(mu, theta, truncPoint) {\n" +
            "  derivation3 <- sapply(seq(0, truncPoint), function(i) {\n" +
            "    (i - mu) * dnbinom(i, mu = mu, size = theta)\n" +
            "  })\n" +
            "  derivation3 <- if (is.null(dim(derivation3))) sum(derivation3) else rowSums(derivation3)\n" +
            "  \n" +
            "  difflogtrunc3 <- derivation3 / ifelse(mu > 0, pnbinom(truncPoint, size = theta, mu = mu, lower.tail = FALSE), 1)\n" +
            "  return(mu - difflogtrunc3)\n" +
            "}\n" +
            "\n" +
            "# Helper function to compute y2mu robustly\n" +
            "compute_y2mu <- function(y, mu, theta, truncPoint) {\n" +
            "  yunique <- sort(unique(y))\n" +
            "  munique <- sapply(yunique, function(z) {\n" +
            "    f <- function(m) z - compute_mu2y(m, theta, truncPoint)\n" +
            "    f0 <- tryCatch(f(0), error = function(e) NA)\n" +
            "    fz <- tryCatch(f(z), error = function(e) NA)\n" +
            "    \n" +
            "    if (is.na(f0) || is.na(fz)) return(z)\n" +
            "    if (f0 * fz < 0) {\n" +
            "      tryCatch(uniroot(f, interval = c(0, z))$root, error = function(e) z)\n" +
            "    } else {\n" +
            "      return(z)\n" +
            "    }\n" +
            "  })\n" +
            "  return(munique[factor(y, levels = yunique)])\n" +
            "}\n" +
            "\n" +
            "residuals.zrnbFull <- function(znbr, dfull, truncPoint = 0, type = c(\"deviance\", \"pearson\", \"response\", \"rqr\", \"exact\")) {\n" +
            "  type <- match.arg(type)\n" +
            "  \n" +
            "  X2 <- dfull[, names(znbr$coefficients)[2:length(znbr$coefficients)], drop = FALSE]\n" +
            "  X <- data.matrix(data.frame(rep(1, nrow(X2)), X2))\n" +
            "  y <- dfull[, 1]\n" +
            "  wts <- 1\n" +
            "  \n" +
            "  cf <- matrix(znbr$coefficients, ncol = 1)\n" +
            "  mu <- as.vector(exp(X %*% cf))\n" +
            "  theta <- znbr$theta\n" +
            "  \n" +
            "  p0 <- pnbinom(truncPoint, size = theta, mu = mu, lower.tail = FALSE, log.p = TRUE)\n" +
            "  yhat <- exp(log(mu) - p0)\n" +
            "  res <- y - yhat\n" +
            "  \n" +
            "  switch(type,\n" +
            "    \"response\" = { return(res) },\n" +
            "    \n" +
            "    \"exact\" = {\n" +
            "      p_num <- pnbinom(y - 1, size = theta, mu = mu, lower.tail = FALSE)\n" +
            "      p_den <- pnbinom(truncPoint, size = theta, mu = mu, lower.tail = FALSE)\n" +
            "      exact_p <- pmin(pmax(p_num / p_den, 1e-16), 1.0)\n" +
            "      return(qnorm(exact_p, lower.tail = FALSE))\n" +
            "    },\n" +
            "    \n" +
            "    \"pearson\" = {\n" +
            "      p0_val <- mu / yhat\n" +
            "      vv <- (mu + (1 + 1 / theta - 1 / p0_val) * mu^2) / p0_val\n" +
            "      return(res / sqrt(vv))\n" +
            "    },\n" +
            "    \n" +
            "    \"deviance\" = {\n" +
            "      ll <- function(m) {\n" +
            "        dnbinom(y, size = theta, mu = m, log = TRUE) - \n" +
            "        pnbinom(truncPoint, size = theta, mu = m, lower.tail = FALSE, log.p = TRUE)\n" +
            "      }\n" +
            "      y2mu_vals <- compute_y2mu(y, mu, theta, truncPoint)\n" +
            "      return(sqrt(wts) * sign(res) * sqrt(2 * abs(ll(y2mu_vals) - ll(mu))))\n" +
            "    },\n" +
            "    \n" +
            "    \"rqr\" = {\n" +
            "      p0_cdf <- pnbinom(truncPoint, size = theta, mu = mu)\n" +
            "      \n" +
            "      cdf_trunc <- function(y_val) {\n" +
            "        cdf <- (pnbinom(y_val, size = theta, mu = mu) - p0_cdf) / (1 - p0_cdf)\n" +
            "        cdf[y_val <= truncPoint] <- 0\n" +
            "        return(cdf)\n" +
            "      }\n" +
            "      \n" +
            "      pmf_trunc <- function(y_val) {\n" +
            "        pmf <- dnbinom(y_val, size = theta, mu = mu) / (1 - p0_cdf)\n" +
            "        pmf[y_val <= truncPoint] <- 0\n" +
            "        return(pmf)\n" +
            "      }\n" +
            "      \n" +
            "      F_star <- cdf_trunc(y - 1) + runif(length(y), 0, 1) * pmf_trunc(y)\n" +
            "      F_star <- pmin(pmax(F_star, 1e-16), 1 - 1e-16)\n" +
            "      return(qnorm(F_star))\n" +
            "    }\n" +
            "  )\n" +
            "}\n" +
            "\n" +
            "residuals.zerotrunc <- function(object, truncPoint = 0, type = c(\"deviance\", \"pearson\", \"response\", \"rqr\", \"exact\"), ...) {\n" +
            "  type <- match.arg(type)\n" +
            "  res <- object$residuals\n" +
            "  wts <- if (is.null(object$weights)) 1 else object$weights\n" +
            "  \n" +
            "  if (type == \"response\") return(res)\n" +
            "  \n" +
            "  # Explicitly resolve required variables across all residual types to prevent scope bugs\n" +
            "  y <- if (!is.null(object$y)) object$y else object$fitted.values + res / sqrt(wts)\n" +
            "  mu <- predict(object, type = \"count\", truncPoint = truncPoint)\n" +
            "  theta <- object$theta\n" +
            "  yhat <- object$fitted.values\n" +
            "\n" +
            "  switch(type,\n" +
            "    \"exact\" = {\n" +
            "      p_num <- pnbinom(y - 1, size = theta, mu = mu, lower.tail = FALSE)\n" +
            "      p_den <- pnbinom(truncPoint, size = theta, mu = mu, lower.tail = FALSE)\n" +
            "      exact_p <- pmin(pmax(p_num / p_den, 1e-16), 1.0)\n" +
            "      return(qnorm(exact_p, lower.tail = FALSE))\n" +
            "    },\n" +
            "    \n" +
            "    \"pearson\" = {\n" +
            "      p0_val <- mu / yhat\n" +
            "      vv <- (mu + (1 + 1 / theta - 1 / p0_val) * mu^2) / p0_val\n" +
            "      return(res / sqrt(vv))\n" +
            "    },\n" +
            "    \n" +
            "    \"deviance\" = {\n" +
            "      if (object$dist == \"poisson\") {\n" +
            "        mu2y_pois <- function(m) m / ifelse(m > 0, ppois(0, lambda = m, lower.tail = FALSE), 1)\n" +
            "        yunique <- sort(unique(y))\n" +
            "        munique <- sapply(yunique, function(z) uniroot(function(m) z - mu2y_pois(m), interval = c(0, z))$root)\n" +
            "        y2mu_vals <- munique[factor(y, levels = yunique)]\n" +
            "        \n" +
            "        ll_pois <- function(m) {\n" +
            "          dpois(y, lambda = m, log = TRUE) - ppois(0, lambda = m, lower.tail = FALSE, log.p = TRUE)\n" +
            "        }\n" +
            "        return(sqrt(wts) * sign(res) * sqrt(2 * abs(ll_pois(y2mu_vals) - ll_pois(mu))))\n" +
            "        \n" +
            "      } else {\n" +
            "        ll_nb <- function(m) {\n" +
            "          dnbinom(y, size = theta, mu = m, log = TRUE) - \n" +
            "          pnbinom(truncPoint, size = theta, mu = m, lower.tail = FALSE, log.p = TRUE)\n" +
            "        }\n" +
            "        y2mu_vals <- compute_y2mu(y, mu, theta, truncPoint)\n" +
            "        return(sqrt(wts) * sign(res) * sqrt(2 * abs(ll_nb(y2mu_vals) - ll_nb(mu))))\n" +
            "      }\n" +
            "    },\n" +
            "    \n" +
            "    \"rqr\" = {\n" +
            "      p0_cdf <- pnbinom(truncPoint, size = theta, mu = mu)\n" +
            "      \n" +
            "      cdf_trunc <- function(y_val) {\n" +
            "        cdf <- (pnbinom(y_val, size = theta, mu = mu) - p0_cdf) / (1 - p0_cdf)\n" +
            "        cdf[y_val <= truncPoint] <- 0\n" +
            "        return(cdf)\n" +
            "      }\n" +
            "      \n" +
            "      pmf_trunc <- function(y_val) {\n" +
            "        pmf <- dnbinom(y_val, size = theta, mu = mu) / (1 - p0_cdf)\n" +
            "        pmf[y_val <= truncPoint] <- 0\n" +
            "        return(pmf)\n" +
            "      }\n" +
            "      \n" +
            "      F_star <- cdf_trunc(y - 1) + runif(length(y), 0, 1) * pmf_trunc(y)\n" +
            "      F_star <- pmin(pmax(F_star, 1e-16), 1 - 1e-16)\n" +
            "      return(qnorm(F_star))\n" +
            "    }\n" +
            "  )\n" +
            "}\n" +
            "\n" +
            "residuals.possionFull <- function(possion, dfull, truncPoint = 0) {\n" +
            "  X <- data.matrix(data.frame(rep(1, nrow(dfull)), dfull[, 2:ncol(dfull)]))\n" +
            "  y <- dfull[, 1]\n" +
            "  wts <- 1\n" +
            "  \n" +
            "  cf <- matrix(possion$coefficients, ncol = 1)\n" +
            "  mu <- as.vector(exp(X %*% cf))\n" +
            "  \n" +
            "  p0 <- ppois(truncPoint, lambda = mu, lower.tail = FALSE, log.p = TRUE)\n" +
            "  yhat <- exp(log(mu) - p0)\n" +
            "  res <- y - yhat\n" +
            "  \n" +
            "  mu2y <- function(m) m / ifelse(m > 0, ppois(truncPoint, lambda = m, lower.tail = FALSE), 1)\n" +
            "  \n" +
            "  yunique <- sort(unique(y))\n" +
            "  munique <- sapply(yunique, function(z) {\n" +
            "    f <- function(m) z - mu2y(m)\n" +
            "    f0 <- tryCatch(f(0), error = function(e) NA)\n" +
            "    fz <- tryCatch(f(z), error = function(e) NA)\n" +
            "    \n" +
            "    if (is.na(f0) || is.na(fz)) return(z)\n" +
            "    if (f0 * fz < 0) {\n" +
            "      tryCatch(uniroot(f, interval = c(0, z))$root, error = function(e) z)\n" +
            "    } else {\n" +
            "      return(z)\n" +
            "    }\n" +
            "  })\n" +
            "  \n" +
            "  y2mu_vals <- munique[factor(y, levels = yunique)]\n" +
            "  \n" +
            "  ll <- function(m) {\n" +
            "    dpois(y, lambda = m, log = TRUE) - ppois(truncPoint, lambda = m, lower.tail = FALSE, log.p = TRUE)\n" +
            "  }\n" +
            "  \n" +
            "  return(sqrt(wts) * sign(res) * sqrt(2 * abs(ll(y2mu_vals) - ll(mu))))\n" +
            "}";

    public final String sourceCodeR2="#note: the functions are modified based on the  zerotrunc functions in the countreg R package https://r-forge.r-project.org/R/?group_id=522\n" +
            "#Please also acknowledge countreg package if you use our codes.\n" +
            "\n" +
            "zerotrunc <-\n" +
            "  function(formula,\n" +
            "           data,\n" +
            "           subset,\n" +
            "           na.action,\n" +
            "           weights,\n" +
            "           offset,\n" +
            "           truncPoint = 0,\n" +
            "           dist = c(\"poisson\", \"negbin\", \"geometric\", \"negbin-extended\"),\n" +
            "           theta = Inf,\n" +
            "           control = zerotrunc.control(...),\n" +
            "           model = TRUE,\n" +
            "           y = TRUE,\n" +
            "           x = FALSE,\n" +
            "           ...)\n" +
            "  {\n" +
            "    ## set up likelihood components\n" +
            "    llPoisson <- function(parms) {\n" +
            "      mu <- as.vector(exp(X %*% parms + offset))\n" +
            "      sum(weights * (\n" +
            "        dpois(Y, lambda = mu, log = TRUE) - ppois(\n" +
            "          0,\n" +
            "          lambda = mu,\n" +
            "          lower.tail = FALSE,\n" +
            "          #if TRUE (default), probabilities are P[X d x], otherwise, P[X > x].\n" +
            "          log.p = TRUE  #if TRUE, probabilities p are given as log(p).\n" +
            "        )\n" +
            "      ))\n" +
            "    }\n" +
            "    \n" +
            "    \n" +
            "    \n" +
            "    llNegBin <- function(parms) {\n" +
            "      ## parameters\n" +
            "      mu <- as.vector(exp(X %*% parms[1:k] + offset))\n" +
            "      theta <- exp(parms[k + 1])\n" +
            "      sum(weights * suppressWarnings(\n" +
            "        dnbinom(\n" +
            "          Y,\n" +
            "          size = theta,\n" +
            "          mu = mu,\n" +
            "          log = TRUE\n" +
            "        ) -\n" +
            "          pnbinom(\n" +
            "            0,\n" +
            "            #An alternative parametrization (often used in ecology) is by the mean mu (see above), and size, the dispersion parameter,\n" +
            "            #where prob = size/(size+mu). The variance is mu + mu^2/size in this parametrization.\n" +
            "            #pnbinom(0,...,lower.tail = FALSE , log.p = TRUE)\u0007�/log(P(X>=1))\n" +
            "            size = theta,\n" +
            "            mu = mu,\n" +
            "            lower.tail = FALSE,\n" +
            "            log.p = TRUE\n" +
            "          )\n" +
            "      ))\n" +
            "    }\n" +
            "    \n" +
            "    llGeom <- function(parms)\n" +
            "      llNegBin(c(parms, 0))\n" +
            "    \n" +
            "    llNBFixed <- function(parms)\n" +
            "      llNegBin(c(parms, log(theta)))\n" +
            "    \n" +
            "    llNBExtended <- function(parms) {\n" +
            "      ## parameters\n" +
            "      mu <- as.vector(exp(X %*% parms[1:k] + offset))\n" +
            "      theta <- exp(parms[k + 1])\n" +
            "      sum(weights * suppressWarnings(\n" +
            "        dnbinom(\n" +
            "          Y,\n" +
            "          size = theta,\n" +
            "          mu = mu,\n" +
            "          log = TRUE\n" +
            "        ) -\n" +
            "          pnbinom(\n" +
            "            truncPoint,\n" +
            "            size = theta,\n" +
            "            mu = mu,\n" +
            "            lower.tail = FALSE,\n" +
            "            log.p = TRUE\n" +
            "          )\n" +
            "      ))\n" +
            "    }\n" +
            "    \n" +
            "    gradPoisson <- function(parms) {\n" +
            "      eta <- as.vector(X %*% parms + offset)\n" +
            "      mu <- exp(eta)\n" +
            "      colSums(((Y - mu) - exp(\n" +
            "        ppois(0, lambda = mu, log.p = TRUE) -\n" +
            "          ppois(\n" +
            "            0,\n" +
            "            lambda = mu,\n" +
            "            lower.tail = FALSE,\n" +
            "            log.p = TRUE\n" +
            "          ) + eta\n" +
            "      )) * weights * X)\n" +
            "    }\n" +
            "    \n" +
            "    gradGeom <- function(parms) {\n" +
            "      eta <- as.vector(X %*% parms + offset)\n" +
            "      mu <- exp(eta)\n" +
            "      colSums(((Y - mu * (Y + 1) / (mu + 1)) -\n" +
            "                 exp(\n" +
            "                   pnbinom(\n" +
            "                     0,\n" +
            "                     mu = mu,\n" +
            "                     size = 1,\n" +
            "                     log.p = TRUE\n" +
            "                   ) -\n" +
            "                     pnbinom(\n" +
            "                       0,\n" +
            "                       mu = mu,\n" +
            "                       size = 1,\n" +
            "                       lower.tail = FALSE,\n" +
            "                       log.p = TRUE\n" +
            "                     ) -\n" +
            "                     log(mu + 1) + eta\n" +
            "                 )) * weights * X)\n" +
            "    }\n" +
            "    \n" +
            "    gradNegBin <- function(parms) {\n" +
            "      eta <- as.vector(X %*% parms[1:k] + offset)\n" +
            "      mu <- exp(eta)\n" +
            "      theta <- exp(parms[k + 1])\n" +
            "      logratio <- pnbinom(0,\n" +
            "                          mu = mu,\n" +
            "                          size = theta,\n" +
            "                          log.p = TRUE) -\n" +
            "        pnbinom(\n" +
            "          0,\n" +
            "          mu = mu,\n" +
            "          size = theta,\n" +
            "          lower.tail = FALSE,\n" +
            "          log.p = TRUE\n" +
            "        )\n" +
            "      rval <- colSums(((Y - mu * (Y + theta) / (mu + theta)) -\n" +
            "                         exp(\n" +
            "                           logratio + log(theta) - log(mu + theta) + eta\n" +
            "                         )) * weights * X)\n" +
            "      rval2 <- sum((\n" +
            "        digamma(Y + theta) - digamma(theta) +\n" +
            "          log(theta) - log(mu + theta) + 1 - (Y + theta) / (mu + theta) +\n" +
            "          exp(logratio) * (log(theta) - log(mu + theta) + 1 - theta /\n" +
            "                             (mu + theta))\n" +
            "      ) * weights) * theta\n" +
            "      c(rval, rval2)\n" +
            "    }\n" +
            "    \n" +
            "    gradNBFixed <- function(parms) {\n" +
            "      eta <- as.vector(X %*% parms + offset)\n" +
            "      mu <- exp(eta)\n" +
            "      logratio <- pnbinom(0,\n" +
            "                          mu = mu,\n" +
            "                          size = theta,\n" +
            "                          log.p = TRUE) -\n" +
            "        pnbinom(\n" +
            "          0,\n" +
            "          mu = mu,\n" +
            "          size = theta,\n" +
            "          lower.tail = FALSE,\n" +
            "          log.p = TRUE\n" +
            "        )\n" +
            "      colSums(((Y - mu * (Y + theta) / (mu + theta)) -\n" +
            "                 exp(\n" +
            "                   logratio + log(theta) - log(mu + theta) + eta\n" +
            "                 )) * weights * X)\n" +
            "    }\n" +
            "    gradNBExtended <- function(parms) {\n" +
            "      eta <- as.vector(X %*% parms[1:k] + offset)\n" +
            "      mu <- exp(eta)\n" +
            "      theta <- exp(parms[k + 1])\n" +
            "      \n" +
            "      derivation <-\n" +
            "        sapply(seq(0, truncPoint), function(i) {\n" +
            "          (i - mu * (i + theta) / (mu + theta)) * dnbinom(i, mu = mu, size = theta)\n" +
            "        })\n" +
            "      \n" +
            "      derivation <- if (is.null(dim(derivation))) {\n" +
            "        sum(derivation)\n" +
            "      } else{\n" +
            "        apply(derivation, 1, sum)\n" +
            "      }\n" +
            "      # set offset\n" +
            "      difflogtrunc <-\n" +
            "        derivation / (pnbinom(\n" +
            "          truncPoint,\n" +
            "          mu = mu,\n" +
            "          size = theta,\n" +
            "          lower.tail = FALSE\n" +
            "        ) + 1 / (4 * n))\n" +
            "      # difflogtrunc <-\n" +
            "      #   derivation / pnbinom(truncPoint,\n" +
            "      #                         mu = mu,\n" +
            "      #                         size = theta,\n" +
            "      #                         lower.tail = FALSE)\n" +
            "      rval <-\n" +
            "        colSums(((Y - mu * (Y + theta) / (mu + theta)) + difflogtrunc) * weights * X)\n" +
            "      \n" +
            "      derivation2 <- sapply(seq(0, truncPoint),\n" +
            "                            function(i) {\n" +
            "                              (\n" +
            "                                digamma(i + theta) - digamma(theta) +\n" +
            "                                  log(theta) - log(mu + theta) + 1 - (i + theta) / (mu + theta)\n" +
            "                              ) * dnbinom(i, mu = mu, size = theta)\n" +
            "                            })\n" +
            "      derivation2 <- if (is.null(dim(derivation2))) {\n" +
            "        sum(derivation2)\n" +
            "      } else{\n" +
            "        apply(derivation2, 1, sum)\n" +
            "      }\n" +
            "      #set offset\n" +
            "      difflogtrunc2 <-\n" +
            "        derivation2 / (pnbinom(\n" +
            "          truncPoint,\n" +
            "          mu = mu,\n" +
            "          size = theta,\n" +
            "          lower.tail = FALSE\n" +
            "        ) + 1 / (4 * n))\n" +
            "      # difflogtrunc2 <-\n" +
            "      #   derivation2 / pnbinom(truncPoint,\n" +
            "      #                          mu = mu,\n" +
            "      #                          size = theta,\n" +
            "      #                          lower.tail = FALSE)\n" +
            "      rval2 <- sum((\n" +
            "        digamma(Y + theta) - digamma(theta) +\n" +
            "          log(theta) - log(mu + theta) + 1 - (Y + theta) / (mu + theta) +\n" +
            "          difflogtrunc2\n" +
            "      ) * weights) * theta\n" +
            "      c(rval, rval2)\n" +
            "    }\n" +
            "    \n" +
            "    ## dist/theta processing\n" +
            "    if (!missing(theta)) {\n" +
            "      if (!missing(dist))\n" +
            "        warning(\"supply either 'theta' or 'dist' but not both, 'dist' is ignored\")\n" +
            "      if (!is.null(theta) && theta <= 0)\n" +
            "        stop(\"theta has to be > 0\")\n" +
            "      dist <- if (is.null(theta)) {\n" +
            "        \"negbin\"\n" +
            "      } else if (!is.finite(theta)) {\n" +
            "        \"poisson\"\n" +
            "      } else if (isTRUE(all.equal(theta, 1))) {\n" +
            "        \"geometric\"\n" +
            "      } else {\n" +
            "        \"negbin-fixed\"\n" +
            "      }\n" +
            "    } else {\n" +
            "      dist <- match.arg(dist)\n" +
            "      theta <- switch(\n" +
            "        dist,\n" +
            "        \"poisson\" = Inf,\n" +
            "        \"geometric\" = 1,\n" +
            "        \"negbin\" = NULL,\n" +
            "        \"negbin-extended\" = NULL\n" +
            "      )\n" +
            "    }\n" +
            "    \n" +
            "    ## collect likelihood components\n" +
            "    llfun <- switch(\n" +
            "      dist,\n" +
            "      \"poisson\" = llPoisson,\n" +
            "      \"geometric\" = llGeom,\n" +
            "      \"negbin\" = llNegBin,\n" +
            "      \"negbin-fixed\" = llNBFixed,\n" +
            "      \"negbin-extended\" = llNBExtended\n" +
            "    )\n" +
            "    grad <- switch(\n" +
            "      dist,\n" +
            "      \"poisson\" = gradPoisson,\n" +
            "      \"geometric\" = gradGeom,\n" +
            "      \"negbin\" = gradNegBin,\n" +
            "      \"negbin-fixed\" = gradNBFixed,\n" +
            "      \"negbin-extended\" = gradNBExtended\n" +
            "    )\n" +
            "    \n" +
            "    ## call and formula\n" +
            "    cl <- match.call()\n" +
            "    if (missing(data))\n" +
            "      data <- environment(formula)\n" +
            "    mf <- match.call(expand.dots = FALSE)\n" +
            "    m <-\n" +
            "      match(c(\"formula\", \"data\", \"subset\", \"na.action\", \"weights\", \"offset\"),\n" +
            "            names(mf),\n" +
            "            0)\n" +
            "    mf <- mf[c(1, m)]\n" +
            "    #  print(mf)\n" +
            "    mf$drop.unused.levels <- TRUE\n" +
            "    \n" +
            "    ## call model.frame()\n" +
            "    mf[[1]] <- as.name(\"model.frame\")\n" +
            "    # print(mf)\n" +
            "    mf <- eval(mf, parent.frame())\n" +
            "    #print(mf)\n" +
            "    \n" +
            "    ## extract terms, model matrices, response\n" +
            "    mt <- terms(formula, data = data)\n" +
            "    X <- model.matrix(mt, mf)\n" +
            "    Y <- model.response(mf, \"numeric\")\n" +
            "    \n" +
            "    ## sanity checks\n" +
            "    if (length(Y) < 1)\n" +
            "      stop(\"empty model\")\n" +
            "    if (any(Y < 0))\n" +
            "      stop(\"invalid dependent variable, negative counts\")\n" +
            "    if (any(Y == 0))\n" +
            "      stop(\"invalid dependent variable, no zeros allowed\")\n" +
            "    if (!isTRUE(all.equal(as.vector(Y), as.integer(round(Y + 0.001)))))\n" +
            "      stop(\"invalid dependent variable, non-integer values\")\n" +
            "    Y <- as.integer(round(Y + 0.001))\n" +
            "    \n" +
            "    ## convenience variables\n" +
            "    n <- length(Y)\n" +
            "    k <- NCOL(X)\n" +
            "    \n" +
            "    ## weights and offset\n" +
            "    weights <- model.weights(mf)\n" +
            "    if (is.null(weights))\n" +
            "      weights <- 1\n" +
            "    if (length(weights) == 1)\n" +
            "      weights <- rep(weights, n)\n" +
            "    weights <- as.vector(weights)\n" +
            "    names(weights) <- rownames(mf)\n" +
            "    \n" +
            "    offset <- model.offset(mf)\n" +
            "    if (is.null(offset))\n" +
            "      offset <- 0\n" +
            "    if (length(offset) == 1)\n" +
            "      offset <- rep(offset, n)\n" +
            "    offset <- as.vector(offset)\n" +
            "    \n" +
            "    ## starting values\n" +
            "    start <- control$start\n" +
            "    start_theta <- NULL\n" +
            "    if (!is.null(start)) {\n" +
            "      if (dist != \"negbin\" && dist != \"negbin-extended\") {\n" +
            "        start_theta <- NULL\n" +
            "        if (length(start) != k) {\n" +
            "          warning(\"invalid starting values, model coefficients not correctly specified\")\n" +
            "          start <- NULL\n" +
            "        }\n" +
            "      } else {\n" +
            "        if (length(start) == k + 1) {\n" +
            "          start_theta <- start[k + 1]\n" +
            "          start <- start[1:k]\n" +
            "        } else if (length(start) == k) {\n" +
            "          start_theta <- NULL\n" +
            "        } else {\n" +
            "          warning(\"invalid starting values, model coefficients not correctly specified\")\n" +
            "          start <- start_theta <- NULL\n" +
            "        }\n" +
            "      }\n" +
            "    }\n" +
            "    \n" +
            "    ## default starting values\n" +
            "    if (is.null(start))\n" +
            "      start <-\n" +
            "      glm.fit(X,\n" +
            "              Y,\n" +
            "              family = poisson(),\n" +
            "              weights = weights,\n" +
            "              offset = offset)$coefficients\n" +
            "    if (is.null(start_theta))\n" +
            "      start_theta <- 1\n" +
            "    if (dist == \"negbin\" ||\n" +
            "        dist == \"negbin-extended\")\n" +
            "      start <- c(start, log(start_theta))\n" +
            "    \n" +
            "    ## model fitting\n" +
            "    ## control parameters\n" +
            "    method <- control$method\n" +
            "    hessian <- control$hessian\n" +
            "    ocontrol <- control\n" +
            "    control$method <- control$hessian <- control$start <- NULL\n" +
            "    \n" +
            "    ## ML estimation\n" +
            "    fit <- optim(\n" +
            "      fn = llfun,\n" +
            "      gr = grad,\n" +
            "      par = start,\n" +
            "      method = method,\n" +
            "      #set lower bound\n" +
            "      #lower = c(rep(-exp(5),k),log(0.00001)),\n" +
            "      hessian = hessian,\n" +
            "      control = control\n" +
            "    )\n" +
            "    \n" +
            "    ## coefficients\n" +
            "    cf <- fit$par[1:k]\n" +
            "    if (dist == \"negbin\" ||\n" +
            "        dist == \"negbin-extended\")\n" +
            "      theta <- as.vector(exp(fit$par[k + 1]))\n" +
            "    names(cf) <- colnames(X)\n" +
            "    \n" +
            "    ## covariances\n" +
            "    library(MASS)\n" +
            "    vc <- -ginv(as.matrix(fit$hessian))\n" +
            "    #vc <- -solve(as.matrix(fit$hessian))\n" +
            "    if (dist == \"negbin\" || dist == \"negbin-extended\") {\n" +
            "      SE.logtheta <- as.vector(sqrt(diag(vc)[k + 1]))\n" +
            "      vc <- vc[-(k + 1),-(k + 1), drop = FALSE]\n" +
            "    } else {\n" +
            "      SE.logtheta <- NULL\n" +
            "    }\n" +
            "    colnames(vc) <- rownames(vc) <- colnames(X)\n" +
            "    \n" +
            "    ## fitted and residuals\n" +
            "    mu <- exp(X %*% cf + offset)[, 1]\n" +
            "    p0 <-\n" +
            "      if (dist == \"poisson\")\n" +
            "        ppois(0,\n" +
            "              lambda = mu,\n" +
            "              lower.tail = FALSE,\n" +
            "              log.p = TRUE)\n" +
            "    else\n" +
            "      pnbinom(\n" +
            "        truncPoint,\n" +
            "        size = theta,\n" +
            "        mu = mu,\n" +
            "        lower.tail = FALSE,\n" +
            "        log.p = TRUE\n" +
            "      )\n" +
            "    Yhat <- exp(log(mu) - p0)\n" +
            "    res <- sqrt(weights) * (Y - Yhat)\n" +
            "    \n" +
            "    ## effective observations\n" +
            "    nobs <- sum(weights > 0) ## = n - sum(weights == 0)\n" +
            "    \n" +
            "    rval <- list(\n" +
            "      coefficients = cf,\n" +
            "      residuals = res,\n" +
            "      fitted.values = Yhat,\n" +
            "      optim = fit,\n" +
            "      method = method,\n" +
            "      control = control,\n" +
            "      start = start,\n" +
            "      weights = if (identical(as.vector(weights), rep(1, n)))\n" +
            "        NULL\n" +
            "      else\n" +
            "        weights,\n" +
            "      offset = if (identical(offset, rep(0, n)))\n" +
            "        NULL\n" +
            "      else\n" +
            "        offset,\n" +
            "      n = nobs,\n" +
            "      df.null = nobs - 1 - (dist == \"negbin\" ||\n" +
            "                              dist == \"negbin-extended\"),\n" +
            "      df.residual = nobs - k - (dist == \"negbin\" ||\n" +
            "                                  dist == \"negbin-extended\"),\n" +
            "      terms = mt,\n" +
            "      theta = theta,\n" +
            "      SE.logtheta = SE.logtheta,\n" +
            "      loglik = fit$value,\n" +
            "      vcov = vc,\n" +
            "      dist = dist,\n" +
            "      converged = fit$convergence < 1,\n" +
            "      call = cl,\n" +
            "      formula = formula,\n" +
            "      levels = .getXlevels(mt, mf),\n" +
            "      contrasts = attr(X, \"contrasts\")\n" +
            "    )\n" +
            "    if (model)\n" +
            "      rval$model <- mf\n" +
            "    if (y)\n" +
            "      rval$y <- Y\n" +
            "    if (x)\n" +
            "      rval$x <- X\n" +
            "    \n" +
            "    class(rval) <- \"zerotrunc\"\n" +
            "    return(rval)\n" +
            "  }\n" +
            "\n" +
            "zerotrunc.control <-\n" +
            "  #function(method = \"L-BFGS-B\",\n" +
            "  function(method = \"BFGS\",\n" +
            "           maxit = 10000,\n" +
            "           start = NULL,\n" +
            "           ...) {\n" +
            "    rval <- list(method = method,\n" +
            "                 maxit = maxit,\n" +
            "                 start = start)\n" +
            "    rval <- c(rval, list(...))\n" +
            "    if (!is.null(rval$fnscale))\n" +
            "      warning(\"fnscale must not be modified\")\n" +
            "    rval$fnscale <- -1\n" +
            "    if (!is.null(rval$hessian))\n" +
            "      warning(\"hessian must not be modified\")\n" +
            "    rval$hessian <- TRUE\n" +
            "    if (is.null(rval$reltol))\n" +
            "      rval$reltol <- .Machine$double.eps ^ (1 / 1.6)\n" +
            "    rval\n" +
            "  }\n" +
            "\n" +
            "coef.zerotrunc <- function(object, ...) {\n" +
            "  object$coefficients\n" +
            "}\n" +
            "\n" +
            "vcov.zerotrunc <- function(object, ...) {\n" +
            "  object$vcov\n" +
            "}\n" +
            "\n" +
            "logLik.zerotrunc <- function(object, ...) {\n" +
            "  structure(\n" +
            "    object$loglik,\n" +
            "    df = object$n - object$df.residual,\n" +
            "    nobs = object$n,\n" +
            "    class = \"logLik\"\n" +
            "  )\n" +
            "}\n" +
            "\n" +
            "nobs.zerotrunc <- function(object, ...)\n" +
            "  object$n\n" +
            "\n" +
            "print.zerotrunc <-\n" +
            "  function(x, digits = max(3, getOption(\"digits\") - 3), ...)\n" +
            "  {\n" +
            "    if (x$dist == \"negbin-fixed\") {\n" +
            "      dist <- \"negbin\"\n" +
            "      fixed <- TRUE\n" +
            "    } else {\n" +
            "      dist <- x$dist\n" +
            "      fixed <- FALSE\n" +
            "    }\n" +
            "    \n" +
            "    cat(\"\\nCall:\", deparse(x$call, width.cutoff = floor(getOption(\"width\") * 0.85)), \"\", sep = \"\\n\")\n" +
            "    \n" +
            "    if (!x$converged) {\n" +
            "      cat(\"model did not converge\\n\")\n" +
            "    } else {\n" +
            "      cat(paste(\"Coefficients (truncated \", dist, \" with log link):\\n\", sep = \"\"))\n" +
            "      print.default(format(x$coefficients, digits = digits),\n" +
            "                    print.gap = 2,\n" +
            "                    quote = FALSE)\n" +
            "      cat(\"\\n\")\n" +
            "      if (dist == \"negbin\" ||\n" +
            "          dist == \"negbin-extended\")\n" +
            "        cat(paste(\n" +
            "          ifelse(fixed, \"Theta (fixed) =\", \"Theta =\"),\n" +
            "          round(x$theta, digits),\n" +
            "          \"\\n\\n\"\n" +
            "        ))\n" +
            "    }\n" +
            "    \n" +
            "    invisible(x)\n" +
            "  }\n" +
            "\n" +
            "summary.zerotrunc <- function(object, truncPoint = 0,  ...)\n" +
            "{\n" +
            "  ## deviance residuals\n" +
            "  object$residuals <-\n" +
            "    residuals(object, truncPoint = truncPoint, type = \"deviance\")\n" +
            "  \n" +
            "  ## compute z statistics\n" +
            "  cf <- object$coefficients\n" +
            "  se <- sqrt(abs(diag(object$vcov)))\n" +
            "  k <- length(cf)\n" +
            "  \n" +
            "  if (object$dist == \"negbin\" ||\n" +
            "      object$dist == \"negbin-extended\") {\n" +
            "    cf <- c(cf, \"Log(theta)\" = as.vector(log(object$theta)))\n" +
            "    se <- c(se, object$SE.logtheta)\n" +
            "  }\n" +
            "  zstat <- cf / se\n" +
            "  pval <- 2 * pnorm(-abs(zstat))\n" +
            "  cf <- cbind(cf, se, zstat, pval)\n" +
            "  colnames(cf) <-\n" +
            "    c(\"Estimate\", \"Std. Error\", \"z value\", \"Pr(>|z|)\")\n" +
            "  object$coefficients <- cf\n" +
            "  \n" +
            "  ## number of iterations\n" +
            "  object$iterations <- tail(na.omit(object$optim$count), 1)\n" +
            "  \n" +
            "  ## delete some slots\n" +
            "  object$fitted.values <-\n" +
            "    object$terms <- object$model <- object$y <-\n" +
            "    object$x <-\n" +
            "    object$levels <- object$contrasts <- object$start <- NULL\n" +
            "  \n" +
            "  ## return\n" +
            "  class(object) <- \"summary.zerotrunc\"\n" +
            "  object\n" +
            "}\n" +
            "\n" +
            "print.summary.zerotrunc <-\n" +
            "  function(x, digits = max(3, getOption(\"digits\") - 3), ...)\n" +
            "  {\n" +
            "    cat(\"\\nCall:\", deparse(x$call, width.cutoff = floor(getOption(\"width\") * 0.85)), \"\", sep = \"\\n\")\n" +
            "    \n" +
            "    if (!x$converged) {\n" +
            "      cat(\"model did not converge\\n\")\n" +
            "    } else {\n" +
            "      if (x$dist == \"negbin-fixed\") {\n" +
            "        dist <- \"negbin\"\n" +
            "        fixed <- TRUE\n" +
            "      } else {\n" +
            "        dist <- x$dist\n" +
            "        fixed <- FALSE\n" +
            "      }\n" +
            "      \n" +
            "      cat(\"Deviance residuals:\\n\")\n" +
            "      print(structure(\n" +
            "        quantile(x$residuals),\n" +
            "        names = c(\"Min\", \"1Q\", \"Median\", \"3Q\", \"Max\")\n" +
            "      ), digits = digits, ...)\n" +
            "      \n" +
            "      cat(paste(\"\\nCoefficients (truncated \", dist, \" with log link):\\n\", sep = \"\"))\n" +
            "      printCoefmat(x$coefficients, digits = digits, ...)\n" +
            "      \n" +
            "      if (dist == \"negbin\" ||\n" +
            "          dist == \"negbin-extended\")\n" +
            "        cat(paste(\n" +
            "          ifelse(fixed, \"\\nTheta (fixed) =\", \"\\nTheta =\"),\n" +
            "          round(x$theta, digits)\n" +
            "        ))\n" +
            "      cat(paste(\n" +
            "        \"\\nNumber of iterations in\",\n" +
            "        x$method,\n" +
            "        \"optimization:\",\n" +
            "        x$iterations,\n" +
            "        \"\\n\"\n" +
            "      ))\n" +
            "      cat(\n" +
            "        \"Log-likelihood:\",\n" +
            "        formatC(x$loglik, digits = digits),\n" +
            "        \"on\",\n" +
            "        x$n - x$df.residual,\n" +
            "        \"Df\\n\"\n" +
            "      )\n" +
            "    }\n" +
            "    \n" +
            "    invisible(x)\n" +
            "  }\n" +
            "\n" +
            "terms.zerotrunc <- function(x, ...) {\n" +
            "  x$terms\n" +
            "}\n" +
            "\n" +
            "model.frame.zerotrunc <- function(formula, ...) {\n" +
            "  if (!is.null(formula$model))\n" +
            "    return(formula$model)\n" +
            "  NextMethod()\n" +
            "}\n" +
            "\n" +
            "model.matrix.zerotrunc <- function(object, ...) {\n" +
            "  rval <- if (!is.null(object$x))\n" +
            "    object$x\n" +
            "  else\n" +
            "    model.matrix(object$terms, model.frame(object), contrasts = object$contrasts)\n" +
            "  return(rval)\n" +
            "}\n" +
            "\n" +
            "predict.zerotrunc <-\n" +
            "  function(object,\n" +
            "           newdata,\n" +
            "           truncPoint = 0,\n" +
            "           type = c(\"response\", \"prob\", \"count\", \"zero\"),\n" +
            "           na.action = na.pass,\n" +
            "           ...)\n" +
            "  {\n" +
            "    type <- match.arg(type)\n" +
            "    ## if no new data supplied\n" +
            "    if (missing(newdata)) {\n" +
            "      if (type != \"response\") {\n" +
            "        if (!is.null(object$x)) {\n" +
            "          X <- object$x\n" +
            "        } else if (!is.null(object$model)) {\n" +
            "          X <-\n" +
            "            model.matrix(object$terms, object$model, contrasts = object$contrasts)\n" +
            "        } else {\n" +
            "          stop(\"predicted probabilities cannot be computed with missing newdata\")\n" +
            "        }\n" +
            "        offset <-\n" +
            "          if (is.null(object$offset))\n" +
            "            rep(0, NROW(X))\n" +
            "        else\n" +
            "          object$offset\n" +
            "      } else {\n" +
            "        return(object$fitted.values)\n" +
            "      }\n" +
            "    } else {\n" +
            "      mf <-\n" +
            "        model.frame(\n" +
            "          delete.response(object$terms),\n" +
            "          newdata,\n" +
            "          na.action = na.action,\n" +
            "          xlev = object$levels\n" +
            "        )\n" +
            "      X <-\n" +
            "        model.matrix(delete.response(object$terms), mf, contrasts = object$contrasts)\n" +
            "      offset <- if (!is.null(off.num <-\n" +
            "                             attr(object$terms, \"offset\")))\n" +
            "        eval(attr(object$terms, \"variables\")[[off.num + 1]], newdata)\n" +
            "      else if (!is.null(object$offset))\n" +
            "        eval(object$call$offset, newdata)\n" +
            "      if (is.null(offset))\n" +
            "        offset <- rep(0, NROW(X))\n" +
            "    }\n" +
            "    \n" +
            "    mu <- exp(X %*% object$coefficients + offset)[, 1]\n" +
            "    ptrunc <-\n" +
            "      if (object$dist == \"poisson\")\n" +
            "        ppois(0,\n" +
            "              lambda = mu,\n" +
            "              lower.tail = FALSE,\n" +
            "              log.p = TRUE)\n" +
            "    else\n" +
            "      pnbinom(\n" +
            "        truncPoint,\n" +
            "        size = object$theta,\n" +
            "        mu = mu,\n" +
            "        lower.tail = FALSE,\n" +
            "        log.p = TRUE\n" +
            "      )\n" +
            "    \n" +
            "    if (type == \"response\")\n" +
            "      rval <- exp(log(mu) - ptrunc)\n" +
            "    if (type == \"count\")\n" +
            "      rval <- mu\n" +
            "    if (type == \"zero\")\n" +
            "      rval <- exp(ptrunc)\n" +
            "    \n" +
            "    ## predicted probabilities\n" +
            "    if (type == \"prob\") {\n" +
            "      y <-\n" +
            "        if (!is.null(object$y))\n" +
            "          object$y\n" +
            "      else\n" +
            "        model.response(model.frame(object))\n" +
            "      yUnique <- 1:max(y)\n" +
            "      nUnique <- length(yUnique)\n" +
            "      rval <- matrix(NA, nrow = length(mu), ncol = nUnique)\n" +
            "      dimnames(rval) <- list(rownames(X), yUnique)\n" +
            "      \n" +
            "      if (object$dist == \"poisson\") {\n" +
            "        for (i in 1:nUnique)\n" +
            "          rval[, i] <-\n" +
            "            exp(dpois(yUnique[i], lambda = mu, log = TRUE) - ptrunc)\n" +
            "      } else {\n" +
            "        for (i in 1:nUnique)\n" +
            "          rval[, i] <-\n" +
            "            exp(dnbinom(\n" +
            "              yUnique[i],\n" +
            "              mu = mu,\n" +
            "              size = object$theta,\n" +
            "              log = TRUE\n" +
            "            ) - ptrunc)\n" +
            "      }\n" +
            "    }\n" +
            "    \n" +
            "    rval\n" +
            "  }\n" +
            "\n" +
            "fitted.zerotrunc <- function(object, ...) {\n" +
            "  object$fitted.values\n" +
            "}\n" +
            "\n" +
            "\n" +
            "predprob.zerotrunc <- function(obj, truncPoint, ...) {\n" +
            "  predict(obj, truncPoint, type = \"prob\", ...)\n" +
            "}\n" +
            "\n" +
            "extractAIC.zerotrunc <-\n" +
            "  function(fit, scale = NULL, k = 2, ...) {\n" +
            "    c(attr(logLik(fit), \"df\"), AIC(fit, k = k))\n" +
            "  }\n" +
            "\n" +
            "estfun.zerotrunc <- function(x, truncPoint = 0, ...) {\n" +
            "  ## extract data\n" +
            "  Y <- if (is.null(x$y))\n" +
            "    model.response(model.frame(x))\n" +
            "  else\n" +
            "    x$y\n" +
            "  X <- model.matrix(x)\n" +
            "  beta <- coef(x)\n" +
            "  theta <- x$theta\n" +
            "  offset <- if (is.null(x$offset))\n" +
            "    0\n" +
            "  else\n" +
            "    x$offset\n" +
            "  wts <- weights(x)\n" +
            "  if (is.null(wts))\n" +
            "    wts <- 1\n" +
            "  \n" +
            "  ## count component: working residuals\n" +
            "  eta <- as.vector(X %*% beta + offset)\n" +
            "  mu <- exp(eta)\n" +
            "  \n" +
            "  wres <- as.numeric(Y > 0) * switch(\n" +
            "    x$dist,\n" +
            "    \"poisson\" = {\n" +
            "      (Y - mu) - exp(\n" +
            "        ppois(0, lambda = mu, log.p = TRUE) -\n" +
            "          ppois(\n" +
            "            0,\n" +
            "            lambda = mu,\n" +
            "            lower.tail = FALSE,\n" +
            "            log.p = TRUE\n" +
            "          ) + eta\n" +
            "      )\n" +
            "    },\n" +
            "    \"geometric\" = {\n" +
            "      (Y - mu * (Y + 1) / (mu + 1)) - exp(\n" +
            "        pnbinom(\n" +
            "          0,\n" +
            "          mu = mu,\n" +
            "          size = 1,\n" +
            "          log.p = TRUE\n" +
            "        ) -\n" +
            "          pnbinom(\n" +
            "            0,\n" +
            "            mu = mu,\n" +
            "            size = 1,\n" +
            "            lower.tail = FALSE,\n" +
            "            log.p = TRUE\n" +
            "          ) - log(mu + 1) + eta\n" +
            "      )\n" +
            "    },\n" +
            "    \"negbin\" = {\n" +
            "      (Y - mu * (Y + theta) / (mu + theta)) - exp(\n" +
            "        pnbinom(\n" +
            "          0,\n" +
            "          mu = mu,\n" +
            "          size = theta,\n" +
            "          log.p = TRUE\n" +
            "        ) -\n" +
            "          pnbinom(\n" +
            "            0,\n" +
            "            mu = mu,\n" +
            "            size = theta,\n" +
            "            lower.tail = FALSE,\n" +
            "            log.p = TRUE\n" +
            "          ) +\n" +
            "          log(theta) - log(mu + theta) + eta\n" +
            "      )\n" +
            "    },\n" +
            "    \"negbin-extended\" = {\n" +
            "      derivation4 <-\n" +
            "        sapply(seq(0, truncPoint), function(k) {\n" +
            "          (k - mu * (k + theta) / (mu + theta)) * dnbinom(k, mu = mu, size = theta)\n" +
            "        })\n" +
            "      derivation4 <-\n" +
            "        if (is.null(dim(derivation4))) {\n" +
            "          sum(derivation4)\n" +
            "        } else{\n" +
            "          apply(derivation4, 1, sum)\n" +
            "        }\n" +
            "      difflogtrunc4 <-\n" +
            "        derivation4 / pnbinom(truncPoint,\n" +
            "                              mu = mu,\n" +
            "                              size = theta,\n" +
            "                              lower.tail = FALSE)\n" +
            "      ((Y - mu * (Y + theta) / (mu + theta)) - difflogtrunc4)\n" +
            "    }\n" +
            "  )\n" +
            "  \n" +
            "  ## compute gradient from data\n" +
            "  rval <- cbind(wres * wts * X)\n" +
            "  colnames(rval) <- names(beta)\n" +
            "  rownames(rval) <- rownames(X)\n" +
            "  return(rval)\n" +
            "}\n" +
            "\n" +
            "getSummary.zerotrunc <- function(obj, alpha = 0.05, ...) {\n" +
            "  ## extract summary object\n" +
            "  s <- summary(obj)\n" +
            "  \n" +
            "  ## coefficient matrix and confidence interval\n" +
            "  ## compute confidence interval manually to include Log(theta)\n" +
            "  cf <- cbind(\n" +
            "    s$coefficients,\n" +
            "    s$coefficients[, 1] + qnorm(alpha / 2) * s$coefficients[, 2],\n" +
            "    s$coefficients[, 1] + qnorm(1 - alpha / 2) * s$coefficients[, 2]\n" +
            "  )\n" +
            "  colnames(cf) <- c(\"est\", \"se\", \"stat\", \"p\", \"lwr\", \"upr\")\n" +
            "  \n" +
            "  ## further summary statistics\n" +
            "  sstat <- c(\n" +
            "    \"theta\" = s$theta,\n" +
            "    \"N\" = nobs(obj),\n" +
            "    \"logLik\" = as.vector(logLik(obj)),\n" +
            "    \"AIC\" = AIC(obj),\n" +
            "    \"BIC\" = BIC(obj)\n" +
            "  )\n" +
            "  \n" +
            "  ## return everything\n" +
            "  return(\n" +
            "    list(\n" +
            "      coef = cf,\n" +
            "      sumstat = sstat,\n" +
            "      contrasts = obj$contrasts,\n" +
            "      xlevels = obj$levels,\n" +
            "      call = obj$call\n" +
            "    )\n" +
            "  )\n" +
            "}\n" +
            "\n" +
            "summarySimple.zerotrunc <- function(object, ...)\n" +
            "{\n" +
            "  ## pearson residuals\n" +
            "  #object$residuals <- residuals(object, type = \"pearson\")\n" +
            "  \n" +
            "  ## compute z statistics\n" +
            "  cf <- object$coefficients\n" +
            "  se <- sqrt(diag(object$vcov))\n" +
            "  k <- length(cf)\n" +
            "  \n" +
            "  if (object$dist == \"negbin\") {\n" +
            "    cf <- c(cf, \"Log(theta)\" = as.vector(log(object$theta)))\n" +
            "    se <- c(se, object$SE.logtheta)\n" +
            "  }\n" +
            "  zstat <- cf / se\n" +
            "  pval <- 2 * pnorm(-abs(zstat))\n" +
            "  #cf <- cbind(cf, se, zstat, pval)\n" +
            "  len = length(cf)\n" +
            "  txt <- \"  Variable\\tEstimate\\tStd. Error\\tz value\\tPr(>|z|)\"\n" +
            "  for (i in 1:len) {\n" +
            "    txt1 <-\n" +
            "      paste(paste(\"  \", names(cf)[i], sep = \"\"), cf[i], se[i], zstat[i], pval[i], sep =\n" +
            "              \"\\t\")\n" +
            "    txt <- paste(txt, txt1, sep = \"\\n\")\n" +
            "  }\n" +
            "  txt1 <- paste(\"  Theta =\", object$theta)\n" +
            "  txt <- paste(txt, txt1, sep = \"\\n\")\n" +
            "  txt1 <- paste(\"  Log-likelihood: \", object$loglik)\n" +
            "  txt <- paste(txt, txt1, sep = \"\\n\")\n" +
            "  txt1 <- paste(\"  AIC: \", AIC(object))\n" +
            "  txt <- paste(txt, txt1, sep = \"\\n\")\n" +
            "  \n" +
            "  ## number of iterations\n" +
            "  object$iterations <- tail(na.omit(object$optim$count), 1)\n" +
            "  txt1 <-\n" +
            "    paste(\"  Number of iterations in BFGS optimization: \",\n" +
            "          object$iterations)\n" +
            "  txt <- paste(txt, txt1, sep = \"\\n\")\n" +
            "  \n" +
            "  ## delete some slots\n" +
            "  object$fitted.values <-\n" +
            "    object$terms <- object$model <- object$y <-\n" +
            "    object$x <-\n" +
            "    object$levels <- object$contrasts <- object$start <- NULL\n" +
            "  \n" +
            "  \n" +
            "  ## return\n" +
            "  txt\n" +
            "}\n" +
            "\n" +
            "\n" +
            "# Function to compute residuals for zero-truncated negative binomial regression\n" +
            "residuals.zrnbFull <- function(znbr, dfull, truncPoint = 0, type = c(\"deviance\", \"pearson\", \"response\",\"rqr\",\"exact\")) {\n" +
            "  # Extracting relevant columns from the dataframe\n" +
            "  X2 <- dfull[, names(znbr$coefficients)[2:length(znbr$coefficients)]]\n" +
            "  X1 <- rep(1, dim(X2)[1])\n" +
            "  X <- data.frame(X1, X2)\n" +
            "  \n" +
            "  y <- dfull[, 1]\n" +
            "  wts <- 1\n" +
            "  \n" +
            "  # Computing mu\n" +
            "  X <- data.matrix(X)\n" +
            "  cf <- matrix(znbr$coefficients, nrow = length(znbr$coefficients), ncol = 1)\n" +
            "  mu <- exp(X %*% cf)\n" +
            "  theta <- znbr$theta\n" +
            "  \n" +
            "  # Computing p0\n" +
            "  p0 <- pnbinom(truncPoint, size = theta, mu = mu, lower.tail = FALSE, log.p = TRUE)\n" +
            "  \n" +
            "  # Computing yhat and residuals\n" +
            "  yhat <- exp(log(mu) - p0)\n" +
            "  res <- (y - yhat)\n" +
            "  \n" +
            "  # Switch case for different types of residuals\n" +
            "  switch(\n" +
            "    type,\n" +
            "    \n" +
            "    \"response\" = {\n" +
            "      return(res)\n" +
            "    },\n" +
            "  \n" +
            "  \"exact\" = {\n" +
            "        # 注意：在 residuals.zrnbFull 中，y, mu, theta 已经在函数顶部计算好了\n" +
            "        # 直接使用即可，不需要 predict(object)\n" +
            "        \n" +
            "        # 计算在常规负二项下 P(Y >= y)\n" +
            "        # 注意: pnbinom(..., lower.tail=FALSE) 算的是 P(Y > x)，所以 P(Y >= y) 是 pnbinom(y - 1)\n" +
            "        p_num <- pnbinom(y - 1, size = theta, mu = mu, lower.tail = FALSE)\n" +
            "        \n" +
            "        # 计算截断分母 P(Y > truncPoint)\n" +
            "        p_den <- pnbinom(truncPoint, size = theta, mu = mu, lower.tail = FALSE)\n" +
            "        \n" +
            "        # 截断分布下的精确 P 值\n" +
            "        exact_p <- p_num / p_den\n" +
            "        \n" +
            "        # 极限值保护 (防止计算下溢导致 Z score 变成 Inf)\n" +
            "        # 1e-16 对应 Z-score 大约是 8.2，足以为致病基因提供极高的显著性\n" +
            "        exact_p <- pmin(pmax(exact_p, 1e-16), 1.0)\n" +
            "        \n" +
            "        # 将精确 P 值反向映射为标准正态分布的 Z-score (单侧)\n" +
            "        exact_z <- qnorm(exact_p, lower.tail = FALSE)\n" +
            "        \n" +
            "        return(exact_z)\n" +
            "      },\n" +
            "      \n" +
            "    \"pearson\" = {\n" +
            "      p0 <- mu / yhat\n" +
            "      vv <- (mu + (1 + 1 / theta - 1 / p0) * mu ^ 2) / p0\n" +
            "      return(res / sqrt(vv))\n" +
            "    },\n" +
            "    \n" +
            "    \"deviance\" = {\n" +
            "      # Function to compute mu2y\n" +
            "      mu2y <- function(mu) {\n" +
            "        derivation3 <- sapply(seq(0, truncPoint), function(i) {\n" +
            "          (i - mu) * dnbinom(i, mu = mu, size = theta)\n" +
            "        })\n" +
            "        derivation3 <- if (is.null(dim(derivation3))) {\n" +
            "          sum(derivation3)\n" +
            "        } else{\n" +
            "          apply(derivation3, 1, sum)\n" +
            "        }\n" +
            "        difflogtrunc3 <- derivation3 / ifelse(mu > 0,\n" +
            "                                              pnbinom(truncPoint, size = theta, mu = mu, lower.tail = FALSE),\n" +
            "                                              1)\n" +
            "        mu - difflogtrunc3\n" +
            "      }\n" +
            "      # Function to compute y2mu\n" +
            "# Function to compute y2mu safely\n" +
            "      y2mu <- function(y) {\n" +
            "        yunique <- sort(unique(y))\n" +
            "        munique <- sapply(yunique, function(z) {\n" +
            "          f <- function(mu) z - mu2y(mu)\n" +
            "          f0 <- tryCatch(f(0), error=function(e) NA)\n" +
            "          fz <- tryCatch(f(z), error=function(e) NA)\n" +
            "          if (is.na(f0) || is.na(fz)) return(z)\n" +
            "          \n" +
            "          if (f0 * fz < 0) {\n" +
            "             # 安全地求解，如果报错则默认返回 z\n" +
            "             tryCatch(uniroot(f, interval = c(0, z))$root, error = function(e) z)\n" +
            "          } else {\n" +
            "             # 当 f(z) 因极高突变导致精度下溢为 0 时，z 本身即为最佳饱和均值\n" +
            "             return(z)\n" +
            "          }\n" +
            "        })\n" +
            "        munique[factor(y, levels = yunique)]\n" +
            "      }\n" +
            "      # Function to compute log likelihood\n" +
            "      ll <- function(mu) {\n" +
            "        dnbinom(y, size = theta, mu = mu, log = TRUE) -\n" +
            "          pnbinom(truncPoint, size = theta, mu = mu, lower.tail = FALSE, log.p = TRUE)\n" +
            "      }\n" +
            "      # Return deviance residuals\n" +
            "      return(sqrt(wts) * sign(y - yhat) * sqrt(2 * abs(ll(y2mu(y)) - ll(mu))))\n" +
            "    },\n" +
            "    \"rqr\" = {\n" +
            "      if (exists(\"dfull\")) { y <- dfull[, 1] } else { y <- object$y }\n" +
            "      # 如果是 zrnbFull，mu 和 theta 已经在外部算好；如果是 zerotrunc，需重新获取\n" +
            "      if (!exists(\"mu\")) mu <- predict(object, type = \"count\", truncPoint = truncPoint)\n" +
            "      if (!exists(\"theta\")) theta <- object$theta\n" +
            "      n <- length(y)\n" +
            "      \n" +
            "      p0 <- pnbinom(truncPoint, size = theta, mu = mu)\n" +
            "      \n" +
            "      cdf_trunc <- function(y_val) {\n" +
            "        G_y <- pnbinom(y_val, size = theta, mu = mu)\n" +
            "        cdf <- (G_y - p0) / (1 - p0)\n" +
            "        cdf[y_val <= truncPoint] <- 0\n" +
            "        return(cdf)\n" +
            "      }\n" +
            "      \n" +
            "      pmf_trunc <- function(y_val) {\n" +
            "        g_y <- dnbinom(y_val, size = theta, mu = mu)\n" +
            "        pmf <- g_y / (1 - p0)\n" +
            "        pmf[y_val <= truncPoint] <- 0\n" +
            "        return(pmf)\n" +
            "      }\n" +
            "      \n" +
            "      # 引入随机抖动平滑离散分布\n" +
            "      u <- runif(n, 0, 1)\n" +
            "      F_y_minus1 <- cdf_trunc(y - 1)\n" +
            "      p_y <- pmf_trunc(y)\n" +
            "      \n" +
            "      F_star <- F_y_minus1 + u * p_y\n" +
            "      \n" +
            "      # 极限值保护：使用 1e-16 允许 Z-score 达到 8.2 (满足极度显著的致病基因)\n" +
            "      epsilon <- 1e-16\n" +
            "      F_star <- pmin(pmax(F_star, epsilon), 1 - epsilon)\n" +
            "      \n" +
            "      rqr <- qnorm(F_star)\n" +
            "      \n" +
            "      return(rqr)\n" +
            "    }\n" +
            "  )\n" +
            "}\n" +
            "\n" +
            "\n" +
            "residuals.zerotrunc <- function(object,\n" +
            "           truncPoint = 0,\n" +
            "           type = c(\"deviance\", \"pearson\", \"response\",\"rqr\",\"exact\"),\n" +
            "           ...) {\n" +
            "    type <- match.arg(type)\n" +
            "    res <- object$residuals\n" +
            "    wts <- object$weights\n" +
            "    if (is.null(wts))\n" +
            "      wts <- 1\n" +
            "    \n" +
            "    switch(\n" +
            "      type,\n" +
            "      \n" +
            "      \"response\" = {\n" +
            "        return(res)\n" +
            "      },\n" +
            "      \n" +
            "   \"exact\" = {\n" +
            "        # 注意：在 residuals.zrnbFull 中，y, mu, theta 已经在函数顶部计算好了\n" +
            "        # 直接使用即可，不需要 predict(object)\n" +
            "        \n" +
            "        # 计算在常规负二项下 P(Y >= y)\n" +
            "        # 注意: pnbinom(..., lower.tail=FALSE) 算的是 P(Y > x)，所以 P(Y >= y) 是 pnbinom(y - 1)\n" +
            "        p_num <- pnbinom(y - 1, size = theta, mu = mu, lower.tail = FALSE)\n" +
            "        \n" +
            "        # 计算截断分母 P(Y > truncPoint)\n" +
            "        p_den <- pnbinom(truncPoint, size = theta, mu = mu, lower.tail = FALSE)\n" +
            "        \n" +
            "        # 截断分布下的精确 P 值\n" +
            "        exact_p <- p_num / p_den\n" +
            "        \n" +
            "        # 极限值保护 (防止计算下溢导致 Z score 变成 Inf)\n" +
            "        # 1e-16 对应 Z-score 大约是 8.2，足以为致病基因提供极高的显著性\n" +
            "        exact_p <- pmin(pmax(exact_p, 1e-16), 1.0)\n" +
            "        \n" +
            "        # 将精确 P 值反向映射为标准正态分布的 Z-score (单侧)\n" +
            "        exact_z <- qnorm(exact_p, lower.tail = FALSE)\n" +
            "        \n" +
            "        return(exact_z)\n" +
            "      },\n" +
            "      \n" +
            "      \"pearson\" = {\n" +
            "        mu <- predict(object, truncPoint = truncPoint, type = \"count\")\n" +
            "        p0 <- mu / object$fitted.values\n" +
            "        theta1 <- 1 / object$theta\n" +
            "        vv <-\n" +
            "          (mu + (1 + 1 / object$theta - 1 / p0) * mu ^ 2) / p0\n" +
            "        return(res / sqrt(vv))\n" +
            "      },\n" +
            "      \n" +
            "      \"deviance\" = {\n" +
            "        yhat <- object$fitted.values\n" +
            "        y <- yhat + object$residuals / sqrt(wts)\n" +
            "        \n" +
            "        mu <-\n" +
            "          predict(object, type = \"count\", truncPoint = truncPoint)\n" +
            "        theta <- object$theta\n" +
            "        \n" +
            "        if (object$dist == \"poisson\") {\n" +
            "          mu2y <-\n" +
            "            function(mu)\n" +
            "              mu / ifelse(mu > 0, ppois(0, lambda = mu, lower.tail = FALSE), 1)\n" +
            "          y2mu <- function(y) {\n" +
            "            yunique <- sort(unique(y))\n" +
            "            munique <- sapply(yunique,\n" +
            "                              function(z)\n" +
            "                                uniroot(function(mu)\n" +
            "                                  z - mu2y(mu), interval = c(0, z))$root)\n" +
            "            munique[factor(y, levels = yunique)]\n" +
            "          }\n" +
            "          \n" +
            "          ll <- function(mu) {\n" +
            "            dpois(y, lambda = mu, log = TRUE) -\n" +
            "              ppois(0,\n" +
            "                    lambda = mu,\n" +
            "                    lower.tail = FALSE,\n" +
            "                    log.p = TRUE)\n" +
            "          }\n" +
            "        } else {\n" +
            "          mu2y <- function(mu) {\n" +
            "            derivation3 <-\n" +
            "              sapply(seq(0, truncPoint), function(i) {\n" +
            "                (i - mu) * dnbinom(i, mu = mu, size = theta)\n" +
            "              })\n" +
            "            \n" +
            "            derivation3 <- if (is.null(dim(derivation3))) {\n" +
            "              sum(derivation3)\n" +
            "            } else{\n" +
            "              apply(derivation3, 1, sum)\n" +
            "            }\n" +
            "            \n" +
            "            difflogtrunc3 <-\n" +
            "              derivation3 / ifelse(mu > 0,\n" +
            "                                   pnbinom(\n" +
            "                                     truncPoint,\n" +
            "                                     size = theta,\n" +
            "                                     mu = mu,\n" +
            "                                     lower.tail = FALSE\n" +
            "                                   ),\n" +
            "                                   1)\n" +
            "            mu - difflogtrunc3\n" +
            "          }\n" +
            "        y2mu <- function(y) {\n" +
            "            yunique <- sort(unique(y))\n" +
            "            munique <- sapply(yunique, function(z) {\n" +
            "              f <- function(mu) z - mu2y(mu)\n" +
            "              f0 <- tryCatch(f(0), error=function(e) NA)\n" +
            "              fz <- tryCatch(f(z), error=function(e) NA)\n" +
            "              if (is.na(f0) || is.na(fz)) return(z)\n" +
            "              \n" +
            "              if (f0 * fz < 0) {\n" +
            "                 tryCatch(uniroot(f, interval = c(0, z))$root, error = function(e) z)\n" +
            "              } else {\n" +
            "                 return(z)\n" +
            "              }\n" +
            "            })\n" +
            "            munique[factor(y, levels = yunique)]\n" +
            "          }\n" +
            "          ll <- function(mu) {\n" +
            "            dnbinom(y,\n" +
            "                    size = theta,\n" +
            "                    mu = mu,\n" +
            "                    log = TRUE) -  pnbinom(\n" +
            "                      truncPoint,\n" +
            "                      size = theta,\n" +
            "                      mu = mu,\n" +
            "                      lower.tail = FALSE,\n" +
            "                      log.p = TRUE\n" +
            "                    )\n" +
            "          }\n" +
            "        }\n" +
            "        \n" +
            "        return(sqrt(wts) * sign(y - yhat) * sqrt(2 * abs(ll(y2mu(\n" +
            "          y\n" +
            "        )) - ll(mu))))\n" +
            "      },\n" +
            "      \n" +
            "      \"rqr\" = {\n" +
            "      if (exists(\"dfull\")) { y <- dfull[, 1] } else { y <- object$y }\n" +
            "      # 如果是 zrnbFull，mu 和 theta 已经在外部算好；如果是 zerotrunc，需重新获取\n" +
            "      if (!exists(\"mu\")) mu <- predict(object, type = \"count\", truncPoint = truncPoint)\n" +
            "      if (!exists(\"theta\")) theta <- object$theta\n" +
            "      n <- length(y)\n" +
            "      \n" +
            "      p0 <- pnbinom(truncPoint, size = theta, mu = mu)\n" +
            "      \n" +
            "      cdf_trunc <- function(y_val) {\n" +
            "        G_y <- pnbinom(y_val, size = theta, mu = mu)\n" +
            "        cdf <- (G_y - p0) / (1 - p0)\n" +
            "        cdf[y_val <= truncPoint] <- 0\n" +
            "        return(cdf)\n" +
            "      }\n" +
            "      \n" +
            "      pmf_trunc <- function(y_val) {\n" +
            "        g_y <- dnbinom(y_val, size = theta, mu = mu)\n" +
            "        pmf <- g_y / (1 - p0)\n" +
            "        pmf[y_val <= truncPoint] <- 0\n" +
            "        return(pmf)\n" +
            "      }\n" +
            "      \n" +
            "      # 引入随机抖动平滑离散分布\n" +
            "      u <- runif(n, 0, 1)\n" +
            "      F_y_minus1 <- cdf_trunc(y - 1)\n" +
            "      p_y <- pmf_trunc(y)\n" +
            "      \n" +
            "      F_star <- F_y_minus1 + u * p_y\n" +
            "      \n" +
            "      # 极限值保护：使用 1e-16 允许 Z-score 达到 8.2 (满足极度显著的致病基因)\n" +
            "      epsilon <- 1e-16\n" +
            "      F_star <- pmin(pmax(F_star, epsilon), 1 - epsilon)\n" +
            "      \n" +
            "      rqr <- qnorm(F_star)\n" +
            "      \n" +
            "      return(rqr)\n" +
            "    }\n" +
            "    )\n" +
            "  }\n" +
            "\n" +
            "\n" +
            "residuals.possionFull <-\n" +
            "  function(possion, dfull, truncPoint = 0) {\n" +
            "    X <- dfull[, 1:dim(dfull)[2]]\n" +
            "    X[, 1] <- 1\n" +
            "    \n" +
            "    y <- dfull[, 1]\n" +
            "    \n" +
            "    wts <- 1\n" +
            "    \n" +
            "    X <- data.matrix(X)\n" +
            "    cf <-\n" +
            "      matrix(possion$coefficients,\n" +
            "             nrow = length(possion$coefficients),\n" +
            "             ncol = 1)\n" +
            "    mu <- exp(X %*% cf)\n" +
            "    \n" +
            "    p0 <-\n" +
            "      ppois(\n" +
            "        truncPoint,\n" +
            "        lambda = mu,\n" +
            "        lower.tail = FALSE,\n" +
            "        log.p = TRUE\n" +
            "      )\n" +
            "    \n" +
            "    yhat <- exp(log(mu) - p0)\n" +
            "    res <- (y - yhat)\n" +
            "    \n" +
            "    mu2y <-\n" +
            "      function(mu)\n" +
            "        mu / ifelse(mu > 0, ppois(truncPoint, lambda = mu, lower.tail = FALSE), 1)\n" +
            "y2mu <- function(y) {\n" +
            "      yunique <- sort(unique(y))\n" +
            "      munique <- sapply(yunique, function(z) {\n" +
            "          f <- function(mu) z - mu2y(mu)\n" +
            "          f0 <- tryCatch(f(0), error=function(e) NA)\n" +
            "          fz <- tryCatch(f(z), error=function(e) NA)\n" +
            "          if (is.na(f0) || is.na(fz)) return(z)\n" +
            "          \n" +
            "          if (f0 * fz < 0) {\n" +
            "             tryCatch(uniroot(f, interval = c(0, z))$root, error = function(e) z)\n" +
            "          } else {\n" +
            "             return(z)\n" +
            "          }\n" +
            "      })\n" +
            "      munique[factor(y, levels = yunique)]\n" +
            "    }\n" +
            "    ll <- function(mu) {\n" +
            "      dpois(y, lambda = mu, log = TRUE) -\n" +
            "        ppois(\n" +
            "          truncPoint,\n" +
            "          lambda = mu,\n" +
            "          lower.tail = FALSE,\n" +
            "          log.p = TRUE\n" +
            "        )\n" +
            "    }\n" +
            "    \n" +
            "    return(sqrt(wts) * sign(y - yhat) * sqrt(2 * abs(ll(y2mu(\n" +
            "      y\n" +
            "    )) - ll(mu))))\n" +
            "  }\n";
}
