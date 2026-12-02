## -----------------------------------------------------------------------------
# remotes::install_github("davidbolin/rspde", ref = "devel")
# remotes::install_github("davidbolin/metricgraph", ref = "devel")
library(rSPDE)
#pkgload::load_all("/home/rierasl/Desktop/MetricGraph")
library(grateful)

library(ggplot2)
library(reshape2)
library(plotly)


## -----------------------------------------------------------------------------
# Function to build a tadpole graph and create a mesh
gets.graph.tadpole <- function(flip_edge = FALSE){
  if(flip_edge) {
    edge1 <- rbind(c(0,0),c(1,0))[c(2,1),]
    } else {
    edge1 <- rbind(c(0,0),c(1,0))}
  theta <- seq(from=-pi,to=pi,length.out = 10000)
  edge2 <- cbind(1+1/pi+cos(theta)/pi,sin(theta)/pi)
  edges <- list(edge1, edge2)
  graph <- metric_graph$new(edges = edges, verbose = 0)
  graph$set_manual_edge_lengths(edge_lengths = c(1,2))
  #graph$build_mesh(h = h)
  return(graph)
}


## -----------------------------------------------------------------------------
# Eigenfunctions for the tadpole graph
tadpole.eig <- function(k,graph){
  x1 <- c(0,graph$get_edge_lengths()[1]*graph$mesh$PtE[graph$mesh$PtE[,1]==1,2]) 
  x2 <- c(0,graph$get_edge_lengths()[2]*graph$mesh$PtE[graph$mesh$PtE[,1]==2,2]) 
  
  if(k==0){ 
    f.e1 <- rep(1,length(x1)) 
    f.e2 <- rep(1,length(x2)) 
    f1 = c(f.e1[1],f.e2[1],f.e1[-1], f.e2[-1]) 
    f = list(phi=f1/sqrt(3)) 
    
  } else {
    f.e1 <- -2*sin(pi*k*1/2)*cos(pi*k*x1/2) 
    f.e2 <- sin(pi*k*x2/2)                  
    
    f1 = c(f.e1[1],f.e2[1],f.e1[-1], f.e2[-1]) 
    
    if((k %% 2)==1){ 
      f = list(phi=f1/sqrt(3)) 
    } else { 
      f.e1 <- (-1)^{k/2}*cos(pi*k*x1/2)
      f.e2 <- cos(pi*k*x2/2)
      f2 = c(f.e1[1],f.e2[1],f.e1[-1],f.e2[-1]) 
      f <- list(phi=f1,psi=f2/sqrt(3/2))
    }
  }
  
  return(f)
}


# Function to compute the true covariance matrix
gets_true_cov_mat <- function(graph, kappa, tau, alpha, n.overkill){
  Sigma.kl <- matrix(0,nrow = dim(graph$mesh$V)[1],ncol = dim(graph$mesh$V)[1])
  for(i in 0:n.overkill){
    phi <- tadpole.eig(i,graph)$phi
    Sigma.kl <- Sigma.kl + (1/(kappa^2 + (i*pi/2)^2)^(alpha))*phi%*%t(phi)
    if(i>0 && (i %% 2)==0){ 
      psi <- tadpole.eig(i,graph)$psi
      Sigma.kl <- Sigma.kl + (1/(kappa^2 + (i*pi/2)^2)^(alpha))*psi%*%t(psi)
    }
    
  }
  Sigma.kl <- Sigma.kl/tau^2
  return(Sigma.kl)
}


## -----------------------------------------------------------------------------
Qalpha1 <- function(theta, graph, BC = 1, build = TRUE) {
  
  kappa <- theta[2]
  tau <- theta[1]
  i_ <- j_ <- x_ <- rep(0, dim(graph$V)[1]*4) # it has length 4*nV
  count <- 0
  for(i in 1:graph$nE){ # loop over edges
    l_e <- graph$edge_lengths[i]
    c1 <- exp(-kappa*l_e)
    c2 <- c1^2
    one_m_c2 = 1-c2
    c_1 = 0.5 + c2/one_m_c2
    c_2 = -c1/one_m_c2
    
    if (graph$E[i, 1] != graph$E[i, 2]) { # This is for non-circular edges and codes I(overline(e) != underline(e))
      
      i_[count + 1] <- graph$E[i, 1]
      j_[count + 1] <- graph$E[i, 1]
      x_[count + 1] <- c_1
      
      i_[count + 2] <- graph$E[i, 2]
      j_[count + 2] <- graph$E[i, 2]
      x_[count + 2] <- c_1
      
      
      i_[count + 3] <- graph$E[i, 1]
      j_[count + 3] <- graph$E[i, 2]
      x_[count + 3] <- c_2
      
      i_[count + 4] <- graph$E[i, 2]
      j_[count + 4] <- graph$E[i, 1]
      x_[count + 4] <- c_2
      count <- count + 4
    }else{ # This is for circular edges and codes I(overline(e) = underline(e))
      i_[count + 1] <- graph$E[i, 1]
      j_[count + 1] <- graph$E[i, 1]
      x_[count + 1] <- tanh(0.5 * kappa * l_e)
      count <- count + 1
    }

  }
  if(BC == 1){
    #does this work for circle?
    i.table <- table(i_[1:count])
    index = as.integer(names(which(i.table < 3)))
    i_ <- c(i_[1:count], index)
    j_ <- c(j_[1:count], index)
    x_ <- c(x_[1:count], rep(0.5, length(index))) # here is where we add the 0.5 for degree one vertices
    count <- count + length(index)
    # print(i_)
    # print(j_)
  }else if(BC==2){
    
    dV <- graph$get_vertices()$degree
    index <- 1:length(dV)
    i_ <- c(i_[1:count], index)
    j_ <- c(j_[1:count], index)
    x_ <- c(x_[1:count], -0.5*dV + 1)
    count <- count + length(index)
    
  }
  if(build){
    Q <- Matrix::sparseMatrix(i = i_[1:count],
                              j = j_[1:count],
                              x = (2 * kappa * tau^2) * x_[1:count], # This is the 2kappa*tau^2 factor
                              dims = c(graph$nV, graph$nV))
    
    
    return(Q)
  } else {
    return(list(i = i_[1:count],
                j = j_[1:count],
                x = (2 * kappa * tau^2) * x_[1:count],
                dims = c(graph$nV, graph$nV)))
  }
}


## -----------------------------------------------------------------------------
# Typically, factor = 4, constant = 3
gives.indices <- function(graph, factor, constant){
  # Here, after doing graph$observation_to_vertex() 
  # graph$PtV is just from 1 to graph$nV in some order
  if(is.null(graph$PtV)){
    stop("graph$PtV is NULL, please run graph$observation_to_vertex() first")
  }
  verticesInSomeOrderWeAreRestricted <- graph$PtV
  index.obs1 <- sapply(verticesInSomeOrderWeAreRestricted, 
                       function(i) which(i == graph$E[,1])[1]) 
  # The above just identifies the first index (that is why [1]) in graph$E[,1]
  # where vertex v_i with index graph$PtV[i] appears, it may have NA's
  # as not all vertices are the start of some edge
  index.obs1 <- (index.obs1 - 1) * factor + 1
  #index.obs4 <- NULL
  na_obs1 <- is.na(index.obs1)
  if(any(na_obs1)){
    idx_na <- which(na_obs1)
    PtV_NA <- verticesInSomeOrderWeAreRestricted[idx_na]
    index.obs4 <- sapply(PtV_NA, 
                         function(i) which(i == graph$E[,2])[1])
    index.obs1[na_obs1] <- (index.obs4 - 1 ) * factor + constant                                                                      
  }
  return(index.obs1)
}

indicesForOrderedVertices <- function(graph, alpha){
  if(is.null(graph$PtV)){
    stop("graph$PtV is NULL, please run graph$observation_to_vertex() first")
  }
  # If alpha is not integer, then stop
  if(alpha %% 1 != 0){
    stop("alpha is not an integer, only works for integer alpha")
  }
  initialIndices <- gives.indices(graph, factor = 4, constant = 3)
  adjustedIndices <- (initialIndices - 1) * alpha/2 + 1
  return(adjustedIndices)
}

conditioning <- function(graph, alpha = 1){
  i_  =  rep(0, 2 * graph$nE)
  j_  =  rep(0, 2 * graph$nE)
  x_  =  rep(0, 2 * graph$nE)

  count_constraint <- 0
  count <- 0
  for (v in 1:graph$nV) {
    edges_leaving_v  <- which(graph$E[, 1] %in% v) 
    edges_entering_v  <- which(graph$E[, 2] %in% v)
    n_leaving_edges <- length(edges_leaving_v)
    n_entering_edges <- length(edges_entering_v)
    n_e <- n_leaving_edges + n_entering_edges
    if (n_e > 1) { # the alternative is n_e = 1, which means v is a degree one vertex and so no conditioning is needed 
      if (n_entering_edges == 0) {
        edges <- cbind(edges_leaving_v, 1)
      } else if(n_leaving_edges == 0){
        edges <- cbind(edges_entering_v, 2)
      }else{
        edges <- rbind(cbind(edges_leaving_v, 1),
                       cbind(edges_entering_v, 2))
      }
      for (i in 2:n_e) {
        i_[count + 1:2] <- count_constraint + 1
        j_[count + 1:2] <- c(2 * (edges[i-1,1] - 1) + edges[i-1, 2],
                             2 * (edges[i,1]   - 1) + edges[i,   2])
        x_[count + 1:2] <- c(1,-1)
        count <- count + 2
        count_constraint <- count_constraint + 1
      }
    }
  }
  K <- Matrix::sparseMatrix(i = i_[1:count],
                            j = j_[1:count],
                            x = x_[1:count],
                            dims = c(count_constraint, 2*graph$nE))
                         
  CB <- MetricGraph:::c_basis2(K)
  return(CB)
}


## -----------------------------------------------------------------------------

    # r00 <- r00 + 1e-8*max(r00)*diag(nrow(r00))
    # r00_reg <- r00/min(diag(r00))
    # r00_inverse <- solve(r00_reg, diag(ca)) * min(diag(r00))
    # 
    
computesListOfMatricesQTildeUnconstraint <- function(p,
                                                     kappa, 
                                                     alpha, 
                                                     edgeLengths){
  ca <- ceiling(alpha)
  # initialize Qtilde_i, a list containing block diagonal matrices with blocks Qtilde_{i,e} for each i
  Qtilde_i <- list() 
  for(i in seq_along(p)){
    
    # compute r_(0,0)
    r00 <- matern.p.joint(
      s = 0, 
      t = 0, 
      kappa = kappa, 
      p = p[i], 
      alpha = alpha)
    
    # compute r_(0,0)^(-1)
    r00_inverse <- solve(r00, Diagonal(ca))
    
    # define zero block 
    zero_block <- matrix(0, ca, ca)
    
    # build correction term
    correction_term <- rbind(
      cbind(r00_inverse, zero_block),
      cbind(zero_block, r00_inverse))
    
    # initialize Qtilde_i[[i]], a list containing Qtilde_{i,e} for each edge e
    Qtilde_i[[i]] <- list()
    for(e in seq_along(edgeLengths)){
      
      # compute Q_{i,e}
      Q_e <- matern.p.precision(
        loc = c(0, edgeLengths[e]),
        kappa = kappa, 
        p = p[i],
        equally_spaced = FALSE, 
        alpha = alpha)$Q
      
      # store Qtilde_{i,e}
      Qtilde_i[[i]][[e]] <- Q_e - 0.5 * correction_term
    }
    # build block diagonal matrix Qtilde_i[[i]]
    Qtilde_i[[i]] <- bdiag(Qtilde_i[[i]])
  }
  return(Qtilde_i)
}


## -----------------------------------------------------------------------------
# This is the correct version, it is corrected the constants
gets_cov_mat_rat_approx_alpha_1_to_2 <- function(
    graph, 
    kappa, 
    tau, 
    alpha, 
    m, 
    type_rational_approx = "chebfun",
    type_interp = "spline",
    build_cov){
  
  if(alpha == 2){
    Q_unconstraint <- MetricGraph:::Qalpha2(theta = c(tau, kappa),
                                         graph = graph,
                                         BC = 3000,
                                         build = TRUE)
    graph$buildC(alpha = alpha, edge_constraint = TRUE) # should always be TRUE
    COND <- graph$CoB
    # Tc <- COND$T[-c(1:length(COND$S)), ]
    keep <- setdiff(seq_len(nrow(COND$T)), seq_along(COND$S))
    Tc <- COND$T[keep, , drop = FALSE]

    Q_U <-  Tc %*% Q_unconstraint %*% t(Tc)

    index.obs_i <- gives.indices(graph = graph, factor = 4, constant = 3)
    A <- t(Tc)[index.obs_i, ] 
    if(build_cov){
    Sigma <- A %*% solve(Q_U, t(A))
    return(Sigma)
    }
    return(list(A = A, Q = Q_U))
  }

  # get rational approximation coefficients
  coeff <- rSPDE:::interp_rational_coefficients(
    order = m, 
    type_rational_approx = type_rational_approx, 
    type_interp = type_interp, 
    alpha = alpha)
  
  r <- coeff$r
  p <- coeff$p
  k <- coeff$k
  
  # compute parameters
  fa <- floor(alpha)
  ca <- ceiling(alpha)
  
  nu <- alpha - 1/2
  sigma <- sqrt(gamma(nu) / (tau^2 * kappa^(2*nu) * (4*pi)^(1/2) * gamma(nu + 1/2)))
  c_alpha <- gamma(alpha)/gamma(alpha - 0.5)
  c_1 <- gamma(fa)/gamma(fa - 0.5)
  
  # get edge lengths
  edgeLengths <- graph$edge_lengths

  Qtilde_i <- computesListOfMatricesQTildeUnconstraint(p = p,
                                                       kappa = kappa,
                                                       alpha = alpha,
                                                       edgeLengths = edgeLengths)
  # --------------------------------------------------
  # CASE i = 0
  # --------------------------------------------------
  
  # When I use MetricGraph:::Qalpha1, I am assuming that tau and sigma are related by tau^2 = gamma(nu) / (sigma^2 * kappa^(2*nu) * (4*pi)^(1/2) * gamma(nu + 1/2)) where nu = 1/2
  
  inv_factor_0 <- 1/(k*c_alpha/c_1)
  NU <- fa - 0.5
  TAU <- sqrt(gamma(NU) / (sigma^2 * kappa^(2*NU) * (4*pi)^(1/2) * gamma(NU + 1/2)))
    
  Qtilde_0_star_UU <- MetricGraph:::Qalpha1(
    theta = c(TAU, kappa), 
    graph = graph, 
    BC = 3000, 
    build = TRUE) * inv_factor_0
  
  A_0 <- graph$.__enclos_env__$private$A()

  # --------------------------------------------------
  # CASE i = 1,...,m
  # --------------------------------------------------
  
  # build conditioning matrix
  graph$buildC(alpha = 2, edge_constraint = TRUE) # should always be TRUE
  COND_i <- graph$CoB
  # Tc <- COND_i$T[-c(1:length(COND_i$S)), ]
  keep <- setdiff(seq_len(nrow(COND_i$T)), seq_along(COND_i$S))
  Tc <- COND_i$T[keep, , drop = FALSE]
  
  inv_factor_i <- 1/(r*sigma^2)

  Qtilde_i_star_UU <- purrr::map2(
    Qtilde_i, 
    inv_factor_i, 
    function(Q, x) Tc %*% Q %*% t(Tc) * x)

  index.obs_i <- gives.indices(graph = graph, factor = 4, constant = 3)
  
  # Compare the above to 
  # A <- buildMatrixAWhichMapsUToUv(graph, 2)
  # index.obs_i <- which(A == 1, arr.ind = TRUE)[, "col"]
  
  A_i <- t(Tc)[index.obs_i, ] 
  
  # Build matrix A and Q_UU
  A <- cbind(A_0, do.call(cbind, rep(list(A_i), m)))
  Q_UU <- bdiag(Qtilde_0_star_UU, bdiag(Qtilde_i_star_UU))
  if(build_cov){
  # Return Sigma
  Sigma <- A %*% solve(Q_UU, t(A)) 
  return(Sigma)
  }
  return(list(A = A, Q = Q_UU))
}


## -----------------------------------------------------------------------------
gets_cov_mat_rat_approx_alpha_0_to_1 <- function(
    graph, 
    kappa, 
    tau, 
    alpha, 
    m, 
    type_rational_approx = "chebfun",
    type_interp = "spline",
    build_cov){
  
  if(alpha == 1){
    Q_U <- MetricGraph:::Qalpha1(
      theta = c(tau, kappa),
      graph = graph,
      BC = 3000,
      build = TRUE)
    A <- graph$.__enclos_env__$private$A()
    
    if(build_cov){
    Sigma <- A %*% solve(Q_U, t(A))
    #I <- Matrix::Diagonal(graph$nV)  
    #Sigma <- solve(Q_U, I)
    return(Sigma)
    }
    return(list(A = A, Q = Q_U))
  }

  coeff <- rSPDE:::interp_rational_coefficients(
    order = m, 
    type_rational_approx = type_rational_approx, 
    type_interp = type_interp, 
    alpha = alpha)
  
  r <- coeff$r
  p <- coeff$p
  k <- coeff$k
  
  nu <- alpha - 1/2
  sigma <- sqrt(gamma(nu) / (tau^2 * kappa^(2*nu) * (4*pi)^(1/2) * gamma(nu + 1/2)))
  
  fa <- floor(alpha)
  ca <- ceiling(alpha)
  
  c_alpha <- gamma(alpha)/gamma(alpha - 0.5)
  
  # --------------------------------------------------
  # CASE i = 0
  # --------------------------------------------------
  
  inv_factor_0 <- 1/(k*c_alpha*sqrt(4*pi)*sigma^2/kappa)
  I <- Matrix::Diagonal(graph$nV)     
  Qtilde_0_star_UU <- I * inv_factor_0
  
  # --------------------------------------------------
  # CASE i = 1,...,m
  # --------------------------------------------------
  
  inv_factor_i <- 1/(r*c_alpha*sqrt(pi)/sqrt(1 - p))
    
  NU <- ca - 0.5
  
  Qtilde_i_star_UU <- list()
  for(i in 1:m){
    
    KAPPA <- kappa*sqrt(1 - p[i])
    TAU <- sqrt(gamma(NU) / (sigma^2 * KAPPA^(2*NU) * (4*pi)^(1/2) * gamma(NU + 1/2)))
    
    Qtilde_i_star_UU[[i]] <- MetricGraph:::Qalpha1(
      theta = c(TAU, KAPPA), 
      graph = graph, 
      BC = 3000, 
      build = TRUE) * inv_factor_i[i]
  
  }
  
  A_0 <- graph$.__enclos_env__$private$A()
  # Build matrix A and Q_UU
  A <- do.call(cbind, rep(list(A_0), m+1))
  Q_UU <- bdiag(Qtilde_0_star_UU, bdiag(Qtilde_i_star_UU))
  # Return Sigma
  
  if(build_cov){
  Sigma <- A %*% solve(Q_UU, t(A))

  # Q_UU <- c(list(Qtilde_0_star_UU), Qtilde_i_star_UU)
  # 
  # Sigma <- Reduce(`+`, lapply(Q_UU, function(Qi) solve(Qi, I)))
  return(Sigma)
  }
  return(list(A = A, Q = Q_UU))
}


## -----------------------------------------------------------------------------
# This is the correct version, it is corrected the constants
getsCovarianceMatrixForRationalApproximationForAlphaBetweenTwoAndThree <- function(
    graph,
    kappa,
    tau, 
    alpha,
    m, 
    type_rational_approx = "chebfun",
    type_interp = "spline",
    build_cov){
  
  nu <- alpha - 1/2
  sigma <- sqrt(gamma(nu) / (tau^2 * kappa^(2*nu) * (4*pi)^(1/2) * gamma(nu + 1/2)))
  
  edgeLengths <- graph$edge_lengths
  if(alpha == 3){
    Qtilde <- computesListOfMatricesQTildeUnconstraint(
    p = 0,
    kappa = kappa,
    alpha = alpha,
    edgeLengths = edgeLengths)[[1]]
    
    K <- buildKirchooffConditioningMatrixCaseAlphaEqualThree(graph)
    CoB <- MetricGraph:::c_basis2(K)
    CoB$T <- t(CoB$T)
    # Tc <- CoB$T[-c(1:length(CoB$S)), ]
    keep <- setdiff(seq_len(nrow(CoB$T)), seq_along(CoB$S))
    Tc <- CoB$T[keep, , drop = FALSE]
    Q <- 1/sigma^2 * Tc %*% Qtilde %*% t(Tc) 
    indices <- indicesForOrderedVertices(graph, alpha = alpha)
    A <- t(Tc)[indices, ]
    if(build_cov) return(A %*% solve(Q, t(A)))
    return(list(A = A, Q = Q))
  }
  
  # get rational approximation coefficients
  coeff <- rSPDE:::interp_rational_coefficients(
    order = m, 
    type_rational_approx = type_rational_approx, 
    type_interp = type_interp, 
    alpha = alpha)
  
  r <- coeff$r
  p <- coeff$p
  k <- coeff$k
  
  # compute parameters
  fa <- floor(alpha)
  ca <- ceiling(alpha)
  
  c_alpha <- gamma(alpha)/gamma(alpha - 0.5)
  c_1 <- gamma(fa)/gamma(fa - 0.5)
  
  # --------------------------------------------------
  # CASE i = 0
  # --------------------------------------------------
  
  Qtilde_0 <- computesListOfMatricesQTildeUnconstraint(
    p = 0,
    kappa = kappa,
    alpha = fa,
    edgeLengths = edgeLengths)[[1]]

  graph$buildC(alpha = 2, edge_constraint = TRUE) # should always be TRUE
  CoB <- graph$CoB
  # Tc <- CoB$T[-c(1:length(CoB$S)), ]
  keep <- setdiff(seq_len(nrow(CoB$T)), seq_along(CoB$S))
  Tc <- CoB$T[keep, , drop = FALSE]

  inv_factor_0 <- 1/(k*c_alpha*sigma^2/c_1)

  indices <- indicesForOrderedVertices(graph, alpha = fa)
  A_0 <- t(Tc)[indices, ]
  Qtilde_0_star_UU <- Tc %*% Qtilde_0 %*% t(Tc) * inv_factor_0

  # --------------------------------------------------
  # CASE i = 1,...,m
  # --------------------------------------------------
  
  Qtilde_i <- computesListOfMatricesQTildeUnconstraint(
    p = p, 
    kappa = kappa,  
    alpha = alpha,  
    edgeLengths = edgeLengths)
  
  # build conditioning matrix
  K <- buildKirchooffConditioningMatrixCaseAlphaEqualThree(graph)
  CoB <- MetricGraph:::c_basis2(K)
  CoB$T <- t(CoB$T)
  # Tc <- CoB$T[-c(1:length(CoB$S)), ]
  keep <- setdiff(seq_len(nrow(CoB$T)), seq_along(CoB$S))
  Tc <- CoB$T[keep, , drop = FALSE]
  inv_factor_i <- 1/(r*sigma^2)

  Qtilde_i_star_UU <- purrr::map2(
    Qtilde_i, 
    inv_factor_i, 
    function(Q, x) Tc %*% Q %*% t(Tc) * x)

  indices <- indicesForOrderedVertices(graph, alpha = ca)
  A_i <- t(Tc)[indices, ]
  
  A <- cbind(A_0, do.call(cbind, rep(list(A_i), m)))
  
  Q <- bdiag(Qtilde_0_star_UU, bdiag(Qtilde_i_star_UU))
  if(build_cov) return(A %*% solve(Q, t(A)))
  return(list(A = A, Q = Q))
}


## -----------------------------------------------------------------------------
# This is the correct version, it is corrected the constants
getsCovarianceMatrixForRationalApproximationForAlphaBetweenOneAndTwo <- function(
    graph,
    kappa,
    tau, 
    alpha,
    m, 
    type_rational_approx = "chebfun",
    type_interp = "spline",
    build_cov){
  
  if(alpha == 2){
    Qtilde <- MetricGraph:::Qalpha2(
      theta = c(tau, kappa),
      graph = graph,
      BC = 3000,
      build = TRUE)
    graph$buildC(alpha = alpha, 
                 edge_constraint = TRUE) # should always be TRUE
    CoB <- graph$CoB
    # Tc <- CoB$T[-seq_along(CoB$S), ]
    keep <- setdiff(seq_len(nrow(CoB$T)), seq_along(CoB$S))
    Tc <- CoB$T[keep, , drop = FALSE]
    Q <-  Tc %*% Qtilde %*% t(Tc)
    indices <- indicesForOrderedVertices(graph, alpha)
    A <- t(Tc)[indices, ] 
    if(build_cov) return(A %*% solve(Q, t(A)))
    return(list(A = A, Q = Q))
  }

  # get rational approximation coefficients
  coeff <- rSPDE:::interp_rational_coefficients(
    order = m, 
    type_rational_approx = type_rational_approx, 
    type_interp = type_interp, 
    alpha = alpha)
  
  r <- coeff$r
  p <- coeff$p
  k <- coeff$k
  
  # compute parameters
  fa <- floor(alpha)
  ca <- ceiling(alpha)
  
  nu <- alpha - 1/2
  sigma <- sqrt(gamma(nu) / (tau^2 * kappa^(2*nu) * (4*pi)^(1/2) * gamma(nu + 1/2)))
  c_alpha <- gamma(alpha)/gamma(alpha - 0.5)
  c_1 <- gamma(fa)/gamma(fa - 0.5)
  
  edgeLengths <- graph$edge_lengths
  # --------------------------------------------------
  # CASE i = 0
  # --------------------------------------------------
  
  Qtilde_0 <- computesListOfMatricesQTildeUnconstraint(
    p = 0,
    kappa = kappa,
    alpha = fa,
    edgeLengths = edgeLengths)[[1]]

  K <- buildKirchooffConditioningMatrixCaseAlphaEqualOne(graph)
  CoB <- MetricGraph:::c_basis2(K)
  CoB$T <- t(CoB$T)
  # Tc <- CoB$T[-c(1:length(CoB$S)), ]
  keep <- setdiff(seq_len(nrow(CoB$T)), seq_along(CoB$S))
  Tc <- CoB$T[keep, , drop = FALSE]

  inv_factor_0 <- 1/(k*c_alpha*sigma^2/c_1)

  indices <- indicesForOrderedVertices(graph, alpha = fa)
  A_0 <- t(Tc)[indices, ]
  Qtilde_0_star_UU <- Tc %*% Qtilde_0 %*% t(Tc) * inv_factor_0

  # --------------------------------------------------
  # CASE i = 1,...,m
  # --------------------------------------------------
  
  Qtilde_i <- computesListOfMatricesQTildeUnconstraint(
    p = p, 
    kappa = kappa,  
    alpha = alpha,  
    edgeLengths = edgeLengths)
  
  # build conditioning matrix
  graph$buildC(alpha = 2, edge_constraint = TRUE) # should always be TRUE
  CoB <- graph$CoB
  # Tc <- CoB$T[-c(1:length(CoB$S)), ]
  keep <- setdiff(seq_len(nrow(CoB$T)), seq_along(CoB$S))
  Tc <- CoB$T[keep, , drop = FALSE]
  
  inv_factor_i <- 1/(r*sigma^2)

  Qtilde_i_star_UU <- purrr::map2(
    Qtilde_i, 
    inv_factor_i, 
    function(Q, x) Tc %*% Q %*% t(Tc) * x)

  indices <- indicesForOrderedVertices(graph, alpha = ca)

  
  A_i <- t(Tc)[indices, ] 
  A <- cbind(A_0, do.call(cbind, rep(list(A_i), m)))
  
  Q <- bdiag(Qtilde_0_star_UU, bdiag(Qtilde_i_star_UU))
  if(build_cov){
  # Return Sigma
  Sigma <- A %*% solve(Q, t(A)) 
  return(Sigma)
  }
  return(list(A = A, Q = Q))
}


## -----------------------------------------------------------------------------
getsCovarianceMatrixForRationalApproximationForAlphaBetweenZeroAndOne <- function(
    graph, 
    kappa, 
    tau, 
    alpha, 
    m, 
    type_rational_approx = "chebfun",
    type_interp = "spline",
    build_cov){
  
  if(alpha == 1){
    Q <- MetricGraph:::Qalpha1(
      theta = c(tau, kappa),
      graph = graph,
      BC = 3000,
      build = TRUE)
    A <- graph$.__enclos_env__$private$A()
    
    if(build_cov){
    Sigma <- A %*% solve(Q, t(A))
    return(Sigma)
    }
    return(list(A = A, Q = Q))
  }

  coeff <- rSPDE:::interp_rational_coefficients(
    order = m, 
    type_rational_approx = type_rational_approx, 
    type_interp = type_interp, 
    alpha = alpha)
  
  r <- coeff$r
  p <- coeff$p
  k <- coeff$k
  
  nu <- alpha - 1/2
  sigma <- sqrt(gamma(nu) / (tau^2 * kappa^(2*nu) * (4*pi)^(1/2) * gamma(nu + 1/2)))
  
  fa <- floor(alpha)
  ca <- ceiling(alpha)
  
  c_alpha <- gamma(alpha)/gamma(alpha - 0.5)
  
  # --------------------------------------------------
  # CASE i = 0
  # --------------------------------------------------
  
  inv_factor_0 <- 1/(k*c_alpha*sqrt(4*pi)*sigma^2/kappa)
  I <- Matrix::Diagonal(graph$nV)     
  Qtilde_0_star_UU <- I * inv_factor_0
  A_0 <- graph$.__enclos_env__$private$A()
  
  # --------------------------------------------------
  # CASE i = 1,...,m
  # --------------------------------------------------
  
  edgeLengths <- graph$edge_lengths
  Qtilde_i <- computesListOfMatricesQTildeUnconstraint(
    p = p, 
    kappa = kappa,  
    alpha = alpha,  
    edgeLengths = edgeLengths)
  
  K <- buildKirchooffConditioningMatrixCaseAlphaEqualOne(graph)
  CoB <- MetricGraph:::c_basis2(K)
  CoB$T <- t(CoB$T)
  # Tc <- CoB$T[-c(1:length(CoB$S)), ]
  keep <- setdiff(seq_len(nrow(CoB$T)), seq_along(CoB$S))
  Tc <- CoB$T[keep, , drop = FALSE]
  
  inv_factor_i <- 1/(r*sigma^2)

  Qtilde_i_star_UU <- purrr::map2(
  Qtilde_i, 
  inv_factor_i, 
  function(Q, x) Tc %*% Q %*% t(Tc) * x)

  indices <- indicesForOrderedVertices(graph, alpha = ca)
  A_i <- t(Tc)[indices, ] 
  A <- cbind(A_0, do.call(cbind, rep(list(A_i), m)))
  
  Q_UU <- bdiag(Qtilde_0_star_UU, bdiag(Qtilde_i_star_UU))
  if(build_cov){
  Sigma <- A %*% solve(Q_UU, t(A))
  return(Sigma)
  }
  return(list(A = A, Q = Q_UU))
}


## -----------------------------------------------------------------------------
# Direct physical boundaryless edge precision for alpha = 3.
# State order: (u(0), u'(0), u''(0), u(l), u'(l), u''(l)).
# Includes tau/kappa scaling and the stationary half-endpoint subtraction.
# No graph constraints or additional endpoint boundary conditions are applied.
Q00_alpha3 <- function(l, kappa, tau) {
  check_positive_scalar <- function(value, name) {
    if (!is.numeric(value) || is.complex(value) || length(value) != 1L ||
        !is.finite(value) || value <= 0) {
      stop(name, " must be a finite positive numeric scalar", call. = FALSE)
    }
  }
  check_positive_scalar(l, "l")
  check_positive_scalar(kappa, "kappa")
  check_positive_scalar(tau, "tau")
  z <- kappa * l
  if (!is.finite(z) || z <= 0) {
    stop("kappa * l must be finite and strictly positive", call. = FALSE)
  }

  # Each vector is a polynomial in z (constant coefficient first).
  # Its list name is the exponential rate: multiply by exp(-rate*z).
  # The common factor 64 has been cancelled from all numerators and den.
  polynomials <- list(
    den = list(`0` = 1,
      `2` = c(-3, 0, -12, 8, -4),
      `4` = c(3, 0, 12, 8, 4),
      `6` = -1),
    A11 = list(`0` = 3,
      `2` = c(-3, 8, -20, 24, -4),
      `4` = c(-3, -8, -20, -24, -4),
      `6` = 3),
    A12 = list(`2` = c(0, 0, 16, -16, 16),
      `4` = c(0, 0, -16, -16, -16)),
    A13 = list(`0` = 1,
      `2` = c(-1, -8, 4, -8, 4),
      `4` = c(-1, 8, 4, 8, 4),
      `6` = 1),
    A22 = list(`0` = 8,
      `2` = c(-8, 32, -64),
      `4` = c(-8, -32, -64),
      `6` = 8),
    A23 = list(`2` = c(0, 0, 48, -48, 16),
      `4` = c(0, 0, -48, -48, -16)),
    A33 = list(`0` = 3,
      `2` = c(-3, -24, 12, -8, -4),
      `4` = c(-3, 24, 12, 8, -4),
      `6` = 3),
    C11 = list(`1` = c(-6, -4, -4),
      `3` = c(12, 0, 48, 0, -8),
      `5` = c(-6, 4, -4)),
    C12 = list(`1` = c(0, 0, -8),
      `3` = c(0, 0, 0, 32),
      `5` = c(0, 0, 8)),
    C13 = list(`1` = c(-2, 4, -4),
      `3` = c(4, 0, 0, 0, 8),
      `5` = c(-2, -4, -4)),
    C22 = list(`1` = c(16, 16, -16),
      `3` = c(-32, 0, -96),
      `5` = c(16, -16, -16)),
    C23 = list(`1` = c(0, 16, -8),
      `3` = c(0, -32, 0, -32),
      `5` = c(0, 16, 8)),
    C33 = list(`1` = c(-6, 12, -4),
      `3` = c(12, 0, -16, 0, -8),
      `5` = c(-6, -12, -4))
  )

  if (z <= 2) {
    # For a numerator N with leading order z^offset, evaluate
    # exp(3*z) * N(z) / z^offset as a polynomial in z^2.
    # All retained coefficients have the same sign. Analytic removal
    # of the vanishing terms prevents subtracting nearly equal values.
    scaled_series <- function(polynomial, offset) {
      orders <- offset + 2 * (0:23)
      numerator <- numeric(length(orders))
      rates <- as.numeric(names(polynomial))
      for (term in seq_along(polynomial)) {
        coefficients <- polynomial[[term]]
        for (position in which(coefficients != 0)) {
          degree <- position - 1L
          falling <- rep(1, length(orders))
          if (degree > 0L) {
            for (j in 0:(degree - 1L)) falling <- falling * (orders - j)
          }
          numerator <- numerator + coefficients[position] * falling *
            (3 - rates[term])^(orders - degree)
        }
      }
      coefficients <- numerator / factorial(orders)
      value <- 0
      for (j in rev(seq_along(coefficients))) value <- value * z^2 + coefficients[j]
      value
    }
    denominator <- scaled_series(polynomials$den, offset = 9L)
    if (!is.finite(denominator) || denominator <= 0) {
      stop("Could not evaluate the scaled alpha-three denominator", call. = FALSE)
    }
  } else {
    # Evaluate N(z) / (exp(-exponential*z) * z^power).
    # Logarithmic term evaluation avoids overflow of z^4 and premature
    # underflow of exponentially small couplings before physical scaling.
    scaled_expression <- function(polynomial, exponential = 0, power = 0) {
      values <- numeric(0)
      rates <- as.numeric(names(polynomial))
      for (term in seq_along(polynomial)) {
        coefficients <- polynomial[[term]]
        positions <- which(coefficients != 0)
        degrees <- positions - 1L
        values <- c(values, sign(coefficients[positions]) * exp(
          log(abs(coefficients[positions])) + (degrees - power) * log(z) -
            (rates[term] - exponential) * z
        ))
      }
      sum(values)
    }
    denominator <- scaled_expression(polynomials$den)
    if (!is.finite(denominator) || denominator <= 0) {
      stop("Could not evaluate the alpha-three denominator", call. = FALSE)
    }
  }

  A <- C <- matrix(0, 3L, 3L)
  for (i in 1:3) {
    for (j in i:3) {
      derivative_order <- i + j - 2L
      a_polynomial <- polynomials[[paste0("A", i, j)]]
      c_polynomial <- polynomials[[paste0("C", i, j)]]
      if (z <= 2) {
        offset <- 4L + derivative_order
        a <- scaled_series(a_polynomial, offset) / denominator
        c <- scaled_series(c_polynomial, offset) / denominator
        # kappa^(5-order) * z^(order-5) = l^(order-5).
        a_log_scale <- c_log_scale <-
          2 * log(tau) + (derivative_order - 5L) * log(l)
      } else {
        # Only A12 and A23 lack a nondecaying term as z -> infinity.
        a_exponential <- if (i != j && j == i + 1L) 2 else 0
        a_power <- if (a_exponential == 2) 4 else 0
        a <- scaled_expression(a_polynomial, a_exponential, a_power) / denominator
        c <- scaled_expression(c_polynomial, exponential = 1, power = 2) / denominator
        physical_scale <- 2 * log(tau) + (5L - derivative_order) * log(kappa)
        a_log_scale <- physical_scale - a_exponential * z + a_power * log(z)
        c_log_scale <- physical_scale - z + 2 * log(z)
      }
      # Scaling in logarithms also handles very different derivative units.
      A[i, j] <- A[j, i] <- sign(a) * exp(log(abs(a)) + a_log_scale)
      C[i, j] <- C[j, i] <- sign(c) * exp(log(abs(c)) + c_log_scale)
    }
  }
  reflection <- c(1, -1, 1)
  cross <- sweep(C, 2L, reflection, "*")
  Q <- rbind(cbind(A, cross),
             cbind(t(cross), A * outer(reflection, reflection)))
  if (any(!is.finite(Q)) || any(diag(Q) <= 0)) {
    stop("The supplied parameters produce an unrepresentable precision matrix",
         call. = FALSE)
  }
  return(Q)
}


## -----------------------------------------------------------------------------
getsRawPrecisionMatricesForAlphaBetweenZeroAndOne <- function(
    graph,
    kappa,
    tau,
    alpha,
    m,
    type_rational_approx = "chebfun",
    type_interp = "spline") {

  if (!is.numeric(alpha) || is.complex(alpha) || length(alpha) != 1L ||
      !is.finite(alpha) || alpha <= 0.5 || alpha >= 1) {
    stop("alpha must be strictly between 0.5 and 1")
  }

  coeff <- rSPDE:::interp_rational_coefficients(
    order = m, type_rational_approx = type_rational_approx,
    type_interp = type_interp, alpha = alpha)
  nu <- alpha - 1/2
  sigma2 <- gamma(nu) /
    (tau^2 * kappa^(2*nu) * sqrt(4*pi) * gamma(nu + 1/2))
  c_alpha <- gamma(alpha) / gamma(alpha - 1/2)

  Qraw_0 <- Matrix::Diagonal(graph$nV) /
    (coeff$k * c_alpha * sqrt(4*pi) * sigma2 / kappa)
  Qtilde_i <- computesListOfMatricesQTildeUnconstraint(
    p = coeff$p, kappa = kappa, alpha = alpha,
    edgeLengths = graph$edge_lengths)
  Qraw_i <- lapply(seq_along(Qtilde_i), function(i) {
    Qtilde_i[[i]] / (coeff$r[i] * sigma2)
  })

  Qraw <- c(list(Qraw_0), Qraw_i)
  names(Qraw) <- paste0("Q", seq_along(Qraw) - 1L)
  return(Qraw)
}


## -----------------------------------------------------------------------------
getsRawPrecisionMatricesForAlphaBetweenOneAndTwo <- function(
    graph,
    kappa,
    tau,
    alpha,
    m,
    type_rational_approx = "chebfun",
    type_interp = "spline") {

  if (!is.numeric(alpha) || is.complex(alpha) || length(alpha) != 1L ||
      !is.finite(alpha) || alpha <= 1 || alpha >= 2) {
    stop("alpha must be strictly between 1 and 2")
  }

  coeff <- rSPDE:::interp_rational_coefficients(
    order = m, type_rational_approx = type_rational_approx,
    type_interp = type_interp, alpha = alpha)
  nu <- alpha - 1/2
  sigma2 <- gamma(nu) /
    (tau^2 * kappa^(2*nu) * sqrt(4*pi) * gamma(nu + 1/2))
  c_alpha <- gamma(alpha) / gamma(alpha - 1/2)
  c_1 <- gamma(1) / gamma(1/2)

  Qtilde_0 <- computesListOfMatricesQTildeUnconstraint(
    p = 0, kappa = kappa, alpha = 1,
    edgeLengths = graph$edge_lengths)[[1]]
  Qraw_0 <- Qtilde_0 / (coeff$k * c_alpha * sigma2 / c_1)
  Qtilde_i <- computesListOfMatricesQTildeUnconstraint(
    p = coeff$p, kappa = kappa, alpha = alpha,
    edgeLengths = graph$edge_lengths)
  Qraw_i <- lapply(seq_along(Qtilde_i), function(i) {
    Qtilde_i[[i]] / (coeff$r[i] * sigma2)
  })

  Qraw <- c(list(Qraw_0), Qraw_i)
  names(Qraw) <- paste0("Q", seq_along(Qraw) - 1L)
  return(Qraw)
}


## -----------------------------------------------------------------------------
getsRawPrecisionMatricesForAlphaBetweenTwoAndThree <- function(
    graph,
    kappa,
    tau,
    alpha,
    m,
    type_rational_approx = "chebfun",
    type_interp = "spline") {

  if (!is.numeric(alpha) || is.complex(alpha) || length(alpha) != 1L ||
      !is.finite(alpha) || alpha <= 2 || alpha >= 3) {
    stop("alpha must be strictly between 2 and 3")
  }

  coeff <- rSPDE:::interp_rational_coefficients(
    order = m, type_rational_approx = type_rational_approx,
    type_interp = type_interp, alpha = alpha)
  nu <- alpha - 1/2
  sigma2 <- gamma(nu) /
    (tau^2 * kappa^(2*nu) * sqrt(4*pi) * gamma(nu + 1/2))
  c_alpha <- gamma(alpha) / gamma(alpha - 1/2)
  c_2 <- gamma(2) / gamma(3/2)

  Qtilde_0 <- computesListOfMatricesQTildeUnconstraint(
    p = 0, kappa = kappa, alpha = 2,
    edgeLengths = graph$edge_lengths)[[1]]
  Qraw_0 <- Qtilde_0 / (coeff$k * c_alpha * sigma2 / c_2)
  Qtilde_i <- computesListOfMatricesQTildeUnconstraint(
    p = coeff$p, kappa = kappa, alpha = alpha,
    edgeLengths = graph$edge_lengths)
  Qraw_i <- lapply(seq_along(Qtilde_i), function(i) {
    Qtilde_i[[i]] / (coeff$r[i] * sigma2)
  })

  Qraw <- c(list(Qraw_0), Qraw_i)
  names(Qraw) <- paste0("Q", seq_along(Qraw) - 1L)
  return(Qraw)
}


## -----------------------------------------------------------------------------
getsCovarianceMatrixForRationalApproximationForAlphaBetweenZeroAndOneUpdated <- function(
    graph,
    kappa,
    tau,
    alpha,
    m,
    type_rational_approx = "chebfun",
    type_interp = "spline",
    build_cov) {

  # The exact alpha-one path already avoids constructing constraint bases.
  if (alpha == 1) {
    Q <- MetricGraph:::Qalpha1(
      theta = c(tau, kappa), graph = graph, BC = 3000, build = TRUE)
    A <- graph$.__enclos_env__$private$A()
    if (build_cov) return(A %*% solve(Q, t(A)))
    return(list(A = A, Q = Q))
  }

  if (is.null(graph$constraints)) graph$build_constraints()
  setup <- graph$constraints$alpha1
  Tc <- setup$Tc
  A_i <- setup$A

  coeff <- rSPDE:::interp_rational_coefficients(
    order = m, type_rational_approx = type_rational_approx,
    type_interp = type_interp, alpha = alpha)
  nu <- alpha - 1/2
  sigma2 <- gamma(nu) /
    (tau^2 * kappa^(2*nu) * sqrt(4*pi) * gamma(nu + 1/2))
  c_alpha <- gamma(alpha) / gamma(alpha - 1/2)

  # The zeroth component is white noise on the graph vertices, so it
  # retains its vertex precision and observation map rather than an edge basis.
  Q_0 <- Matrix::Diagonal(graph$nV) /
    (coeff$k * c_alpha * sqrt(4*pi) * sigma2 / kappa)
  A_0 <- graph$.__enclos_env__$private$A()

  Qtilde_i <- computesListOfMatricesQTildeUnconstraint(
    p = coeff$p, kappa = kappa, alpha = alpha,
    edgeLengths = graph$edge_lengths)
  Q_i <- lapply(seq_along(Qtilde_i), function(i) {
    Tc %*% Qtilde_i[[i]] %*% t(Tc) / (coeff$r[i] * sigma2)
  })
  A <- cbind(A_0, do.call(cbind, rep(list(A_i), length(Q_i))))
  Q <- Matrix::bdiag(c(list(Q_0), Q_i))

  if (build_cov) return(A %*% solve(Q, t(A)))
  return(list(A = A, Q = Q))
}


## -----------------------------------------------------------------------------
getsCovarianceMatrixForRationalApproximationForAlphaBetweenOneAndTwoUpdated <- function(
    graph,
    kappa,
    tau,
    alpha,
    m,
    type_rational_approx = "chebfun",
    type_interp = "spline",
    build_cov) {

  if (is.null(graph$constraints)) graph$build_constraints()
  constraints <- graph$constraints

  if (alpha == 2) {
    setup <- constraints$alpha2
    Tc <- setup$Tc
    A <- setup$A
    Qtilde <- MetricGraph:::Qalpha2(
      theta = c(tau, kappa), graph = graph, BC = 3000, build = TRUE)
    Q <- Tc %*% Qtilde %*% t(Tc)
    if (build_cov) return(A %*% solve(Q, t(A)))
    return(list(A = A, Q = Q))
  }

  coeff <- rSPDE:::interp_rational_coefficients(
    order = m, type_rational_approx = type_rational_approx,
    type_interp = type_interp, alpha = alpha)
  nu <- alpha - 1/2
  sigma2 <- gamma(nu) /
    (tau^2 * kappa^(2*nu) * sqrt(4*pi) * gamma(nu + 1/2))
  c_alpha <- gamma(alpha) / gamma(alpha - 1/2)
  c_1 <- gamma(1) / gamma(1/2)

  setup_0 <- constraints$alpha1
  Tc_0 <- setup_0$Tc
  A_0 <- setup_0$A
  Qtilde_0 <- computesListOfMatricesQTildeUnconstraint(
    p = 0, kappa = kappa, alpha = 1,
    edgeLengths = graph$edge_lengths)[[1]]
  Q_0 <- Tc_0 %*% Qtilde_0 %*% t(Tc_0) /
    (coeff$k * c_alpha * sigma2 / c_1)

  setup_i <- constraints$alpha2
  Tc_i <- setup_i$Tc
  A_i <- setup_i$A
  Qtilde_i <- computesListOfMatricesQTildeUnconstraint(
    p = coeff$p, kappa = kappa, alpha = alpha,
    edgeLengths = graph$edge_lengths)
  Q_i <- lapply(seq_along(Qtilde_i), function(i) {
    Tc_i %*% Qtilde_i[[i]] %*% t(Tc_i) / (coeff$r[i] * sigma2)
  })
  A <- cbind(A_0, do.call(cbind, rep(list(A_i), length(Q_i))))
  Q <- Matrix::bdiag(c(list(Q_0), Q_i))

  if (build_cov) return(A %*% solve(Q, t(A)))
  return(list(A = A, Q = Q))
}


## -----------------------------------------------------------------------------
getsCovarianceMatrixForRationalApproximationForAlphaBetweenTwoAndThreeUpdated <- function(
    graph,
    kappa,
    tau,
    alpha,
    m,
    type_rational_approx = "chebfun",
    type_interp = "spline",
    build_cov) {

  if (is.null(graph$constraints)) graph$build_constraints()
  constraints <- graph$constraints
  nu <- alpha - 1/2
  sigma2 <- gamma(nu) /
    (tau^2 * kappa^(2*nu) * sqrt(4*pi) * gamma(nu + 1/2))

  if (alpha == 3) {
    setup <- constraints$alpha3
    Tc <- setup$Tc
    A <- setup$A
    Qtilde <- computesListOfMatricesQTildeUnconstraint(
      p = 0, kappa = kappa, alpha = 3,
      edgeLengths = graph$edge_lengths)[[1]]
    Q <- Tc %*% Qtilde %*% t(Tc) / sigma2
    if (build_cov) return(A %*% solve(Q, t(A)))
    return(list(A = A, Q = Q))
  }

  coeff <- rSPDE:::interp_rational_coefficients(
    order = m, type_rational_approx = type_rational_approx,
    type_interp = type_interp, alpha = alpha)
  c_alpha <- gamma(alpha) / gamma(alpha - 1/2)
  c_2 <- gamma(2) / gamma(3/2)

  setup_0 <- constraints$alpha2
  Tc_0 <- setup_0$Tc
  A_0 <- setup_0$A
  Qtilde_0 <- computesListOfMatricesQTildeUnconstraint(
    p = 0, kappa = kappa, alpha = 2,
    edgeLengths = graph$edge_lengths)[[1]]
  Q_0 <- Tc_0 %*% Qtilde_0 %*% t(Tc_0) /
    (coeff$k * c_alpha * sigma2 / c_2)

  setup_i <- constraints$alpha3
  Tc_i <- setup_i$Tc
  A_i <- setup_i$A
  Qtilde_i <- computesListOfMatricesQTildeUnconstraint(
    p = coeff$p, kappa = kappa, alpha = alpha,
    edgeLengths = graph$edge_lengths)
  Q_i <- lapply(seq_along(Qtilde_i), function(i) {
    Tc_i %*% Qtilde_i[[i]] %*% t(Tc_i) / (coeff$r[i] * sigma2)
  })
  A <- cbind(A_0, do.call(cbind, rep(list(A_i), length(Q_i))))
  Q <- Matrix::bdiag(c(list(Q_0), Q_i))

  if (build_cov) return(A %*% solve(Q, t(A)))
  return(list(A = A, Q = Q))
}


## -----------------------------------------------------------------------------
getsCovarianceMatrixForRationalApproximationForAlphaBetweenZeroAndOneUpdatedSpdePrecision <- function(
    graph,
    kappa,
    tau,
    alpha,
    m,
    type_rational_approx = "chebfun",
    type_interp = "spline",
    build_cov) {

  if (!inherits(graph, "metric_graph")) {
    stop("graph must be a metric_graph object")
  }
  if (!is.numeric(alpha) || is.complex(alpha) || length(alpha) != 1L ||
      !is.finite(alpha) || alpha <= 0.5 || alpha > 1) {
    stop("alpha must be in (0.5, 1]")
  }
  if (!is.logical(build_cov) || length(build_cov) != 1L || is.na(build_cov)) {
    stop("build_cov must be TRUE or FALSE")
  }

  Qraw <- MetricGraph::spde_precision(
    kappa = kappa, tau = tau, alpha = alpha, graph = graph,
    BC = 0, build = TRUE, m = m,
    type_rational_approx = type_rational_approx, type_interp = type_interp)
  if (alpha %% 1 != 0) Qraw <- Matrix::bdiag(Qraw)

  if (alpha == 1) {
    Q <- Qraw
    A <- graph$.__enclos_env__$private$A()
  } else {
    if (is.null(graph$constraints)) graph$build_constraints()
    setup_i <- graph$constraints$alpha1
    Tc_joint <- Matrix::bdiag(c(
      list(Matrix::Diagonal(graph$nV)), rep(list(setup_i$Tc), m)))
    A_0 <- graph$.__enclos_env__$private$A()
    A <- cbind(A_0, do.call(cbind, rep(list(setup_i$A), m)))
    Q <- Tc_joint %*% Qraw %*% t(Tc_joint)
  }

  if (build_cov) return(A %*% solve(Q, t(A)))
  return(list(A = A, Q = Q))
}


## -----------------------------------------------------------------------------
getsCovarianceMatrixForRationalApproximationForAlphaBetweenOneAndTwoUpdatedSpdePrecision <- function(
    graph,
    kappa,
    tau,
    alpha,
    m,
    type_rational_approx = "chebfun",
    type_interp = "spline",
    build_cov) {

  if (!inherits(graph, "metric_graph")) {
    stop("graph must be a metric_graph object")
  }
  if (!is.numeric(alpha) || is.complex(alpha) || length(alpha) != 1L ||
      !is.finite(alpha) || alpha <= 1 || alpha > 2) {
    stop("alpha must be in (1, 2]")
  }
  if (!is.logical(build_cov) || length(build_cov) != 1L || is.na(build_cov)) {
    stop("build_cov must be TRUE or FALSE")
  }

  Qraw <- MetricGraph::spde_precision(
    kappa = kappa, tau = tau, alpha = alpha, graph = graph,
    BC = 0, build = TRUE, m = m,
    type_rational_approx = type_rational_approx, type_interp = type_interp)
  if (alpha %% 1 != 0) Qraw <- Matrix::bdiag(Qraw)

  if (is.null(graph$constraints)) graph$build_constraints()
  constraints <- graph$constraints

  if (alpha == 2) {
    setup <- constraints$alpha2
    Tc_joint <- setup$Tc
    A <- setup$A
  } else {
    setup_0 <- constraints$alpha1
    setup_i <- constraints$alpha2
    Tc_joint <- Matrix::bdiag(c(
      list(setup_0$Tc), rep(list(setup_i$Tc), m)))
    A <- cbind(setup_0$A, do.call(cbind, rep(list(setup_i$A), m)))
  }
  Q <- Tc_joint %*% Qraw %*% t(Tc_joint)

  if (build_cov) return(A %*% solve(Q, t(A)))
  return(list(A = A, Q = Q))
}


## -----------------------------------------------------------------------------
getsCovarianceMatrixForRationalApproximationForAlphaBetweenTwoAndThreeUpdatedSpdePrecision <- function(
    graph,
    kappa,
    tau,
    alpha,
    m,
    type_rational_approx = "chebfun",
    type_interp = "spline",
    build_cov) {

  if (!inherits(graph, "metric_graph")) {
    stop("graph must be a metric_graph object")
  }
  if (!is.numeric(alpha) || is.complex(alpha) || length(alpha) != 1L ||
      !is.finite(alpha) || alpha <= 2 || alpha > 3) {
    stop("alpha must be in (2, 3]")
  }
  if (!is.logical(build_cov) || length(build_cov) != 1L || is.na(build_cov)) {
    stop("build_cov must be TRUE or FALSE")
  }

  Qraw <- MetricGraph::spde_precision(
    kappa = kappa, tau = tau, alpha = alpha, graph = graph,
    BC = 0, build = TRUE, m = m,
    type_rational_approx = type_rational_approx, type_interp = type_interp)
  if (alpha %% 1 != 0) Qraw <- Matrix::bdiag(Qraw)

  if (is.null(graph$constraints)) graph$build_constraints()
  constraints <- graph$constraints

  if (alpha == 3) {
    setup <- constraints$alpha3
    Tc_joint <- setup$Tc
    A <- setup$A
  } else {
    setup_0 <- constraints$alpha2
    setup_i <- constraints$alpha3
    Tc_joint <- Matrix::bdiag(c(
      list(setup_0$Tc), rep(list(setup_i$Tc), m)))
    A <- cbind(setup_0$A, do.call(cbind, rep(list(setup_i$A), m)))
  }
  Q <- Tc_joint %*% Qraw %*% t(Tc_joint)

  if (build_cov) return(A %*% solve(Q, t(A)))
  return(list(A = A, Q = Q))
}


## -----------------------------------------------------------------------------
getsCovarianceMatrixForRationalApproximationForAlphaBetweenZeroAndOneUpdatedSpdePrecisionTemplates <- function(
    graph,
    kappa,
    tau,
    alpha,
    m,
    type_rational_approx = "chebfun",
    type_interp = "spline",
    build_cov) {

  if (!inherits(graph, "metric_graph")) {
    stop("graph must be a metric_graph object")
  }
  if (!is.numeric(alpha) || is.complex(alpha) || length(alpha) != 1L ||
      !is.finite(alpha) || alpha <= 0.5 || alpha > 1) {
    stop("alpha must be in (0.5, 1]")
  }
  if (!is.logical(build_cov) || length(build_cov) != 1L || is.na(build_cov)) {
    stop("build_cov must be TRUE or FALSE")
  }

  Qraw <- MetricGraph::spde_precision(
    kappa = kappa, tau = tau, alpha = alpha, graph = graph,
    BC = 0, build = TRUE, m = m,
    type_rational_approx = type_rational_approx, type_interp = type_interp)
  if (alpha %% 1 != 0) Qraw <- Matrix::bdiag(Qraw)

  if (alpha == 1) {
    Q <- Qraw
    A <- graph$.__enclos_env__$private$A()
  } else {
    if (is.null(graph$constraints$alpha01)) graph$build_constraints(alpha = alpha)
    setup <- graph$constraints$alpha01
    Tc_joint <- Matrix::bdiag(c(
      list(setup$Tc_joint$Tc1), rep(list(setup$Tc_joint$Tc2), m)))
    A <- cbind(setup$A$A1, do.call(cbind, rep(list(setup$A$A2), m)))
    Q <- Tc_joint %*% Qraw %*% t(Tc_joint)
  }

  if (build_cov) return(A %*% solve(Q, t(A)))
  return(list(A = A, Q = Q))
}


## -----------------------------------------------------------------------------
getsCovarianceMatrixForRationalApproximationForAlphaBetweenOneAndTwoUpdatedSpdePrecisionTemplates <- function(
    graph,
    kappa,
    tau,
    alpha,
    m,
    type_rational_approx = "chebfun",
    type_interp = "spline",
    build_cov) {

  if (!inherits(graph, "metric_graph")) {
    stop("graph must be a metric_graph object")
  }
  if (!is.numeric(alpha) || is.complex(alpha) || length(alpha) != 1L ||
      !is.finite(alpha) || alpha <= 1 || alpha > 2) {
    stop("alpha must be in (1, 2]")
  }
  if (!is.logical(build_cov) || length(build_cov) != 1L || is.na(build_cov)) {
    stop("build_cov must be TRUE or FALSE")
  }

  Qraw <- MetricGraph::spde_precision(
    kappa = kappa, tau = tau, alpha = alpha, graph = graph,
    BC = 0, build = TRUE, m = m,
    type_rational_approx = type_rational_approx, type_interp = type_interp)
  if (alpha %% 1 != 0) Qraw <- Matrix::bdiag(Qraw)

  if (alpha == 2) {
    if (is.null(graph$constraints$alpha2)) graph$build_constraints(alpha = 2)
    setup <- graph$constraints$alpha2
    Tc_joint <- setup$Tc
    A <- setup$A
  } else {
    if (is.null(graph$constraints$alpha12)) graph$build_constraints(alpha = alpha)
    setup <- graph$constraints$alpha12
    Tc_joint <- Matrix::bdiag(c(
      list(setup$Tc_joint$Tc1), rep(list(setup$Tc_joint$Tc2), m)))
    A <- cbind(setup$A$A1, do.call(cbind, rep(list(setup$A$A2), m)))
  }
  Q <- Tc_joint %*% Qraw %*% t(Tc_joint)

  if (build_cov) return(A %*% solve(Q, t(A)))
  return(list(A = A, Q = Q))
}


## -----------------------------------------------------------------------------
getsCovarianceMatrixForRationalApproximationForAlphaBetweenTwoAndThreeUpdatedSpdePrecisionTemplates <- function(
    graph,
    kappa,
    tau,
    alpha,
    m,
    type_rational_approx = "chebfun",
    type_interp = "spline",
    build_cov) {

  if (!inherits(graph, "metric_graph")) {
    stop("graph must be a metric_graph object")
  }
  if (!is.numeric(alpha) || is.complex(alpha) || length(alpha) != 1L ||
      !is.finite(alpha) || alpha <= 2 || alpha > 3) {
    stop("alpha must be in (2, 3]")
  }
  if (!is.logical(build_cov) || length(build_cov) != 1L || is.na(build_cov)) {
    stop("build_cov must be TRUE or FALSE")
  }

  Qraw <- MetricGraph::spde_precision(
    kappa = kappa, tau = tau, alpha = alpha, graph = graph,
    BC = 0, build = TRUE, m = m,
    type_rational_approx = type_rational_approx, type_interp = type_interp)
  if (alpha %% 1 != 0) Qraw <- Matrix::bdiag(Qraw)

  if (alpha == 3) {
    if (is.null(graph$constraints$alpha3)) graph$build_constraints(alpha = 3)
    setup <- graph$constraints$alpha3
    Tc_joint <- setup$Tc
    A <- setup$A
  } else {
    if (is.null(graph$constraints$alpha23)) graph$build_constraints(alpha = alpha)
    setup <- graph$constraints$alpha23
    Tc_joint <- Matrix::bdiag(c(
      list(setup$Tc_joint$Tc1), rep(list(setup$Tc_joint$Tc2), m)))
    A <- cbind(setup$A$A1, do.call(cbind, rep(list(setup$A$A2), m)))
  }
  Q <- Tc_joint %*% Qraw %*% t(Tc_joint)

  if (build_cov) return(A %*% solve(Q, t(A)))
  return(list(A = A, Q = Q))
}


## -----------------------------------------------------------------------------
rat_covariance <- function(graph, 
                           kappa, 
                           tau, 
                           alpha,
                           m, 
                           type_rational_approx = "chebfun",
                           type_interp = "spline",
                           build_cov = TRUE){
  if(alpha <= 0.5 || alpha > 3){
    stop("alpha = ", alpha, ", alpha should be larger than 0.5 and less than or equal to 3")
  }
  else if(alpha > 0.5 && alpha <= 1){
    # gets_cov_mat_rat_approx_alpha_0_to_1
    # getsCovarianceMatrixForRationalApproximationForAlphaBetweenZeroAndOne
    # getsCovarianceMatrixForRationalApproximationForAlphaBetweenZeroAndOneUpdated
    # getsCovarianceMatrixForRationalApproximationForAlphaBetweenZeroAndOneUpdatedSpdePrecision
    return(getsCovarianceMatrixForRationalApproximationForAlphaBetweenZeroAndOneUpdatedSpdePrecisionTemplates(
      graph = graph,
      kappa = kappa,
      tau = tau,
      alpha = alpha,
      m = m,
      type_rational_approx = type_rational_approx,
      type_interp = type_interp,
      build_cov = build_cov))
  }
  else if(alpha > 1 && alpha <= 2){
    # gets_cov_mat_rat_approx_alpha_1_to_2
    # getsCovarianceMatrixForRationalApproximationForAlphaBetweenOneAndTwo
    # getsCovarianceMatrixForRationalApproximationForAlphaBetweenOneAndTwoUpdated
    # getsCovarianceMatrixForRationalApproximationForAlphaBetweenOneAndTwoUpdatedSpdePrecision
    return(getsCovarianceMatrixForRationalApproximationForAlphaBetweenOneAndTwoUpdatedSpdePrecisionTemplates(
      graph = graph,
      kappa = kappa,
      tau = tau,
      alpha = alpha,
      m = m, 
      type_rational_approx = type_rational_approx,
      type_interp = type_interp,
      build_cov = build_cov))
  }
  else if(alpha > 2 && alpha <= 3){
    # getsCovarianceMatrixForRationalApproximationForAlphaBetweenTwoAndThree
    # getsCovarianceMatrixForRationalApproximationForAlphaBetweenTwoAndThreeUpdated
    # getsCovarianceMatrixForRationalApproximationForAlphaBetweenTwoAndThreeUpdatedSpdePrecision
    return(getsCovarianceMatrixForRationalApproximationForAlphaBetweenTwoAndThreeUpdatedSpdePrecisionTemplates(
      graph = graph,
      kappa = kappa,
      tau = tau,
      alpha = alpha,
      m = m, 
      type_rational_approx = type_rational_approx,
      type_interp = type_interp,
      build_cov = build_cov))
  }
}


## -----------------------------------------------------------------------------
fractional_precision_and_observation_matrices <- function(graph,
                                   kappa,
                                   tau,
                                   alpha,
                                   m,
                                   type_rational_approx = "chebfun",
                                   type_interp = "spline",
                                   build_cov = FALSE) {
  if (!inherits(graph, "metric_graph")) {
    stop("graph must be a metric_graph object")
  }
  if (!is.numeric(alpha) || is.complex(alpha) || length(alpha) != 1L ||
      !is.finite(alpha) || alpha <= 0.5 || alpha > 3) {
    stop("alpha must be in (0.5, 3]")
  }
  if (!is.logical(build_cov) || length(build_cov) != 1L || is.na(build_cov)) {
    stop("build_cov must be TRUE or FALSE")
  }

  Qraw <- MetricGraph::spde_precision(
    kappa = kappa,
    tau = tau,
    alpha = alpha,
    graph = graph,
    BC = 0,
    build = TRUE,
    m = m,
    type_rational_approx = type_rational_approx,
    type_interp = type_interp
  )

  if (alpha == 1) {
    Q <- Qraw
    A <- graph$.__enclos_env__$private$A()
  } else {
    integer_alpha <- alpha == floor(alpha)
    # Integer setups are keyed by order and fractional templates by interval.
    constraint_key <- if (integer_alpha) {
      paste0("alpha", alpha)
    } else {
      paste0("alpha", floor(alpha), ceiling(alpha))
    }
    if (is.null(graph$constraints[[constraint_key]])) {
      graph$build_constraints(alpha = alpha)
    }
    setup <- graph$constraints[[constraint_key]]

    if (integer_alpha) {
      Tc <- setup$Tc
      A <- setup$A
    } else {
      Qraw <- Matrix::bdiag(Qraw)
      Tc <- Matrix::bdiag(c(
        list(setup$Tc_joint$Tc1), rep(list(setup$Tc_joint$Tc2), m)
      ))
      A <- cbind(setup$A$A1, do.call(cbind, rep(list(setup$A$A2), m)))
    }
    Q <- Tc %*% Qraw %*% t(Tc)
  }

  if (build_cov) {
    return(A %*% solve(Q, t(A)))
  }
  list(A = A, Q = Q)
}


## -----------------------------------------------------------------------------
# comment
lazy_likelihood_alpha_rat <- function(graph,
                                            kappa,
                                            tau,
                                            sigma_e,
                                            alpha,
                                            m,
                                            type_rational_approx = "chebfun",
                                            type_interp = "spline",
                                            Y){
  n <- length(Y)
  Q_and_A <- fractional_precision_and_observation_matrices(
      graph = graph, 
      kappa = kappa, 
      tau = tau, 
      alpha = alpha, 
      m = m, 
      type_rational_approx = type_rational_approx,
      type_interp = type_interp,
      build_cov = FALSE)
  
  AT_Ut <- Q_and_A$A
  
  Q <- Q_and_A$Q
  L <- chol(Q)
  
  Qp <- Q + 1/sigma_e^2 * t(AT_Ut) %*% AT_Ut
  Lp <- chol(Qp)
  
  mu <- 1/sigma_e^2 * solve(Qp, t(AT_Ut) %*% Y)
    
    loglik <- sum(log(diag(L))) -
      n*log(sigma_e) -
      sum(log(diag(Lp))) -
      0.5/sigma_e^2 * t(Y) %*% Y +
      0.5 * t(mu) %*% Qp %*% mu -
          0.5 * n * log(2*pi)
    
    return(loglik)
}


## -----------------------------------------------------------------------------
lazy_likelihood_alpha_rat_residual <- function(graph,
                                               kappa,
                                               tau,
                                               sigma_e,
                                               alpha,
                                               m,
                                               type_rational_approx = "chebfun",
                                               type_interp = "spline",
                                               Y) {
  Q_and_A <- fractional_precision_and_observation_matrices(
    graph = graph,
    kappa = kappa,
    tau = tau,
    alpha = alpha,
    m = m,
    type_rational_approx = type_rational_approx,
    type_interp = type_interp,
    build_cov = FALSE
  )
  A <- Q_and_A$A
  Q <- Q_and_A$Q
  n <- length(Y)
  sigma_e_sq <- sigma_e^2

  prior_factor <- Matrix::Cholesky(Q)
  Qp <- Q + t(A) %*% A / sigma_e_sq
  posterior_factor <- Matrix::Cholesky(Qp)
  mu <- solve(posterior_factor, as.vector(t(A) %*% Y / sigma_e_sq), system = "A")

  prior_ld <- c(determinant(prior_factor, logarithm = TRUE, sqrt = TRUE)$modulus)
  posterior_ld <- c(determinant(posterior_factor, logarithm = TRUE, sqrt = TRUE)$modulus)
  residual <- Y - A %*% mu
  quadratic <- t(mu) %*% Q %*% mu + t(residual) %*% residual / sigma_e_sq

  prior_ld - posterior_ld - n * log(sigma_e) -
    0.5 * quadratic - 0.5 * n * log(2 * pi)
}


## -----------------------------------------------------------------------------
lazy_likelihood_alpha_rat_lme <- function(graph,
                                          kappa,
                                          tau,
                                          sigma_e,
                                          alpha,
                                          m,
                                          type_rational_approx = "chebfun",
                                          type_interp = "spline",
                                          Y = NULL,
                                          X_cov = NULL,
                                          repl = NULL,
                                          beta_cov = numeric(0),
                                          A_list = NULL) {
  if (!inherits(graph, "metric_graph") || is.null(graph$PtV)) {
    stop("graph must be a metric_graph with observations mapped to vertices")
  }
  if (is.null(Y) || is.null(repl) || is.null(A_list)) {
    data <- graph$get_data(format = "list", drop_all_na = FALSE)
  }
  if (is.null(Y)) Y <- data$y
  if (is.null(repl)) repl <- data$.group
  if ((!is.numeric(Y) && !is.logical(Y)) || !is.null(dim(Y))) {
    stop("Y must be a numeric response vector")
  }
  if (length(repl) != length(Y) || anyNA(repl)) {
    stop("repl must provide one non-missing group label per response")
  }
  if (!is.null(X_cov) &&
      (length(dim(X_cov)) != 2L ||
       (ncol(X_cov) > 0L && nrow(X_cov) != length(Y)))) {
    stop("X_cov must be a matrix with one row per response when it has columns")
  }
  has_covariates <- !is.null(X_cov) && ncol(X_cov) > 0L
  if (has_covariates && length(beta_cov) != ncol(X_cov)) {
    stop("beta_cov must provide one coefficient per column of X_cov")
  }

  matrices <- fractional_precision_and_observation_matrices(
    graph = graph, kappa = kappa, tau = tau, alpha = alpha, m = m,
    type_rational_approx = type_rational_approx, type_interp = type_interp,
    build_cov = FALSE
  )
  Q <- matrices$Q
  if (is.null(A_list)) {
    location_index <- data$.loc_idx
    if (length(location_index) != length(Y) ||
        any(!location_index %in% seq_len(nrow(matrices$A)))) {
      stop("Y must align with the prepared graph rows, or supply A_list")
    }
  }

  prior_factor <- Matrix::Cholesky(Q)
  prior_ld <- c(determinant(prior_factor, logarithm = TRUE, sqrt = TRUE)$modulus)
  sigma_e_sq <- sigma_e^2

  repl <- as.character(repl)
  rows_by_replicate <- split(seq_along(Y), match(repl, unique(repl)))
  loglik <- 0
  for (rows in rows_by_replicate) {
    observed <- !is.na(Y[rows])
    observed_rows <- rows[observed]
    n_obs <- length(observed_rows)
    if (n_obs == 0L) next

    if (is.null(A_list)) {
      A <- matrices$A[location_index[observed_rows], , drop = FALSE]
    } else {
      group <- repl[rows[1L]]
      A <- A_list[[group]]
      if (length(dim(A)) != 2L || ncol(A) != ncol(Q) ||
          !nrow(A) %in% c(length(rows), n_obs)) {
        stop("invalid observation matrix for replicate ", group)
      }
      if (nrow(A) == length(rows)) A <- A[observed, , drop = FALSE]
    }

    residual <- Y[observed_rows]
    if (has_covariates) {
      residual <- residual - X_cov[observed_rows, , drop = FALSE] %*% beta_cov
    }

    Qp <- Q + t(A) %*% A / sigma_e_sq
    posterior_factor <- Matrix::Cholesky(Qp)
    posterior_ld <- c(determinant(posterior_factor, logarithm = TRUE, sqrt = TRUE)$modulus)
    loglik <- loglik + prior_ld - posterior_ld - n_obs * log(sigma_e)

    mu <- solve(posterior_factor, as.vector(t(A) %*% residual / sigma_e_sq), system = "A")
    residual <- residual - A %*% mu
    quadratic <- t(mu) %*% Q %*% mu + t(residual) %*% residual / sigma_e_sq
    loglik <- loglik - 0.5 * quadratic - 0.5 * n_obs * log(2 * pi)
  }
  as.double(loglik)
}


## -----------------------------------------------------------------------------
# Evaluate the likelihood directly from the graph precision and constraints.
fractional_graph_loglikelihood <- function(
    theta, graph, X_cov = NULL, y = NULL, repl = NULL,
    BC = 0, parameterization = c("spde", "matern"),
    alpha, m, type_rational_approx = "chebfun", type_interp = "spline") {
  if (!inherits(graph, "metric_graph") || is.null(graph$PtV)) {
    stop("graph must be a metric_graph with observations mapped to vertices")
  }
  if (!is.numeric(alpha) || is.complex(alpha) || length(alpha) != 1L ||
      !is.finite(alpha) || alpha <= 0.5 || alpha > 3) {
    stop("alpha must be in (0.5, 3]")
  }

  if (!identical(as.numeric(BC), 0)) {
    stop("fractional_graph_loglikelihood currently supports BC = 0")
  }
  parameterization <- match.arg(parameterization)

  data <- graph$get_data(format = "list", drop_all_na = FALSE)
  if (is.null(y)) y <- data$y
  group <- as.character(data$.group)
  if ((!is.numeric(y) && !is.logical(y)) || !is.null(dim(y)) ||
      length(y) != length(group)) {
    stop("y must be a numeric response vector aligned with the prepared graph rows")
  }
  if (is.null(repl)) repl <- unique(group)
  repl <- unique(as.character(repl))
  if (anyNA(repl) || any(!repl %in% group)) {
    stop("repl must select replicate labels present in the prepared graph")
  }
  if (!is.null(X_cov) &&
      (length(dim(X_cov)) != 2L ||
       (ncol(X_cov) > 0L && nrow(X_cov) != length(y)))) {
    stop("X_cov must be a matrix with one row per response when it has columns")
  }
  n_cov <- if (is.null(X_cov)) 0L else ncol(X_cov)
  if (!is.numeric(theta) || is.complex(theta) ||
      length(theta) != 3L + n_cov || any(!is.finite(theta))) {
    stop("theta must contain three finite log parameters followed by the fixed effects")
  }

  sigma_e <- exp(theta[1])
  tau <- 1 / exp(theta[2])
  kappa <- if (parameterization == "matern") {
    sqrt(8 * (alpha - 0.5)) / exp(theta[3])
  } else {
    exp(theta[3])
  }
  beta <- theta[3L + seq_len(n_cov)]

  Qraw <- MetricGraph::spde_precision(
    kappa = kappa,
    tau = tau,
    alpha = alpha,
    graph = graph,
    BC = BC,
    build = TRUE,
    m = m,
    type_rational_approx = type_rational_approx,
    type_interp = type_interp
  )

  if (alpha == 1) {
    Q <- Qraw
    A_graph <- graph$.__enclos_env__$private$A()
  } else {
    integer_alpha <- alpha == floor(alpha)
    constraint_key <- if (integer_alpha) {
      paste0("alpha", alpha)
    } else {
      paste0("alpha", floor(alpha), ceiling(alpha))
    }
    if (is.null(graph$constraints[[constraint_key]])) {
      graph$build_constraints(alpha = alpha)
    }
    setup <- graph$constraints[[constraint_key]]

    if (integer_alpha) {
      Tc <- setup$Tc
      A_graph <- setup$A
    } else {
      Qraw <- Matrix::bdiag(Qraw)
      Tc <- Matrix::bdiag(c(
        list(setup$Tc_joint$Tc1), rep(list(setup$Tc_joint$Tc2), m)
      ))
      A_graph <- cbind(setup$A$A1, do.call(cbind, rep(list(setup$A$A2), m)))
    }
    Q <- Tc %*% Qraw %*% t(Tc)
  }

  location_index <- data$.loc_idx
  if (length(location_index) != length(y) ||
      any(!location_index %in% seq_len(nrow(A_graph)))) {
    stop("The observation-to-vertex map must align with the prepared graph rows")
  }

  prior_factor <- Matrix::Cholesky(Q)
  prior_ld <- c(determinant(prior_factor, logarithm = TRUE, sqrt = TRUE)$modulus)
  sigma_e_sq <- sigma_e^2

  rows_by_replicate <- split(
    seq_along(group), factor(match(group, repl), levels = seq_along(repl))
  )
  loglik <- 0
  for (rows in rows_by_replicate) {
    observed_rows <- rows[!is.na(y[rows])]
    n_obs <- length(observed_rows)
    if (n_obs == 0L) next

    A <- A_graph[location_index[observed_rows], , drop = FALSE]
    residual <- y[observed_rows]
    if (n_cov > 0L) {
      residual <- residual - X_cov[observed_rows, , drop = FALSE] %*% beta
    }

    Qp <- Q + t(A) %*% A / sigma_e_sq
    posterior_factor <- Matrix::Cholesky(Qp)
    posterior_ld <- c(determinant(posterior_factor, logarithm = TRUE, sqrt = TRUE)$modulus)
    loglik <- loglik + prior_ld - posterior_ld - n_obs * log(sigma_e)

    mu <- solve(posterior_factor, as.vector(t(A) %*% residual / sigma_e_sq), system = "A")
    residual <- residual - A %*% mu
    quadratic <- t(mu) %*% Q %*% mu + t(residual) %*% residual / sigma_e_sq
    loglik <- loglik - 0.5 * quadratic - 0.5 * n_obs * log(2 * pi)
  }
  as.double(loglik)
}


## -----------------------------------------------------------------------------
rat_loglikelihood <- function(graph,
                              theta,
                              alpha,
                              m,
                              type_rational_approx = "chebfun",
                              type_interp = "spline",
                              BC = 0){
  
  kappa = exp(theta[3])
  sigma_e <- exp(theta[1])
  reciprocal_tau <- exp(theta[2])
  tau <- 1/reciprocal_tau
  
  graph$observation_to_vertex()
  data <- graph$get_data()
  Y <- data$y
  
  if(alpha <= 0.5 || alpha > 3){
    stop("alpha = ", alpha, ", alpha should be in (0.5,3]")
  }
  else if(alpha > 0.5 && alpha <= 3){
    return(lazy_likelihood_alpha_rat_residual(graph = graph, 
                                     kappa = kappa, 
                                     tau = tau, 
                                     sigma_e = sigma_e, 
                                     alpha = alpha, 
                                     m = m, 
                                     type_rational_approx = type_rational_approx,
                                     type_interp = type_interp,
                                     Y = Y))
  }
}


## -----------------------------------------------------------------------------
FEM_loglikelihood <- function(object, y, X_cov, repl, A_list, sigma_e, beta_cov) {
  m <- object$m

  Q <- object$Q
  R <- Matrix::Cholesky(Q)

  prior.ld <- c(determinant(R, logarithm = TRUE, sqrt = TRUE)$modulus)

  repl_val <- unique(repl)

  l <- 0

  for (i in repl_val) {
    ind_tmp <- (repl %in% i)
    y_tmp <- y[ind_tmp]

    if (ncol(X_cov) == 0) {
      X_cov_tmp <- 0
    } else {
      X_cov_tmp <- X_cov[ind_tmp, , drop = FALSE]
    }

    na_obs <- is.na(y_tmp)

    y_ <- y_tmp[!na_obs]


    n.o <- length(y_)
    A_tmp <- A_list[[as.character(i)]]
    Q.p <- Q + t(A_tmp) %*% A_tmp / sigma_e^2

    R.p <- Matrix::Cholesky(Q.p)

    posterior.ld <- c(determinant(R.p, logarithm = TRUE, sqrt = TRUE)$modulus)

    l <- l + prior.ld - posterior.ld - n.o * log(sigma_e)

    v <- y_

    if (ncol(X_cov) > 0) {
      X_cov_tmp <- X_cov_tmp[!na_obs, , drop = FALSE]
      v <- v - X_cov_tmp %*% beta_cov
    }

    mu.p <- solve(R.p, as.vector(t(A_tmp) %*% v / sigma_e^2), system = "A")

    v <- v - A_tmp %*% mu.p

    l <- l - 0.5 * (t(mu.p) %*% Q %*% mu.p + t(v) %*% v / sigma_e^2) -
      0.5 * n.o * log(2 * pi)
  }

  return(as.double(l))
}


## -----------------------------------------------------------------------------
gets_De_from_Uv <- function(graph, alpha){
  E  <- graph$E
  nV <- graph$nV
  nE <- graph$nE
  
  De_list <- vector("list", nE)
  
  for (e in 1:nE) {
    e_ini_ter <- E[e,]
    
    De_list[[e]] <- Matrix::sparseMatrix(
      i = c(seq_len(alpha), seq_len(alpha) + alpha),
      j = c(rep(e_ini_ter[1], alpha), rep(e_ini_ter[2], alpha)),
      x = 1,
      dims = c(2 * alpha, nV)
    )
  }
  
  return(De_list)
}


## -----------------------------------------------------------------------------
gets_De_from_U <- function(graph, alpha){
  nE <- graph$nE 
  
  De_list <- vector("list", nE)
  
  for (e in seq_len(nE)) {
    rows <- seq_len(2 * alpha)
    cols <- 2 * alpha * (e - 1) + rows
    
    De_list[[e]] <- Matrix::sparseMatrix(
      i = rows,
      j = cols,
      x = 1,
      dims = c(2 * alpha, 2 * alpha * nE)
    )
  } 
  
  return(De_list)
}


## -----------------------------------------------------------------------------
buildKirchooffConditioningMatrixCaseAlphaEqualOne <- function(graph) {
  edgeMatrix <- graph$E
  degrees <- graph$get_degrees()
  numberOfEdges <- nrow(edgeMatrix)
  
  numberOfConstraints <- sum(degrees[degrees > 1] - 1)
  
  edgeMatrixFlatten <- c(t(edgeMatrix))
  
  numberOfNonZero <- 2 * numberOfConstraints
  i_idx <- integer(numberOfNonZero)
  j_idx <- integer(numberOfNonZero)
  x_val <- numeric(numberOfNonZero)
  
  indexCounter <- 0
  rowCounter <- 0
  
  for (vertex in seq_along(degrees)) {
    degreeOfVertex <- degrees[vertex]
    if (degreeOfVertex < 2) next
    
    indicesOfVertex <- which(edgeMatrixFlatten == vertex)
    
    colIndicesForOne <- indicesOfVertex[-degreeOfVertex]
    colIndicesForMinusOne <- indicesOfVertex[-1]
    
    howManyContinuityConditions <- degreeOfVertex - 1
    
    rowIndicesForBothOneAndMinusOne <- seq_len(howManyContinuityConditions) + rowCounter
    
    # fill +1 entries
    idx_range <- (indexCounter + 1):(indexCounter + howManyContinuityConditions)
    i_idx[idx_range] <- rowIndicesForBothOneAndMinusOne
    j_idx[idx_range] <- colIndicesForOne
    x_val[idx_range] <- 1
    
    # Note that the amount of indices to fill is 2 * howManyContinuityConditions
    # Half for +1 entries, that is, from 1 to howManyContinuityConditions
    # The remaining half for -1 entries, that is, from howManyContinuityConditions + 1 to 2 * howManyContinuityConditions
    
    # fill -1 entries
    idx_range <- (indexCounter + howManyContinuityConditions + 1):
                 (indexCounter + 2 * howManyContinuityConditions)
    i_idx[idx_range] <- rowIndicesForBothOneAndMinusOne
    j_idx[idx_range] <- colIndicesForMinusOne
    x_val[idx_range] <- -1
    
    indexCounter <- indexCounter + 2 * howManyContinuityConditions
    rowCounter <- rowCounter + howManyContinuityConditions
  }
  
  K <- Matrix::sparseMatrix(
    i = i_idx,
    j = j_idx,
    x = x_val,
    dims = c(numberOfConstraints, 2 * numberOfEdges)
  )
  
  return(K)
}


## -----------------------------------------------------------------------------
buildKirchooffConditioningMatrixCaseAlphaEqualThree <- function(graph) {
  alpha <- 2
  n <- 2*alpha*graph$nE
  
  if(is.null(graph$C)) graph$buildC(alpha = alpha, edge_constraint = TRUE)
  K2 <- graph$C
  # indicesOfProcessValues <- seq(1, n - 1, by = alpha)
  # aux <- K2[, indicesOfProcessValues]
  # K1 <- aux[rowSums(aux != 0) > 0, , drop = FALSE]
  
  # This may fail, if so, comment the line below and uncomment the above
  # 
  K1 <- buildKirchooffConditioningMatrixCaseAlphaEqualOne(graph) 
  
  n <- ncol(K1)
  K3 <- Matrix::Matrix(0, nrow(K1), 3*n, sparse = TRUE)
  K3[, seq(3, 3*n, by = 3)] <- K1
  
  n <- ncol(K2)
  K2WithColumnsExpanded <- Matrix::Matrix(0, nrow(K2), n + n/2, sparse = TRUE)
  K2WithColumnsExpanded[, as.vector(rbind(seq(1, n + n/2, by = 3),
                        seq(2, n + n/2, by = 3)))] <- K2

  return(rbind(K2WithColumnsExpanded, K3))
}


## -----------------------------------------------------------------------------
# Construct K directly, without reading or modifying graph$C or graph$CoB.
# Columns are (u, u', ..., u^(alpha-1)) at each edge end, ordered as
# start(edge 1), end(edge 1), start(edge 2), end(edge 2), ... .
buildKirchhoffConstraintMatrix <- function(graph, alpha) {
  if (!is.numeric(alpha) || is.complex(alpha) || length(alpha) != 1L ||
      is.na(alpha) || !(alpha %in% 1:3)) {
    stop("alpha must be one of 1, 2, or 3")
  }
  alpha <- as.integer(alpha)
  E <- graph$E
  nV <- graph$nV
  if (!is.numeric(nV) || is.complex(nV) || length(nV) != 1L || !is.finite(nV) ||
      nV < 0 || nV > .Machine$integer.max || nV != floor(nV)) {
    stop("graph$nV must be a nonnegative integer")
  }
  nV <- as.integer(nV)
  if (!is.matrix(E) || !is.numeric(E) || is.complex(E) || ncol(E) != 2L ||
      any(!is.finite(E)) || any(E != floor(E)) ||
      any(E < 1 | E > nV)) {
    stop("graph$E must be a two-column matrix of vertex indices in 1:graph$nV")
  }

  # Stable radix ordering groups incidences while retaining their endpoint
  # order within each vertex. A loop contributes two distinct incidences.
  endpoints <- as.integer(c(t(E)))
  ordered <- order(endpoints, method = "radix")
  left <- head(ordered, -1L)
  right <- tail(ordered, -1L)
  same_vertex <- endpoints[left] == endpoints[right]
  left <- left[same_vertex]
  right <- right[same_vertex]
  n_continuity <- length(left)
  continuity_rows <- rep(seq_len(n_continuity), 2L)
  continuity_values <- rep(c(1, -1), each = n_continuity)

  # Equality between consecutive incidences gives d_v - 1 independent
  # continuity rows at a vertex of degree d_v, with no rows at degree one.
  i <- continuity_rows
  j <- alpha * (c(left, right) - 1L) + 1L
  x <- continuity_values
  n_constraints <- n_continuity

  if (alpha >= 2L) {
    # Kirchhoff rows include degree-one vertices (Neumann conditions).
    # Isolated vertices contribute no rows because they have no edge ends.
    active_vertices <- which(tabulate(endpoints, nbins = nV) > 0L)
    vertex_rows <- integer(nV)
    vertex_rows[active_vertices] <- seq_along(active_vertices)
    i <- c(i, n_constraints + vertex_rows[endpoints])
    j <- c(j, alpha * (seq_along(endpoints) - 1L) + 2L)
    x <- c(x, rep(c(1, -1), times = nrow(E)))
    n_constraints <- n_constraints + length(active_vertices)
  }

  if (alpha == 3L) {
    # Even derivatives have the same orientation at both edge ends.
    i <- c(i, n_constraints + continuity_rows)
    j <- c(j, 3L * (c(left, right) - 1L) + 3L)
    x <- c(x, continuity_values)
    n_constraints <- n_constraints + n_continuity
  }

  return(Matrix::sparseMatrix(
    i = i, j = j, x = x,
    dims = c(n_constraints, alpha * length(endpoints))
  ))
}


## -----------------------------------------------------------------------------
buildConstraintMatrices <- function(graph) {
  if (is.null(graph$PtV)) {
    stop("graph$PtV is NULL, please run graph$observation_to_vertex() first")
  }

  # Rebuild alpha=2 explicitly: graph$C may contain a different alpha case.
  # This updates graph$C and graph$CoB, just as a direct buildC() call does.
  K1 <- buildKirchooffConditioningMatrixCaseAlphaEqualOne(graph)
  graph$buildC(alpha = 2, edge_constraint = TRUE)
  K2 <- graph$C
  CoB2 <- graph$CoB
  K3 <- buildKirchooffConditioningMatrixCaseAlphaEqualThree(graph)

  build_case <- function(K, alpha, CoB = NULL) {
    if (nrow(K) == 0L) {
      # No constraints (e.g. alpha=1 on a single interval).
      T <- Matrix::Diagonal(ncol(K))
      S <- numeric(0)
    } else {
      if (is.null(CoB)) {
        CoB <- MetricGraph:::c_basis2(K)
        # c_basis2 returns the basis in columns; use rows as in the theory.
        CoB$T <- t(CoB$T)
      }
      # graph$CoB from buildC() already uses the row-basis convention.
      T <- CoB$T
      S <- CoB$S
    }

    keep <- setdiff(seq_len(nrow(T)), seq_along(S))
    Tc <- T[keep, , drop = FALSE]
    indices <- indicesForOrderedVertices(graph, alpha = alpha)
    A <- t(Tc)[indices, , drop = FALSE]

    return(list(K = K, T = T, S = S, keep = keep,
                Tc = Tc, indices = indices, A = A))
  }

  return(list(
    alpha1 = build_case(K1, alpha = 1),
    alpha2 = build_case(K2, alpha = 2, CoB = CoB2),
    alpha3 = build_case(K3, alpha = 3)
  ))
}


## -----------------------------------------------------------------------------
# Read-only setup for all integer cases. No graph methods or cached
# constraint objects are used, and the result is returned rather than stored.
buildConstraintMatricesStandalone <- function(graph) {
  # Also validates the topology before using it to select endpoint values.
  K1 <- buildKirchhoffConstraintMatrix(graph, alpha = 1)
  K2 <- buildKirchhoffConstraintMatrix(graph, alpha = 2)
  K3 <- buildKirchhoffConstraintMatrix(graph, alpha = 3)

  vertices <- graph$PtV
  if (is.null(vertices)) {
    stop("graph$PtV must be initialized before building the vertex maps")
  }
  if (!is.numeric(vertices) || is.complex(vertices) ||
      !is.null(dim(vertices)) || any(!is.finite(vertices)) ||
      any(vertices != floor(vertices)) ||
      any(vertices < 1 | vertices > graph$nV)) {
    stop("graph$PtV must be a vector of vertex indices in 1:graph$nV")
  }

  # Match the existing vertex ordering: prefer a start endpoint and fall
  # back to an end endpoint. Compute the incidences once for all alphas.
  E <- graph$E
  start_edges <- match(vertices, E[, 1])
  endpoints <- 2L * start_edges - 1L
  use_end <- is.na(start_edges)
  endpoints[use_end] <- 2L * match(vertices[use_end], E[, 2])
  if (anyNA(endpoints)) {
    stop("Every vertex in graph$PtV must be incident to an edge")
  }

  build_case <- function(K, alpha) {
    if (nrow(K) == 0L) {
      T <- Matrix::Diagonal(ncol(K))
      S <- numeric(0)
    } else {
      CoB <- MetricGraph:::c_basis2(K)
      # The native routine returns basis columns; T uses basis rows.
      T <- t(CoB$T)
      S <- CoB$S
    }
    keep <- setdiff(seq_len(nrow(T)), seq_along(S))
    Tc <- T[keep, , drop = FALSE]
    indices <- alpha * (endpoints - 1L) + 1L
    A <- t(Tc)[indices, , drop = FALSE]

    return(list(K = K, T = T, S = S, keep = keep,
                Tc = Tc, indices = indices, A = A))
  }

  return(list(
    alpha1 = build_case(K1, alpha = 1),
    alpha2 = build_case(K2, alpha = 2),
    alpha3 = build_case(K3, alpha = 3)
  ))
}


## -----------------------------------------------------------------------------
buildMatrixAWhichMapsUToUv <- function(graph, alpha){
  edgeMatrix <- graph$E
  edgeMatrixFlattened <- c(t(edgeMatrix))
  firstVertexOccurrence <- !duplicated(edgeMatrixFlattened)
  verticesOrder <- edgeMatrixFlattened[firstVertexOccurrence]
  positionsOfOriginalVertices <- seq(1, alpha*2*graph$nE - 1, by = alpha)
  colIndicesOfNonZeroEntry <- positionsOfOriginalVertices[firstVertexOccurrence]
  A <- Matrix::sparseMatrix(
    i = seq_len(graph$nV),
    j = colIndicesOfNonZeroEntry,
    x = 1,
    dims = c(graph$nV, alpha*2*graph$nE)
  )
  return(list(A = A, 
              verticesOrder = verticesOrder, 
              colIndicesOfNonZeroEntry = colIndicesOfNonZeroEntry))
}



## -----------------------------------------------------------------------------
getsSmallCovarianceMatrices <- function(D_matrix,
                                        kappa,
                                        tau,
                                        sigma_e,
                                        y_e){
  
  # Pre-compute JointCovarianceMatrix of c(0,ell,\mathbf{t}_e) matrix
  # That is, JointCovarianceMatrix = [Sigma_{X_tX_t} & Sigma_{X_tY} \\ Sigma_{YX_t} & Sigma_{YY}]
  #  where Y = [u(0), u(ell)] and X_t = [u(t_1),...,u(t_{n_e})]

  JointCovarianceMatrix <- MetricGraph:::r_1(D_matrix, kappa = kappa, tau = tau)

  #covariance update see Art p.17
  E.ind <- c(1:2)
  Obs.ind <- -E.ind
  
  Sigma_YY <- JointCovarianceMatrix[E.ind, E.ind, drop = FALSE]
  Sigma_YXt_e <- JointCovarianceMatrix[E.ind, Obs.ind, drop = FALSE]
  Sigma_Xt_eXt_e <- JointCovarianceMatrix[Obs.ind, Obs.ind, drop = FALSE]
  Sigma_Xt_eY <- JointCovarianceMatrix[Obs.ind, E.ind, drop = FALSE]
  
  Se_te_transposed <- solve(Sigma_YY, Sigma_YXt_e)
  
  Sigma_e <- Sigma_Xt_eXt_e - Sigma_Xt_eY  %*% Se_te_transposed
  diag(Sigma_e) <- diag(Sigma_e) + sigma_e^2
  
  chol_Sigma_e <- base::chol(Sigma_e)

  Sigma_e_inverse_Se_te <- backsolve(chol_Sigma_e, forwardsolve(t(chol_Sigma_e), t(Se_te_transposed)))

  Sigma_e_inverse_y_e <- backsolve(chol_Sigma_e, forwardsolve(t(chol_Sigma_e), y_e))
  y_e_transposed_Sigma_e_inverse_y_e <- sum(y_e * Sigma_e_inverse_y_e)
  
  
  Se_te_transposed_Sigma_e_inverse_Se_te <- Se_te_transposed %*% Sigma_e_inverse_Se_te
  Se_te_transposed_Sigma_e_inverse_ye <- t(Sigma_e_inverse_Se_te) %*% y_e
  
  half_log_det_Sigma_e <- sum(log(diag(chol_Sigma_e)))
  
  return(list(Se_te_transposed_Sigma_e_inverse_Se_te = Se_te_transposed_Sigma_e_inverse_Se_te,
              Se_te_transposed_Sigma_e_inverse_ye = Se_te_transposed_Sigma_e_inverse_ye,
              y_e_transposed_Sigma_e_inverse_y_e = y_e_transposed_Sigma_e_inverse_y_e,
              half_log_det_Sigma_e = half_log_det_Sigma_e))
}


## -----------------------------------------------------------------------------
loglikelihoodForAlphaEqualOnePrecompute <- function(theta, 
                                                    graph, 
                                                    precomputeddata,
                                                    data_name = NULL, 
                                                    manual_y = NULL,
                                                    X_cov = NULL, 
                                                    repl, 
                                                    BC, 
                                                    parameterization = "spde") {
  sigma_e <- exp(theta[1])

  repl_vec <- graph$.__enclos_env__$private$data[[".group"]]

  if(is.null(repl)){
    repl <- unique(repl_vec)
  }

  if(parameterization == "matern"){
    kappa = sqrt(8 * 0.5) / exp(theta[3])
  } else{
    kappa = exp(theta[3])
  }

  reciprocal_tau <- exp(theta[2])

  Q.list <- spde_precision(kappa = kappa, tau = 1/reciprocal_tau, alpha = 1,
                           graph = graph, build = FALSE, BC = BC)

  Qv <- Matrix::sparseMatrix(i = Q.list$i, j = Q.list$j, x = Q.list$x, dims = Q.list$dims)
  chol_Qv <- Matrix::Cholesky(Qv, LDL = FALSE, perm = TRUE)
  half_log_det_Qv <- Matrix::determinant(chol_Qv, sqrt=TRUE)$modulus[1]

  #PtE <- graph$get_PtE()
  obs.edges <- precomputeddata$obs.edges

  i_ <- j_ <- x_ <- rep(0, 4 * length(obs.edges))

  if(is.null(repl)){
    u_repl <- unique(graph$.__enclos_env__$private$data[[".group"]])
  } else{
    u_repl <- unique(repl)
  }

  loglik <- 0

  half_log_det_Qp <- NULL
  numberOfObservations <- 0

  # Cache some values used in the loop
  nV <- nrow(graph$V)

  for(j in seq_along(u_repl)){
      curr_repl <- u_repl[j]
      repl_name <- paste0("repl_", curr_repl)

      loglik <- loglik + half_log_det_Qv # we add 0.5 * log|Qv| n_repl times
      count <- 0
      Qp_mu <- numeric(nV)

    for (i in seq_along(obs.edges)) {
      # Use pre-computed replicate indices
      e <- obs.edges[i]
      edge_name <- paste0("edge_", e)

      # Get data for this edge and replicate
      y_e <- precomputeddata$y[[repl_name]][[edge_name]]

      # Skip if no observations
      if(is.null(y_e) || length(y_e) == 0){
        next
      }

      numberOfObservations <- numberOfObservations + length(y_e) # update the counter of number of observations

      if(!is.null(X_cov)){
        n_cov <- ncol(X_cov)
        if(n_cov == 0){
          X_cov_repl <- 0
        } else{
          y_e <- y_e - as.vector(precomputeddata$x[[repl_name]][[edge_name]] %*% theta[4:(3+n_cov)])
        }
      }
      D_matrix <- precomputeddata$D_matrix[[repl_name]][[edge_name]]

      AUX <- getsSmallCovarianceMatrices(D_matrix = D_matrix,
                                         kappa = kappa, 
                                         tau = 1/reciprocal_tau, 
                                         sigma_e = sigma_e,
                                         y_e = y_e)
      # Se_te_transposed_Sigma_e_inverse_Se_te is of size 2\alpha x 2\alpha
      Se_te_transposed_Sigma_e_inverse_Se_te <- AUX$Se_te_transposed_Sigma_e_inverse_Se_te
      # Se_te_transposed_Sigma_e_inverse_ye is of size 2\alpha \times 1, for alpha = 1, is 2x1, one for each vertex connecting e
      Se_te_transposed_Sigma_e_inverse_ye <- AUX$Se_te_transposed_Sigma_e_inverse_ye
      y_e_transposed_Sigma_e_inverse_y_e <- AUX$y_e_transposed_Sigma_e_inverse_y_e
      half_log_det_Sigma_e <- AUX$half_log_det_Sigma_e

      loglik <- loglik - 0.5 * y_e_transposed_Sigma_e_inverse_y_e - half_log_det_Sigma_e
      
      # The above adds - 0.5 * y_e^\top \Sigma_e^{-1}y_e and - 0.5 * log|Sigma_e|
      
      # Note that Qp_mu is of size |V|\times 1, that is why for each edge, we directly update Qp_mu
      # using E, which contains the indices of the vertices for which the edge contributes to
      E <- graph$E[e, ]
      if (E[1] == E[2]) { # for loops
        # Pre-compute matrix product
        Qp_mu[E[1]] <- Qp_mu[E[1]] + sum(as.vector(Se_te_transposed_Sigma_e_inverse_ye))
        # This: Qp_mu[E[1]] <- Qp_mu[E[1]] is the update part, we only 
        i_[count + 1] <- E[1]
        j_[count + 1] <- E[1]
        x_[count + 1] <- sum(Se_te_transposed_Sigma_e_inverse_Se_te)
        count <- count + 1
      } else { # for non loops
        Qp_mu[E] <- Qp_mu[E] + as.vector(Se_te_transposed_Sigma_e_inverse_ye) 
        
        # This: Qp_mu[E] <- Qp_mu[E] is just the update part
        
        idx <- count + 1:4
        i_[idx] <- c(E[1], E[1], E[2], E[2])
        j_[idx] <- c(E[1], E[2], E[1], E[2])
        x_[idx] <- c(Se_te_transposed_Sigma_e_inverse_Se_te[1, 1], Se_te_transposed_Sigma_e_inverse_Se_te[1, 2],
                     Se_te_transposed_Sigma_e_inverse_Se_te[1, 2], Se_te_transposed_Sigma_e_inverse_Se_te[2, 2])
        count <- count + 4
      }

    }

    if(is.null(half_log_det_Qp)){ # This is to compute ONE time only, it assumes all replicates share the same locations
      i_ <- c(Q.list$i, i_[1:count])
      j_ <- c(Q.list$j, j_[1:count])
      x_ <- c(Q.list$x, x_[1:count])

      # Qp = Qv + sum D_e^\top S_e(t_e)^\top \Sigma_e^{-1}S_e(t_e)D_e
      Qp <- Matrix::sparseMatrix(i = i_, j = j_, x = x_, dims = Q.list$dims) 

      chol_Qp <- Matrix::Cholesky(Qp, LDL = FALSE, perm = TRUE) # This does Qp = P^\top L L^\top P

      half_log_det_Qp <- Matrix::determinant(chol_Qp, sqrt=TRUE)$modulus[1]
    }

    loglik <- loglik - half_log_det_Qp # adds 0.5 * log|Qp| n_repl times

    v <- c(as.matrix(Matrix::solve(chol_Qp, Matrix::solve(chol_Qp, Qp_mu, system = "P"), system = "L"))) # This L^{-1}P Qp mu

    loglik <- loglik + 
      0.5  * t(v) %*% v - # This is 0.5 * mu^\top Qp P^\top L^{-\top} L^{-1}P Qp mu = 0.5 * mu^\top Qp Qp^{-1} Qp mu = 0.5 * mu^\top Qp mu
      0.5 * numberOfObservations * log(2*pi)
  }

  return(loglik[1])
}



## -----------------------------------------------------------------------------
loglikelihoodForAlphaEqualTwoPrecompute <- function(theta, 
                                                    precomputed_data, 
                                                    BC = 1, 
                                                    parameterization = "matern") {
  # Extract parameters
  sigma_e <- exp(theta[1])
  reciprocal_tau <- exp(theta[2])
  if(parameterization == "matern"){
    kappa = sqrt(8 * 1.5) / exp(theta[3])
  } else{
    kappa = exp(theta[3])
  }

  # Build Q matrix once
  Q <- spde_precision(kappa = kappa, tau = 1/reciprocal_tau,
                     alpha = 2, graph = precomputed_data$graph, BC=BC)

  R <- Matrix::Cholesky(forceSymmetric(precomputed_data$Tc%*%Q%*%t(precomputed_data$Tc)),
                       LDL = FALSE, perm = TRUE)

  # Get determinant once
  loglik <- 0
  det_R <- Matrix::determinant(R, sqrt=TRUE)$modulus[1]
  det_R_count <- NULL

  # Creating a large pre-allocated array for all potential entries
  total_max_entries <- 16 * length(precomputed_data$obs.edges)
  all_i <- all_j <- all_x <- numeric(total_max_entries)
  all_count <- 0

  n_obs_total <- 0

  # Process each replicate
  for(i in seq_along(precomputed_data$u_repl)) {
    curr_repl <- precomputed_data$u_repl[i]
    repl_name <- paste0("repl_", curr_repl)

    loglik <- loglik + det_R

    # Pre-allocate with exact size needed
    Qpmu <- numeric(4 * precomputed_data$n_edges)

    # Process each edge
    for(j in seq_along(precomputed_data$obs.edges)) {
      e <- precomputed_data$obs.edges[j]
      edge_name <- paste0("edge_", e)

      # Get data for this edge
      y_i <- precomputed_data$y_data[[repl_name]][[edge_name]]

      # Skip if no observations
      if(is.null(y_i) || length(y_i) == 0) {
        next
      }

      # Count observations for log determinant term
      n_obs_total <- n_obs_total + length(y_i)

      # Handle covariates if present
      if(precomputed_data$n_cov > 0) {
        X_cov_e <- precomputed_data$x_data[[repl_name]][[edge_name]]
        n_cov <- ncol(X_cov_e)
        if(n_cov > 0){
          y_i <- y_i - as.vector(X_cov_e %*% theta[4:(3+n_cov)])
        }
      }

      # Get precomputed distance data
      t <- precomputed_data$t_data[[repl_name]][[edge_name]]
      D <- precomputed_data$D_data[[repl_name]][[edge_name]]

      # Pre-allocate matrix
      n_pts <- length(t)
      S <- matrix(0, n_pts + 2, n_pts + 2)

      # Compute all submatrices
      d.index <- c(1,2)
      S[-d.index, -d.index] <- r_2(D, kappa = kappa,
                                  tau = 1/reciprocal_tau, deriv = 0)
      S[d.index, d.index] <- -r_2(as.matrix(dist(c(0,precomputed_data$edge_lengths[e]))),
                                 kappa = kappa, tau = 1/reciprocal_tau,
                                 deriv = 2)
      S[d.index, -d.index] <- -r_2(D[1:2,], kappa = kappa,
                                 tau = 1/reciprocal_tau, deriv = 1)
      S[-d.index, d.index] <- t(S[d.index, -d.index])

      # Covariance updates
      E.ind <- c(1:4)
      Obs.ind <- -E.ind
      Bt <- solve(S[E.ind, E.ind], S[E.ind, Obs.ind, drop = FALSE])
      Sigma_i <- S[Obs.ind,Obs.ind] - S[Obs.ind, E.ind] %*% Bt
      diag(Sigma_i) <- diag(Sigma_i) + sigma_e^2

      # Cache Cholesky decomposition
      R_i <- base::chol(Sigma_i)

      # Sigma_iB <- backsolve(R_i, forwardsolve(t(R_i), t(Bt)))
      Sigma_iB <- solve(R_i, forwardsolve(t(R_i), t(Bt)))

      BtSinvB <- Bt %*% Sigma_iB

      E <- precomputed_data$graph$E[e, ]
      if (E[1] == E[2]) {
        warning("Circle not implemented")
      }

      BtSinvB <- BtSinvB[c(3,1,4,2), c(3,1,4,2)]
      Qpmu[4 * (e - 1) + 1:4] <- Qpmu[4 * (e - 1) + 1:4] +
        (t(Sigma_iB) %*% y_i)[c(3, 1, 4, 2)]

      # Efficiently add precision matrix entries - use direct indexing instead of loop
      # This is more efficient than using expand.grid in a loop
      idx <- seq(all_count + 1, all_count + 16)

      # Lower edge u diagonal
      all_i[idx[1]] <- 4 * (e - 1) + 1
      all_j[idx[1]] <- 4 * (e - 1) + 1
      all_x[idx[1]] <- BtSinvB[1, 1]

      # Lower edge u' diagonal
      all_i[idx[2]] <- 4 * (e - 1) + 2
      all_j[idx[2]] <- 4 * (e - 1) + 2
      all_x[idx[2]] <- BtSinvB[2, 2]

      # Upper edge u diagonal
      all_i[idx[3]] <- 4 * (e - 1) + 3
      all_j[idx[3]] <- 4 * (e - 1) + 3
      all_x[idx[3]] <- BtSinvB[3, 3]

      # Upper edge u' diagonal
      all_i[idx[4]] <- 4 * (e - 1) + 4
      all_j[idx[4]] <- 4 * (e - 1) + 4
      all_x[idx[4]] <- BtSinvB[4, 4]

      # Lower edge (u, u')
      all_i[idx[5]] <- 4 * (e - 1) + 1
      all_j[idx[5]] <- 4 * (e - 1) + 2
      all_x[idx[5]] <- BtSinvB[1, 2]

      all_i[idx[6]] <- 4 * (e - 1) + 2
      all_j[idx[6]] <- 4 * (e - 1) + 1
      all_x[idx[6]] <- BtSinvB[1, 2]

      # Upper edge (u, u')
      all_i[idx[7]] <- 4 * (e - 1) + 3
      all_j[idx[7]] <- 4 * (e - 1) + 4
      all_x[idx[7]] <- BtSinvB[3, 4]

      all_i[idx[8]] <- 4 * (e - 1) + 4
      all_j[idx[8]] <- 4 * (e - 1) + 3
      all_x[idx[8]] <- BtSinvB[3, 4]

      # Lower u, upper u
      all_i[idx[9]] <- 4 * (e - 1) + 1
      all_j[idx[9]] <- 4 * (e - 1) + 3
      all_x[idx[9]] <- BtSinvB[1, 3]

      all_i[idx[10]] <- 4 * (e - 1) + 3
      all_j[idx[10]] <- 4 * (e - 1) + 1
      all_x[idx[10]] <- BtSinvB[1, 3]

      # Lower u, upper u'
      all_i[idx[11]] <- 4 * (e - 1) + 1
      all_j[idx[11]] <- 4 * (e - 1) + 4
      all_x[idx[11]] <- BtSinvB[1, 4]

      all_i[idx[12]] <- 4 * (e - 1) + 4
      all_j[idx[12]] <- 4 * (e - 1) + 1
      all_x[idx[12]] <- BtSinvB[1, 4]

      # Lower u', upper u
      all_i[idx[13]] <- 4 * (e - 1) + 2
      all_j[idx[13]] <- 4 * (e - 1) + 3
      all_x[idx[13]] <- BtSinvB[2, 3]

      all_i[idx[14]] <- 4 * (e - 1) + 3
      all_j[idx[14]] <- 4 * (e - 1) + 2
      all_x[idx[14]] <- BtSinvB[2, 3]

      # Lower u', upper u'
      all_i[idx[15]] <- 4 * (e - 1) + 2
      all_j[idx[15]] <- 4 * (e - 1) + 4
      all_x[idx[15]] <- BtSinvB[2, 4]

      all_i[idx[16]] <- 4 * (e - 1) + 4
      all_j[idx[16]] <- 4 * (e - 1) + 2
      all_x[idx[16]] <- BtSinvB[2, 4]

      all_count <- all_count + 16

      # Compute quadratic form directly with Cholesky
      v_i <- backsolve(R_i, forwardsolve(t(R_i), y_i))
      quad_form <- sum(y_i * v_i)

      # Update log likelihood
      loglik <- loglik - 0.5 * quad_form - sum(log(diag(R_i)))
    }
  }

  # Build sparse matrix just once after collecting all entries
  if(all_count > 0) {
    BtSB <- Matrix::sparseMatrix(i = all_i[1:all_count],
                               j = all_j[1:all_count],
                               x = all_x[1:all_count],
                               dims = dim(Q))
    Qp <- Q + BtSB
    Qp <- precomputed_data$Tc %*% Qp %*% t(precomputed_data$Tc)
    R_count <- Matrix::Cholesky(forceSymmetric(Qp), LDL = FALSE, perm = TRUE)
    det_R_count <- Matrix::determinant(R_count, sqrt=TRUE)$modulus[1]

    for(i in seq_along(precomputed_data$u_repl)) {
      curr_repl <- precomputed_data$u_repl[i]
      repl_name <- paste0("repl_", curr_repl)

      loglik <- loglik - det_R_count

      v <- c(as.matrix(Matrix::solve(R_count, Matrix::solve(R_count, precomputed_data$Tc%*%Qpmu, system = 'P'),
                                     system='L')))

      loglik <- loglik + 0.5 * t(v) %*% v
    }
  }

  # Add constant term
  loglik <- loglik - 0.5 * n_obs_total * log(2 * pi)

  return(as.numeric(loglik))
}



## -----------------------------------------------------------------------------
# This was just updated
myggsave <- function(plot,
                     width = 9.22,
                     height = 7.05,
                     use_mathpazo = TRUE) {
  
  dir_to_save <- here::here("data_files/tikzpic")
  obj_name <- deparse(substitute(plot))
  
  # --- Filename suffix ---
  suffix <- if (use_mathpazo) "_with_mathpazo" else ""
  
  tex_name <- file.path(dir_to_save, paste0(obj_name, suffix, ".tex"))
  pdf_name <- file.path(dir_to_save, paste0(obj_name, suffix, ".pdf"))
  png_name <- file.path(dir_to_save, paste0(obj_name, suffix, ".png"))
  
  # Create directory if needed
  if (!dir.exists(dir_to_save)) dir.create(dir_to_save, recursive = TRUE)

  # --- TikZ + LaTeX options ---
  tikz_packages <- c(
    "\\usepackage{tikz}",
    "\\usetikzlibrary{calc}",
    "\\usepackage[T1]{fontenc}"
  )
  
  if (use_mathpazo) {
    tikz_packages <- c(tikz_packages, "\\usepackage[sc]{mathpazo}")
  }

  options(
    tikzDocumentDeclaration = "\\documentclass[tikz,border=0pt]{standalone}",
    tikzLatexPackages = tikz_packages
  )

  # Save TikZ plot
  tikzDevice::tikz(tex_name, standAlone = TRUE, width = width, height = height)
  print(plot)
  dev.off()
  
  # Compile to PDF
  system(
    paste0("pdflatex -output-directory=", dir_to_save, " ", tex_name),
    ignore.stdout = TRUE,
    ignore.stderr = TRUE
  )
  
  # --- Convert PDF to PNG (ImageMagick, no trimming) ---
  cmd <- paste(
    "convert -density 400",
    shQuote(pdf_name),
    shQuote(png_name)
  )
  
  system(cmd, ignore.stdout = TRUE, ignore.stderr = TRUE)
  
  if (!file.exists(png_name)) {
    stop("PNG conversion failed. Likely ImageMagick PDF policy restriction.")
  }
  
  # --- Clean auxiliary files ---
  aux_ext <- c(".aux", ".log", ".tex")
  for (ext in aux_ext) {
    f <- file.path(dir_to_save, paste0(obj_name, suffix, ext))
    if (file.exists(f)) file.remove(f)
  }
  
  ras_files <- list.files(
    dir_to_save,
    pattern = paste0(obj_name, suffix, "_ras[0-9]+\\.png$"),
    full.names = TRUE
  )
  if (length(ras_files) > 0) file.remove(ras_files)
  
  # --- Copy PNG to presentation folder ---
  pres_dir <- path.expand("~/Desktop/leninPresentations/data_files")
  if (!dir.exists(pres_dir)) dir.create(pres_dir, recursive = TRUE)
  
  pres_png <- file.path(pres_dir, basename(png_name))
  file.copy(png_name, pres_png, overwrite = TRUE)
  
  # --- Output ---
  cat("PDF saved at:", pdf_name, "\n",
      "PNG saved at:", png_name, "\n",
      "PNG copied to:", pres_png, "\n")
}


## -----------------------------------------------------------------------------
save_dual_for_presentation <- function(obj) {
  obj_name <- deparse(substitute(obj))
  filename <- paste0(obj_name, ".RData")
  
  path1 <- here::here("data_files", filename)
  path2 <- file.path("~", "Desktop", "leninPresentations", "data_files", filename)
  
  e <- new.env()
  assign(obj_name, obj, envir = e)
  
  save(list = obj_name, file = path1, envir = e)
  save(list = obj_name, file = path2, envir = e)
  
  cat("Saved file in:\n",
      " -", path1, "\n",
      " -", path2, "\n")
}


## -----------------------------------------------------------------------------
save_plotly_figure_fixed <- function(fig,
                                     dpi = 600,
                                     scale = 2,
                                     viewer_change = 1) {
  
  folder <- here::here("data_files/plotlypdf")
  
  if (!dir.exists(folder)) {
    dir.create(folder, recursive = TRUE)
  }
  
  fig_name <- deparse(substitute(fig))
  
  file_name_pdf <- file.path(folder, paste0(fig_name, ".pdf"))
  file_name_png <- file.path(folder, paste0(fig_name, ".png"))
  
 
  # ---- CAMERA (correct Plotly location) ----
  cam <- fig$x$layoutAttrs[[1]]$scene$camera

  if (!is.null(cam)) {
  
  eye <- cam$eye
  center <- cam$center
  
  if (is.null(eye)) eye <- list(x = 1, y = 1, z = 1)
  if (is.null(center)) center <- list(x = 0, y = 0, z = 0)
  
  # vector center -> eye
  vx <- eye$x - center$x
  vy <- eye$y - center$y
  vz <- eye$z - center$z
  
  # norm (distance from center)
    norm_v <- sqrt(vx^2 + vy^2 + vz^2)
    
    if (norm_v > 0) {
    
    fig$x$layoutAttrs[[1]]$scene$camera$eye <- list(
      x = center$x + vx * viewer_change,
      y = center$y + vy * viewer_change,
      z = center$z + vz * viewer_change
    )
  }
}
  
  # Save PDF
  plotly::save_image(
    fig,
    file_name_pdf,
    width = NULL,
    height = NULL,
    scale = scale
  )
  
  # Convert PDF to PNG
  cmd <- paste(
    "convert -density", dpi,
    "-background white -trim +repage",
    "-bordercolor white -border 10",
    shQuote(file_name_pdf),
    shQuote(file_name_png)
  )
  
  system(cmd, ignore.stdout = TRUE, ignore.stderr = TRUE)
  
  # Copy to presentation folder
  pres_dir <- path.expand("~/Desktop/leninPresentations/data_files")
  if (!dir.exists(pres_dir)) dir.create(pres_dir, recursive = TRUE)
  
  pres_png <- file.path(pres_dir, basename(file_name_png))
  pres_pdf <- file.path(pres_dir, basename(file_name_pdf))
  
  file.copy(file_name_png, pres_png, overwrite = TRUE)
  file.copy(file_name_pdf, pres_pdf, overwrite = TRUE)
  
  cat(
    "Files saved:\n",
    "  PDF:", file_name_pdf, "\n",
    "  PNG:", file_name_png, "\n",
    "  PDF copied to:", pres_pdf, "\n",
    "  PNG copied to:", pres_png, "\n",
    "  viewer change:", viewer_change, "\n"
  )
}



## -----------------------------------------------------------------------------
# function to combine
combine_pngs_with_gap <- function(png_files, output_file, gap = 20) {
  
  pres_dir <- path.expand("~/Desktop/leninPresentations/data_files")
  
  if (!dir.exists(pres_dir)) {
    dir.create(pres_dir, recursive = TRUE)
  }
  
  # build sequence: img spacer img spacer img
  parts <- c()
  
  for (i in seq_along(png_files)) {
    parts <- c(parts, shQuote(png_files[i]))
    
    if (i < length(png_files)) {
      parts <- c(parts, sprintf("\\( -size %dx1 xc:white \\)", gap))
    }
  }
  
  cmd <- paste(
    "convert",
    paste(parts, collapse = " "),
    "+append",
    shQuote(output_file)
  )
  
  system(cmd, ignore.stdout = TRUE, ignore.stderr = TRUE)
  
  # copy to presentation folder
  copied_file <- file.path(pres_dir, basename(output_file))
  file.copy(output_file, copied_file, overwrite = TRUE)
  
  cat(
    "Image created at:\n  ", output_file,
    "\nCopied to:\n  ", copied_file, "\n"
  )
}


## -----------------------------------------------------------------------------
# Function to order the vertices for plotting
plotting.order <- function(v, graph){
  edge_number <- graph$mesh$VtE[, 1]
  pos <- sum(edge_number == 1)+1
  return(c(v[1], v[3:pos], v[2], v[(pos+1):length(v)], v[2]))
}


## -----------------------------------------------------------------------------
# Function to set the scene for 3D plots
global.scene.setter <- function(x_range, y_range, z_range, z_aspectratio = 4) {
  
  return(list(xaxis = list(title = "x", range = x_range),
              yaxis = list(title = "y", range = y_range),
              zaxis = list(title = "z", range = z_range),
              aspectratio = list(x = 2*(1+2/pi), 
                                 y = 2*(2/pi), 
                                 z = z_aspectratio*(2/pi)),
              camera = list(eye = list(x = (1+2/pi)/2, 
                                       y = 4, 
                                       z = 2),
                            center = list(x = (1+2/pi)/2, 
                                          y = 0, 
                                          z = 0))))
}


## -----------------------------------------------------------------------------
# Function to plot a single 3D line for 
graph.plotter.3d.single <- function(graph, U_true, time_seq) {
  x <- graph$mesh$V[, 1]; y <- graph$mesh$V[, 2]
  x <- plotting.order(x, graph); y <- plotting.order(y, graph)

  U_true <- apply(U_true, 2, plotting.order, graph = graph)
  n_times <- length(time_seq)
  
  x_range <- range(x); y_range <- range(y); z_range <- range(U_true)
  z_range[1] <- z_range[1] - 10^-6
  viridis_colors <- viridisLite::viridis(100)
  
  # Normalize time_seq
  time_normalized <- (time_seq - min(time_seq)) / (max(time_seq) - min(time_seq))
  #greens <- colorRampPalette(c("palegreen", "darkgreen"))(n_times)
  greens <- colorRampPalette(c(viridis_colors[1], viridis_colors[50],  viridis_colors[100]))(n_times)
  # Accurate colorscales
  colorscale_greens <- Map(function(t, col) list(t, col), time_normalized, greens)
  
  p <- plot_ly()
  
  # Add the 3D lines with fading green color
  for (i in seq_len(n_times)) {
    z <- U_true[, i]
    
    p <- add_trace(
      p,
      type = "scatter3d",
      mode = "lines",
      x = x,
      y = y,
      z = z,
      line = list(color = greens[i], width = 2),
      showlegend = FALSE,
      scene = "scene"
    )
  }
  p <- p %>%
    add_trace(x = x, y = y, z = rep(0, length(x)),
              type = "scatter3d", mode = "lines",
              line = list(color = "black", width = 5),
              name = "Graph", showlegend = FALSE)
  # Add dummy heatmap to show colorbar (not part of scene)
  p <- add_trace(
    p,
    type = "heatmap",
    z = matrix(time_seq, nrow = 1),
    showscale = TRUE,
    colorscale = colorscale_greens,
    colorbar = list(
    title = list(font = list(size = 12, color = "black"), text = "Time", side = "top"),
    len = 0.9,         # height (0 to 1)
    thickness = 15,     # width in pixels
    x = 1.02,           # shift it slightly right of the plot
    xanchor = "left",
    y = 0.5,
    yanchor = "middle"),
    x = matrix(time_seq, nrow = 1),
    y = matrix(1, nrow = 1),
    hoverinfo = "skip",
    opacity = 0
  )
  
  p <- layout(p,
              scene = global.scene.setter(x_range, y_range, z_range),
              xaxis = list(visible = FALSE),
              yaxis = list(visible = FALSE)
  )
  
  return(p)
}


## -----------------------------------------------------------------------------
# Function to plot the 3D comparison of U_true and U_approx

# some
graph.plotter.3d.comparer <- function(graph, U_true, U_approx, time_seq, legend_title, true_text, approx_text, log_z = FALSE) {
  x <- graph$mesh$V[, 1]; y <- graph$mesh$V[, 2]
  vertexxx <- data.frame(x = x[1:2], y = y[1:2])
  x <- plotting.order(x, graph); y <- plotting.order(y, graph)

  U_true <- apply(U_true, 2, plotting.order, graph = graph)
  U_approx <- apply(U_approx, 2, plotting.order, graph = graph)
  n_times <- length(time_seq)
  
  row_max <- apply(cbind(U_true, U_approx), 1, max)
  
  x_range <- range(x); y_range <- range(y); z_range <- range(c(U_true, U_approx))
  
  # Normalize time_seq
  time_normalized <- (time_seq - min(time_seq)) / (max(time_seq) - min(time_seq))
  blues <- colorRampPalette(c("lightblue", "blue"))(n_times)
  reds <- colorRampPalette(c("mistyrose", "red"))(n_times)
  
  # Accurate colorscales
  colorscale_greens <- Map(function(t, col) list(t, col), time_normalized, blues)
  colorscale_reds <- Map(function(t, col) list(t, col), time_normalized, reds)
  
  
  z_aspectratio <- 4
  p <- plot_ly() %>% config(mathjax = 'cdn') 
  
  # # Static black graph structure
  # p <- p %>%
  #   add_trace(x = x, y = y, z = rep(0, length(x)),
  #             type = "scatter3d", mode = "lines",
  #             line = list(color = "black", width = 4),
  #             name = "Graph", showlegend = FALSE)
  
  # U_true traces (green)
  for (i in seq_len(n_times)) {
    z <- U_true[, i]
    p <- add_trace(
      p,
      type = "scatter3d",
      mode = "lines",
      x = x, y = y, z = z,
      line = list(color = blues[i], width = 7),
      showlegend = FALSE,
      scene = "scene"
    )
  }
  
  # U_approx traces (dashed red)
  for (i in seq_len(n_times)) {
    z <- U_approx[, i]
    p <- add_trace(
      p,
      type = "scatter3d",
      mode = "lines",
      x = x, y = y, z = z,
      line = list(color = reds[i], width = 7),#, dash = "dot"),
      showlegend = FALSE,
      scene = "scene"
    )
  }
  

# Dummy red colorbar (Approx) – no ticks
  p <- add_trace(
    p,
    type = "heatmap",
    z = matrix(time_seq, nrow = 1),
    showscale = TRUE,
    colorscale = colorscale_reds,
    colorbar = list(
      title = list(font = list(size = 30, color = "black"), text = legend_title, side = "top"),
      len = 0.9,
      thickness = 30,
      tickfont = list(size = 26),   # <-- THIS controls tick numbers
      tickvals = time_seq,
      ticktext = round(time_seq, 2),
      
      ticklen = 10,        # ← increase length of the little lines
  
      x = 1.05,
      xanchor = "left",
      y = 0.5,
      yanchor = "middle"
    ),
    x = matrix(time_seq, nrow = 1),
    y = matrix(1, nrow = 1),
    hoverinfo = "skip",
    opacity = 0
  )

  # Dummy green colorbar (True) – with ticks
  p <- add_trace(
    p,
    type = "heatmap",
    z = matrix(time_seq, nrow = 1),
    showscale = TRUE,
    colorscale = colorscale_greens,
    colorbar = list(
      title = list(font = list(size = 30, color = "white"), text = legend_title, side = "top"),
      len = 0.9,
      thickness = 30,
      x = 1.02,
      xanchor = "left",
      y = 0.5,
      yanchor = "middle",
      tickvals = NULL,   # hide tick values
      ticktext = NULL,
      ticks = ""         # also hides tick marks
    ),
    x = matrix(time_seq, nrow = 1),
    y = matrix(1, nrow = 1),
    hoverinfo = "skip",
    opacity = 0
  )

  # p <- p %>%
  #   add_trace(x = x, y = y, z = rep(0, length(x)),
  #             type = "scatter3d", mode = "lines",
  #             line = list(color = "black", width = 4),
  #             name = "Graph", showlegend = FALSE)
  # 
  # 
z_graph <- if (log_z) min(z_range[z_range > 0]) * 0.5 else 0#min(z_range)

vertexxx <- vertexxx %>% mutate(z = rep(z_graph, 2))

p <- p %>%
  add_trace(
    x = x, y = y, z = rep(z_graph, length(x)),
    type = "scatter3d",
    mode = "lines",
    line = list(color = "black", width = 7),
    name = "Graph",
    showlegend = FALSE
  ) %>%
  add_trace(data = vertexxx, 
            x = ~x, y = ~y, z = ~z, 
            type = "scatter3d", 
            mode = "markers", 
            marker = list(color = "black", size = 7), 
            name = "vertex", showlegend = FALSE) %>%
add_trace(x = rep(x, each = 3), 
            y = rep(y, each = 3),
            z = unlist(lapply(row_max, function(zj) c(z_graph, zj, NA))),
            type = "scatter3d", 
            mode = "lines", 
            line = list(color = "gray", width = 0.5),
            name = "support", 
            showlegend = FALSE) 

p <- p %>% 
  layout(
  font = list(family = "URW Palladio L"),
  scene = list(
    xaxis = list(title = list(text = latex2exp::TeX("x"), font = list(color = "gray", size = 30)),  
                           tickfont = list(color = "gray", size = 18),  range = x_range),
    yaxis = list(title = list(text = "y", font = list(color = "gray", size = 30)),  
                           tickfont = list(color = "gray", size = 18), range = y_range),
    zaxis = list(
      title = list(text = "z (log10 scale)", font = list(color = "gray", size = 30)),  
                           tickfont = list(color = "gray", size = 18),
      tickformat = ".0e",
      #range = z_range,
      type = if (log_z) "log" else "linear"   # <-- THIS is the fix
    ),
    aspectratio = list(
      x = 2*(1+2/pi), 
      y = 2*(2/pi), 
      z = z_aspectratio*(2/pi)
    ),
    camera = list(
      eye = list(
        x = (1+2/pi)/2, 
        y = 4, 
        z = 2
      ),
      center = list(
        x = (1+2/pi)/2, 
        y = 0, 
        z = 0
      )
    )
  ),
  xaxis = list(visible = FALSE),
  yaxis = list(visible = FALSE),
  annotations = list(
    list(
      text = true_text,
      x = 1.052,
      y = 0.5,
      xref = "paper",
      yref = "paper",
      showarrow = FALSE,
      font = list(size = 40, color = "black"),
      textangle = -90
    ),
    list(
      text = approx_text,
      x = 1.085,
      y = 0.5,
      xref = "paper",
      yref = "paper",
      showarrow = FALSE,
      font = list(size = 40, color = "black"),
      textangle = -90
    )
  )
)

  
  return(p)
}


## -----------------------------------------------------------------------------
plotting.order <- function(v, graph){
  edge_number <- graph$mesh$VtE[, 1]
  pos <- sum(edge_number == 1)+1
  return(c(v[1], v[3:pos], v[2], v[(pos+1):length(v)], v[2]))
}


graph.plotter.3d <- function(graph, time_seq, frame_val_to_display, U_list, log_z = FALSE) {
  U_names <- names(U_list) 
  # Spatial coordinates
  x <- plotting.order(graph$mesh$V[, 1], graph)
  y <- plotting.order(graph$mesh$V[, 2], graph)
  weights <- graph$mesh$weights

  # Apply plotting.order to each U
  U_list <- lapply(U_list, function(U) apply(U, 2, plotting.order, graph = graph))
  n_vars <- length(U_list)
  
  # Set axis ranges
  z_range <- range(unlist(U_list)) #; z_range <- c(-0.0001, z_range[2])
  x_range <- range(x)
  y_range <- range(y)
  
  z_graph <- if (log_z) min(z_range[z_range > 0]) * 0.5 else 0#min(z_range)

  z_aspectratio = 4
  
  # Create plot_data frame with time and position replicated
  n_time <- ncol(U_list[[1]])
  base_data <- data.frame(
    x = rep(x, times = n_time),
    y = rep(y, times = n_time),
    the_graph = z_graph,
    frame = rep(time_seq, each = length(x))
  )

  # Add U columns to plot_data
  for (i in seq_along(U_list)) {
    base_data[[paste0("u", i)]] <- as.vector(U_list[[i]])
  }
  

  plot_data <- base_data

  # Generate vertical lines
  vertical_lines_list <- lapply(seq_along(U_list), function(i) {
    do.call(rbind, lapply(time_seq, function(t) {
      idx <- which(plot_data$frame == t)
      z_vals <- plot_data[[paste0("u", i)]][idx]
      data.frame(
        x = rep(plot_data$x[idx], each = 3),
        y = rep(plot_data$y[idx], each = 3),
        z = as.vector(t(cbind(z_graph, z_vals, NA))),
        frame = rep(t, each = length(idx) * 3)
      )
    }))
  })


  # Create plot
  p <- plot_ly(plot_data, frame = ~frame) %>%
    add_trace(x = ~x, y = ~y, z = ~the_graph, type = "scatter3d", mode = "lines",
              name = "", showlegend = FALSE,
              line = list(color = "black", width = 3))

  if (n_vars == 2) {
    colors <- RColorBrewer::brewer.pal(min(n_vars, 8), "Set1") 
    } else {
    colors <- rev(viridisLite::viridis(n_vars)) 
  }
  # RColorBrewer::brewer.pal(min(n_vars, 8), "Set1")
  for (i in seq_along(U_list)) {
    p <- add_trace(p,
      x = ~x, y = ~y, z = as.formula(paste0("~u", i)),
      type = "scatter3d", mode = "lines", name = U_names[i],
      line = list(color = colors[i], width = 3))
  }

  # Add vertical lines
  for (i in seq_along(vertical_lines_list)) {
    p <- add_trace(p,
      data = vertical_lines_list[[i]],
      x = ~x, y = ~y, z = ~z, frame = ~frame,
      type = "scatter3d", mode = "lines",
      line = list(color = "gray", width = 0.5),
      name = "Vertical lines",
      showlegend = FALSE)
  }
  frame_name <- deparse(substitute(frame_val_to_display))
  # Layout and animation controls
  p <- p %>%
    layout(
      scene = list(
        xaxis = list(title = "x", range = x_range),
              yaxis = list(title = "y", range = y_range),
              zaxis = list(title = "z (log10 scale)", 
                           #range = z_range,
                           tickformat = ".0e",
                           type = if (log_z) "log" else "linear"   # <-- THIS is the fix
      ),
              aspectratio = list(x = 2*(1+2/pi), 
                                 y = 2*(2/pi), 
                                 z = z_aspectratio*(2/pi)),
              camera = list(eye = list(x = (1+2/pi)/2, 
                                       y = 4, 
                                       z = 2),
                            center = list(x = (1+2/pi)/2, 
                                          y = 0, 
                                          z = 0))
      ),
      updatemenus = list(list(type = "buttons", showactive = FALSE,
                              buttons = list(
                                list(label = "Play", method = "animate",
                                     args = list(NULL, list(frame = list(duration = 2000 / length(time_seq), redraw = TRUE), fromcurrent = TRUE))),
                                list(label = "Pause", method = "animate",
                                     args = list(NULL, list(mode = "immediate", frame = list(duration = 0), redraw = FALSE)))
                              )
      )),
      title = paste0(frame_name,": ", formatC(frame_val_to_display[1], format = "f", digits = 8))
    ) %>%
    plotly_build()

  for (i in seq_along(p$x$frames)) {
    p$x$frames[[i]]$layout <- list(title = paste0(frame_name,": ", formatC(frame_val_to_display[i], format = "f", digits = 8)))
  }

  return(p)
}

