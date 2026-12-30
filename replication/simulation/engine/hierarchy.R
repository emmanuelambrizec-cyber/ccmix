## Parent-function hierarchy on a dissimilarity matrix and the induced partitions (Section 4).
fnPadresCentral <- function(D) {
  
  n <- dim(D)[1]
  
  if (dim(D)[1] != dim(D)[2]) {
    stop("D must be a square distance matrix.")
  }
  
  # Reconstruct the full symmetric distance matrix from the upper triangular part.
  Dcomp <- matrix(0, nrow = n, ncol = n)
  Dcomp[upper.tri(Dcomp)] <- D[upper.tri(D)]
  Dcomp <- Dcomp + t(Dcomp)
  diag(Dcomp) <- 0
  
  Padres <- data.frame(
    indHijo   = n:1,
    indOrigen = NA_integer_,
    Padre     = NA_integer_,
    distancia = NA_real_
  )
  
  activos <- seq_len(n)
  
  for (cont in 1:(n - 1)) {
    
    Dact <- Dcomp[activos, activos, drop = FALSE]
    
    # Find the closest active pair.
    Dtmp <- Dact
    Dtmp[lower.tri(Dtmp, diag = TRUE)] <- Inf
    
    min_dist <- min(Dtmp)
    candidatos <- which(Dtmp == min_dist, arr.ind = TRUE)
    
    # Active-set centrality: total distance to all currently active points.
    suma_dist <- rowSums(Dact)
    
    # If several pairs have the same minimum distance, choose the pair
    # with the smallest combined active-set centrality.
    if (nrow(candidatos) > 1) {
      score_par <- suma_dist[candidatos[, 1]] + suma_dist[candidatos[, 2]]
      ind_par <- which(score_par == min(score_par))[1]
    } else {
      ind_par <- 1
    }
    
    pos1 <- candidatos[ind_par, 1]
    pos2 <- candidatos[ind_par, 2]
    
    punto1 <- activos[pos1]
    punto2 <- activos[pos2]
    
    s1 <- suma_dist[pos1]
    s2 <- suma_dist[pos2]
    
    # The parent is the most central point among the closest pair.
    if (s1 < s2) {
      padre <- punto1
      hijo  <- punto2
    } else if (s2 < s1) {
      padre <- punto2
      hijo  <- punto1
    } else {
      # Deterministic tie-breaking for reproducibility.
      padre <- min(punto1, punto2)
      hijo  <- max(punto1, punto2)
    }
    
    Padres$indOrigen[cont] <- hijo
    Padres$Padre[cont]     <- padre
    Padres$distancia[cont] <- Dcomp[hijo, padre]
    
    # Remove the child from the active set.
    activos <- activos[activos != hijo]
  }
  
  # The last remaining active point is the root.
  Padres$indOrigen[n] <- activos[1]
  
  Padres
}


AgrupamientoPadres <- function(Padres, k, D, alpha, min_n_cost = 2) {
  
  n <- dim(Padres)[1]
  
  if (isTRUE(all.equal(D, t(D), check.attributes = FALSE))) {
    Dcom <- D
  } else {
    Dcom <- D + t(D)
  }
  
  diag(Dcom) <- 0
  
  Padres$Grupo <- NA
  
  Pp <- unique(as.vector(as.matrix(Padres[(n - k + 1):(n - 1), c(2, 3)])))
  
  for (j in 1:(n - k)) {
    
    hijo <- Padres[j, ]
    PadreEncontrado <- c()
    
    while (length(PadreEncontrado) == 0) {
      PadreEncontrado <- which(Pp == hijo$Padre)
      hijo <- subset(Padres, indOrigen == hijo$Padre)
    }
    
    Padres$Grupo[j] <- Pp[PadreEncontrado]
  }
  
  Padres[(n - k + 1):n, ]$Grupo <- Padres[(n - k + 1):n, ]$indOrigen
  
  mxs <- rep(NA_real_, k)
  
  for (s in seq_len(k)) {
    
    INDGrupo <- subset(Padres, Grupo == Pp[s])$indOrigen
    
    if (length(INDGrupo) >= min_n_cost) {
      
      DInd <- Dcom[INDGrupo, INDGrupo, drop = FALSE]
      dvals <- DInd[upper.tri(DInd)]
      
      if (length(dvals) > 0) {
        mxs[s] <- as.numeric(quantile(dvals, alpha, na.rm = TRUE))
      }
    }
  }
  
  Costm <- min(mxs, na.rm = TRUE)
  CostM <- max(mxs, na.rm = TRUE)
  
  list(Padres, Costm,CostM, mxs)
}
