## Candidate-copula dissimilarity between local copulas (radial Epanechnikov kernel of radius h).
## The local copulas are step functions; their L2 distances are computed exactly in local_copula.cpp.

.dstar_dir <- local({
  f <- lapply(sys.frames(), function(e) get0("ofile", envir = e, inherits = FALSE))
  f <- Filter(function(x) is.character(x) && length(x) == 1L && nzchar(x), f)
  if (length(f)) dirname(normalizePath(f[[length(f)]], mustWork = TRUE)) else getwd()
})
.dstar_native <- new.env(parent = baseenv())

dstar_init <- function() {
  if (is.function(.dstar_native$p1_l2_squared_cpp)) {
    ## Forked workers inherit the compiled code; if the pointer is not valid in this process, compile again.
    ok <- tryCatch({ .dstar_native$p1_l2_squared_cpp(matrix(c(.5, .5, 1), 1), matrix(0, 0, 3)); TRUE },
                   error = function(e) FALSE)
    if (ok) return(invisible(TRUE))
  }
  cpp <- file.path(.dstar_dir, "local_copula.cpp")
  if (!file.exists(cpp)) stop("File not found: ", cpp)
  had <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had) old <- get(".Random.seed", envir = .GlobalEnv)
  on.exit(if (had) assign(".Random.seed", old, envir = .GlobalEnv), add = TRUE)
  Rcpp::sourceCpp(file = cpp, env = .dstar_native,
                  cacheDir = file.path(tempdir(), "local_copula_cpp"), showOutput = FALSE)
  .dstar_native$pid <- Sys.getpid()
  invisible(TRUE)
}

## Unnormalized kernel; its constant cancels when each column is normalized.
kernel_raw <- function(u, anchors, h) pmax(1 - (outer(u, anchors, "-") / h)^2, 0)
## Conditioning values: U2 (p = 1) or (U2, U3) (p = 2). Radial Epanechnikov kernel of radius h,
## K_h(v - a) proportional to (1 - ||v - a||^2 / h^2)_+; for p = 1 it is exactly kernel_raw.
cond_mat <- function(U) as.matrix(U[, intersect(c("U2", "U3"), names(U)), drop = FALSE])
kernel_V <- function(V, A, h) {
  V <- as.matrix(V); A <- as.matrix(A); stopifnot(ncol(V) == ncol(A))
  if (ncol(V) == 1L) return(kernel_raw(V[, 1], A[, 1], h))
  d2 <- 0; for (q in seq_len(ncol(V))) d2 <- d2 + outer(V[, q], A[, q], "-")^2
  pmax(1 - d2 / h^2, 0)
}

margin_order <- function(x) {
  o <- order(x)
  list(order = as.integer(o - 1L), ends = as.integer(c(which(diff(x[o]) != 0), length(x))))
}

## Common input: rows are the training points; columns are the anchors (training points, then evaluation points).
dstar_setup <- function(Utr, h, Ute = NULL) {
  anchors <- rbind(cond_mat(Utr), if (!is.null(Ute)) cond_mat(Ute))
  list(K = kernel_V(cond_mat(Utr), anchors, h), mx = margin_order(Utr$h12),
       my = margin_order(Utr$h32), n_tr = nrow(Utr), n_te = if (is.null(Ute)) 0L else nrow(Ute), h = h)
}
