NNMF <- function(A,
	K,
	precision=sqrt(.Machine$double.eps),
	tolerance=0.0001, # relative tolerance on the squared Frobenius norm
	maxIterations=100,
	ridge=0,
	ortho=0,
	lasso=0,
	processors=1,
	verbose=TRUE) {
	
	# error checking:
	if (length(A) != 4L)
		stop("A must have four components: A$i, A$j, A$x, and A$dimnames.")
	I <- A$i
	if (!is.integer(I))
		stop("Rows (i) must be a vector of integers.")
	J <- A$j
	if (!is.integer(J))
		stop("Columns (j) must be a vector of integers.")
	X <- A$x
	if (!is.double(X))
		stop("Values (x) must be a vector of doubles.")
	if (!all(is.finite(X)))
		stop("Values (x) must be finite.")
	if (anyNA(X))
		stop("Values (x) cannot be NA.")
	L <- length(I)
	if (L == 0L)
		stop("A must contain at least one row (i) value.")
	if (L != length(J))
		stop("The length of columns (j) and rows (i) must be equal.")
	if (L != length(X))
		stop("The length of rows (i) and values (x) must be equal.")
	N <- length(A$dimnames[[1L]])
	if (anyNA(I))
		stop("Row indicies (i) cannot be NA.")
	if (max(I) > N)
		stop("More rows than row names.")
	if (min(I) < 1L)
		stop("Rows indicies (i) cannot be negative.")
	M <- length(A$dimnames[[2L]])
	if (anyNA(J))
		stop("Column indicies (j) cannot be NA.")
	if (max(J) > M)
		stop("More columns than column names.")
	if (min(J) < 1L)
		stop("Column indicies (j) cannot be negative.")
	if (!is.numeric(K))
		stop("K must be a numeric.")
	if (length(K) != 1L)
		stop("K must be a single numeric.")
	if (is.na(K))
		stop("K cannot be NA.")
	if (K != floor(K))
		stop("K must be a whole number.")
	if (K <= 0L)
		stop("K must be at least 1.")
	if (!is.finite(K))
		stop("K must be finite.")
	if (!is.numeric(precision))
		stop("precision must be a numeric.")
	if (length(precision) != 1L)
		stop("precision must be a single numeric.")
	if (is.na(precision))
		stop("precision cannot be NA.")
	if (precision <= 0)
		stop("precision must be positive.")
	if (is.infinite(precision))
		stop("precision must be finite.")
	if (!is.numeric(tolerance))
		stop("tolerance must be a numeric.")
	if (length(tolerance) != 1L)
		stop("tolerance must be a single numeric.")
	if (is.na(tolerance))
		stop("tolerance cannot be NA.")
	if (tolerance <= 0)
		stop("tolerance must be positive.")
	if (is.infinite(tolerance))
		stop("tolerance must be finite.")
	if (!is.numeric(maxIterations))
		stop("maxIterations must be a numeric.")
	if (length(maxIterations) != 1L)
		stop("maxIterations must be a single numeric.")
	if (is.na(maxIterations))
		stop("maxIterations cannot be NA.")
	if (maxIterations != floor(maxIterations))
		stop("maxIterations must be a whole number.")
	if (maxIterations < 3L)
		stop("maxIterations must be at least 3.")
	if (!is.finite(maxIterations))
		stop("maxIterations must be finite.")
	if (!is.numeric(ridge))
		stop("ridge must be a numeric.")
	if (length(ridge) == 0L || length(ridge) > 2L)
		stop("ridge must be a single numeric.")
	if (any(is.na(ridge)))
		stop("ridge cannot be NA.")
	if (any(is.infinite(ridge)))
		stop("ridge must be finite.")
	if (any(ridge < 0))
		stop("ridge must be at least 0.")
	if (length(ridge) == 1L)
		ridge <- rep(ridge, 2L)
	if (!is.numeric(ortho))
		stop("ortho must be a numeric.")
	if (length(ortho) == 0L || length(ortho) > 2L)
		stop("ortho must be a single numeric.")
	if (any(is.na(ortho)))
		stop("ortho cannot be NA.")
	if (any(is.infinite(ortho)))
		stop("ortho must be finite.")
	if (any(ortho < 0))
		stop("ortho must be at least 0.")
	if (length(ortho) == 1L)
		ortho <- rep(ortho, 2L)
	if (!is.numeric(lasso))
		stop("lasso must be a numeric.")
	if (length(lasso) == 0L || length(lasso) > 2L)
		stop("lasso must be a single numeric.")
	if (any(is.na(lasso)))
		stop("lasso cannot be NA.")
	if (any(is.infinite(lasso)))
		stop("lasso must be finite.")
	if (any(lasso < 0))
		stop("lasso must be at least 0.")
	if (length(lasso) == 1L)
		lasso <- rep(lasso, 2L)
	if (any(ortho > 0 & ridge <= ortho))
		stop("ridge must be at least ortho.")
	if (!is.logical(verbose))
		stop("verbose must be a logical.")
	if (!is.null(processors) && !is.numeric(processors))
		stop("processors must be a numeric.")
	if (!is.null(processors) && floor(processors) != processors)
		stop("processors must be a whole number.")
	if (!is.null(processors) && processors < 1)
		stop("processors must be at least 1.")
	if (is.null(processors)) {
		processors <- .Call("detectCores", PACKAGE="DECIPHER")
	} else {
		processors <- as.integer(processors)
	}
	
	if (verbose) {
		time.1 <- Sys.time()
		cat("Initializing with K-means clustering:\n")
		flush.console()
		digits <- as.integer(abs(log10(tolerance)))
	}
	
	# initialize K-means deterministically
	Anorm <- numeric(M) # colSums(A^2)
	for (j in seq_len(L))
		Anorm[J[j]] <- Anorm[J[j]] + X[j]^2
	o <- order(Anorm)
	o <- o[Anorm[o] > 0] # non-empty columns
	if (length(o) < K)
		stop("K can be at most ", length(o), ".")
	norm <- sum(Anorm)
	scale <- sqrt(norm/N/M) # approximate default scaling of W
	o <- o[seq(1L, length(o), length.out=K)] # initialize W with selected columns
	o <- sort.int(o)
	o <- match(J, o)
	w <- which(!is.na(o))
	W <- matrix(0, N, K) # centroids in K-means
	W[cbind(I[w], o[w])] <- pmax(0, X[w]) # A[, o]
	
	# perform K-means to warm start W (centroids) and H (clusters)
	o <- order(J) # need groups of columns
	clus <- integer(M)
	prev <- Inf
	for (it in seq_len(maxIterations)) {
		Wnorm <- colSums(W^2)
		minNorm <- which.min(Wnorm)
		err <- 0
		last <- k <- 1L
		for (j in seq_len(M)) {
			# SSE = colSums((A[, j] - W)^2)
			# SSE = Anorm[j] - 2*crossprod(A[, j], W) + Wnorm
			while (k <= L && J[o[k]] == j)
				k <- k + 1L
			if (k > last) {
				w <- o[seq(last, k - 1L)]
				last <- k
				SSE <- .Call("sparseMult", rep(1L, length(w)), I[w], X[w], 1L, N, W, PACKAGE="DECIPHER")
				SSE <- Anorm[j] - 2*SSE + Wnorm
				clus[j] <- which.min(SSE)
				if (SSE[clus[j]] > 0)
					err <- err + SSE[clus[j]]
			} else {
				clus[j] <- minNorm
				err <- err + Wnorm[minNorm]
			}
		}
		# after cluster assignments can recompute centroids
		W[] <- 0
		last <- k <- 1L
		for (j in seq_len(M)) {
			while (k <= L && J[o[k]] == j)
				k <- k + 1L
			if (k > last) {
				w <- o[seq(last, k - 1L)]
				last <- k
				W[I[w], clus[j]] <- W[I[w], clus[j]] + X[w]
			}
		}
		# convert to average centroid
		counts <- tabulate(clus, K)
		for (j in seq_len(K)) {
			if (counts[j] == 0L) { # zero column
				W[, j] <- scale*j/K # needs unique value per column
			} else {
				W[, j] <- W[, j]/counts[j]
			}
		}
		W[] <- pmax(0, W) # ensure positive (in case A contains negative values)
		relErr <- abs(prev - err)/prev
		if (it > 1L && relErr < tolerance)
			break
		prev <- err
		
		if (verbose && interactive()) {
			if (it > 1L) {
				cat("\rIteration #",
					it,
					". SSE = ",
					format(err, digits=digits, scientific=FALSE),
					" (",
					format(-100*relErr, digits=2L, nsmall=digits, scientific=FALSE),
					"%)  ",
					sep="")
			} else {
				cat("\rIteration #",
					it,
					". SSE = ",
					format(err, digits=digits, scientific=FALSE),
					sep="")
			}
		}
	}
	# initialize H to binary cluster assignments
	H <- matrix(0, K, M)
	H[cbind(clus, seq_len(M))] <- 1
	if (verbose) {
		cat("\rIteration #",
			it,
			". SSE = ",
			format(err, digits=digits, scientific=FALSE),
			" (",
			format(-100*relErr, digits=2L, nsmall=digits, scientific=FALSE),
			"%)   \n\nOptimizing with alternating NNLS:\n",
			sep="")
		flush.console()
	}
	
	# optimize with alternating NNLS and (optional) regularization
	prev <- Inf # error
	eyeK <- diag(K)
	offK <- 1 - eyeK
	for (it in seq_len(maxIterations)) {
		WtW <- crossprod(W)
		# WtA = crossprod(W, A)
		WtA <- .Call("sparseMult", J, I, X, M, N, W, PACKAGE="DECIPHER")
		WtA <- t(WtA)
		
		if (it > 1L) {
			SSE <- err <- max(0,
				norm - 2*sum(WtA * H) + sum(WtW*HHt))
			if (ridge[1L])
				err <- err + ridge[1L]*sum(diag(WtW))
			if (ridge[2L])
				err <- err + ridge[2L]*sum(diag(HHt))
			if (ortho[1L])
				err <- err + ortho[1L]*(sum(WtW) - sum(diag(WtW)))
			if (ortho[2L])
				err <- err + ortho[2L]*(sum(HHt) - sum(diag(HHt)))
			err <- err*0.5
			if (lasso[1L])
				err <- err + lasso[1L]*sum(W)
			if (lasso[2L])
				err <- err + lasso[2L]*sum(H)
			relErr <- abs((prev - err)/prev)
			if (it > 2L) {
				if (relErr < tolerance)
					break
				if (verbose && interactive())
					cat("\rIteration #",
						it - 1L,
						". SSE = ",
						format(SSE, digits=digits, scientific=FALSE),
						" (",
						format(-100*relErr, digits=2L, nsmall=digits, scientific=FALSE),
						"%)  ",
						sep="")
			} else if (verbose && interactive()) {
				cat("\rIteration #",
					it - 1L,
					". SSE = ",
					format(SSE, digits=digits, scientific=FALSE),
					sep="")
			}
			prev <- err
		}
		
		# solve for H with fixed W
		V <- WtW + ridge[1L]*eyeK + ortho[1L]*offK
		U <- lasso[1L] - WtA
		U <- V %*% H + U
		H <- t(H) # transpose for cache efficiency
		.Call("SCD", H, U, V, M, K, maxIterations, precision, processors, PACKAGE="DECIPHER")
		
		# solve for W with fixed H
		HHt <- crossprod(H)
		# U = tcrossprod(H, A), but H is currently t(H)
		U <- .Call("sparseMult", I, J, X, N, M, H, PACKAGE="DECIPHER")
		H <- t(H) # transpose back
		V <- HHt + ridge[2L]*eyeK + ortho[2L]*offK
		U <- t(U)
		U <- lasso[2L] - U
		U <- V %*% t(W) + U
		.Call("SCD", W, U, V, N, K, maxIterations, precision, processors, PACKAGE="DECIPHER")
	}
	
	if (verbose) {
		time.2 <- Sys.time()
		
		cat("\rIteration #",
			it,
			". SSE = ",
			format(SSE, digits=digits, scientific=FALSE),
			" (",
			format(-100*relErr, digits=2L, nsmall=digits, scientific=FALSE),
			"%)   \n\n",
			sep="")
		print(round(difftime(time.2,
			time.1,
			units='secs'),
			digits=2))
		cat("\n")
	}
	
	rownames(W) <- A$dimnames[[1L]]
	colnames(H) <- A$dimnames[[2L]]
	
	return(list(W=W, H=H, objective=err, SSE=SSE))
}
