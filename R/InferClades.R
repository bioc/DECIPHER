InferClades <- function(x,
	informationCriterion="BIC",
	verbose=TRUE) {
	
	# error checking
	if (!is(x, "dendrogram"))
		stop("x must be a dendrogram object.")
	N <- attr(x, "members")
	if (N < 3L)
		stop("x must have at least three leaves.")
	if (length(informationCriterion) != 1L)
		stop("Only one informationCriterion can be specified.")
	if (is.character(informationCriterion)) {
		ICs <- c("AIC", "BIC")
		informationCriterion <- pmatch(informationCriterion, ICs)
		if (is.na(informationCriterion))
			stop("Invalid informationCriterion.")
		if (informationCriterion == -1L)
			stop("Ambiguous informationCriterion.")
		informationCriterion <- -informationCriterion
	} else {
		if (!is.numeric(informationCriterion))
			stop("informationCriterion must be a numeric.")
		if (is.na(informationCriterion))
			stop("informationCriterion cannot be NA.")
		if (informationCriterion < 1L)
			stop("informationCriterion must be at least 1.")
		if (informationCriterion != floor(informationCriterion))
			stop("informationCriterion must be a whole number.")
	}
	if (!isTRUEorFALSE(verbose))
		stop("verbose must be a logical.")
	
	if (verbose)
		time.1 <- Sys.time()
	
	.recordSplits <- function(y, up) {
		isLeaf <- is.leaf(y)
		if (length(y) == 1L && !isLeaf)
			return(.recordSplits(y[[1L]], up)) # descend branch
		count <<- count + 1L
		index <- count
		parent[index] <<- up
		length[index] <<- attr(y, "height")
		if (length(y) == 2L) {
			childL[index] <<- .recordSplits(y[[1L]], index)
			childR[index] <<- .recordSplits(y[[2L]], index)
		} else if (isLeaf) {
			childL[index] <<- -index
		} else {
			stop("x must be strictly bifurcating.")
		}
		index
	}
	
	# initalize variables
	minval <- .Machine$double.xmin
	offset <- 10 # maximum expected shift (+/-)
	relTol <- 0.01 # relative convergence tolerance
	nodes <- 2L*N - 1L
	if (informationCriterion == -1L) { # AIC
		informationCriterion <- N - 1L
		penalty <- 2
	} else if (informationCriterion == -2L) { # BIC
		informationCriterion <- N - 1L
		penalty <- log(informationCriterion)
	} else { # informationCriterion is the number of clades
		if (informationCriterion > N - 1L)
			stop("informationCriterion can be at most ", N - 1L)
		penalty <- -Inf
	}
	
	# ladderize tree
	parent <- childL <- childR <- integer(nodes)
	length <- numeric(nodes)
	count <- 0L
	.recordSplits(x, 0L)
	
	# determine temporal ordering
	if (all(length[1L] >= length)) {
		decreasing <- TRUE
	} else {
		decreasing <- FALSE
	}
	
	# order nodes by height
	o <- order(length, decreasing=decreasing)
	parent <- parent[o]
	childL <- childL[o]
	childR <- childR[o]
	length <- length[o]
	
	# re-index nodes (ordered by height)
	o[o] <- seq_along(o)
	parent[-1L] <- o[parent[-1L]] # omit root
	w <- which(childL > 0L)
	childL[w] <- o[childL[w]]
	w <- which(childR > 0L)
	childR[w] <- o[childR[w]]
	
	# convert height to branch length
	parent[1L] <- NA_integer_
	if (decreasing) {
		length <- length[parent] - length
	} else {
		length <- length - length[parent]
	}
	if (any(length < 0, na.rm=TRUE))
		stop("Node heights along x must be monotonic.")
	logTreeL <- log(sum(length, na.rm=TRUE))
	if (is.infinite(logTreeL))
		stop("x has only zero length branches.")
	
	.lnL <- function(psi, probs=FALSE)
		.Call("coalescentOdds",
			c(psi, 0), # root psi value always zero
			lkup,
			probs,
			childL,
			childR,
			minval,
			PACKAGE="DECIPHER")
	
	.getLkup <- function() {
		lkup <- integer(nodes) # index in psi
		lkup[shifts] <- seq_along(shifts)
		lkup[1L] <- length(shifts) + 1L # root
		for (j in 2L:nodes)
			if (lkup[j] == 0L)
				lkup[j] <- lkup[parent[j]]
		lkup
	}
	
	# initialize values
	psi <- prevPsi <- integer()
	lkup <- rep(1L, nodes)
	prevLnL <- .lnL(psi)
	bestLnL <- Inf
	baseline <- 0 # starting psi
	bestShifts <- prevShifts <- integer()
	
	# heuristic fitting of discrete shift model by maximum likelihood
	# fits each branch first, keeping only the best shift
	# then attempts to move each previous shift on tree
	# selecting the optimum number of shifts based on penalty
	for (k in seq_len(informationCriterion)) {
		if (verbose && interactive())
			cat("\rFitting clade #", k, ".", sep="")
		remaining <- seq_len(nodes)[-c(1L, prevShifts)]
		remaining <- remaining[length[remaining] > 0] # remove zero length branches
		psis <- numeric(nodes) # per node psi
		psis[prevShifts] <- prevPsi
		for (j in 2L:nodes)
			psis[j] <- psis[j] + psis[parent[j]]
		for (i in remaining) {
			shifts <- c(i, prevShifts)
			lkup <- .getLkup()
			baseline[1L] <- psis[i]
			opt <- nlminb(baseline,
				.lnL,
				lower=baseline - offset,
				upper=baseline + offset,
				control=list(rel.tol=relTol/prevLnL))
			lnL <- opt$objective
			lnL <- lnL - sum(log(length[shifts])) + length(shifts)*logTreeL
			if (lnL < bestLnL) {
				if (verbose && interactive()) {
					cat("\rFitting clade #", k, ". -ln(L) = ",
						format(lnL, nsmall=1, digits=1),
						" ",
						sep="")
					flush.console()
				}
				bestLnL <- lnL
				bestPsi <- opt$par
				bestShifts <- shifts
			}
		}
		if (bestLnL < prevLnL) { # try moving previous shifts
			# try moving shifts up tree
			i <- 2L
			while (i <= k) {
				shifts <- bestShifts
				shifts[i] <- parent[shifts[i]]
				if (shifts[i] == 1L || # reached the root
					length[shifts[i]] == 0 || # zero length branch
					duplicated(shifts[i])) { # intersected other shift
					i <- i + 1L
					next
				}
				lkup <- .getLkup()
				baseline <- bestPsi
				baseline[i] <- psis[shifts[i]]
				opt <- nlminb(baseline,
					.lnL,
					lower=baseline - offset,
					upper=baseline + offset,
					control=list(rel.tol=relTol/prevLnL))
				lnL <- opt$objective
				lnL <- lnL - sum(log(length[shifts])) + length(shifts)*logTreeL
				if (lnL < bestLnL) {
					if (verbose && interactive()) {
						cat("\rFitting clade #", k, ". -ln(L) = ",
							format(lnL, nsmall=1, digits=1),
							" ",
							sep="")
						flush.console()
					}
					bestLnL <- lnL
					bestPsi <- opt$par
					bestShifts <- shifts
				} else {
					i <- i + 1L
					next # no improvement
				}
			}
			# try moving shifts down tree
			i <- 2L
			while (i <= k) {
				# try shift to right child
				shifts <- bestShifts
				shifts[i] <- childR[shifts[i]]
				if (shifts[i] == 0L || # reached a leaf
					length[shifts[i]] == 0 || # zero length branch
					duplicated(shifts[i])) { # intersected other shift
					i <- i + 1L
					next
				}
				lkup <- .getLkup()
				baseline <- bestPsi
				baseline[i] <- psis[shifts[i]]
				opt <- nlminb(baseline,
					.lnL,
					lower=baseline - offset,
					upper=baseline + offset,
					control=list(rel.tol=relTol/prevLnL))
				lnL <- opt$objective
				lnL <- lnL - sum(log(length[shifts])) + length(shifts)*logTreeL
				if (lnL < bestLnL) {
					if (verbose && interactive()) {
						cat("\rFitting clade #", k, ". -ln(L) = ",
							format(lnL, nsmall=1, digits=1),
							" ",
							sep="")
						flush.console()
					}
					bestLnL <- lnL
					bestPsi <- opt$par
					bestShifts <- shifts
				} else { # try shift to left child
					shifts <- bestShifts
					shifts[i] <- childL[shifts[i]]
					if (length[shifts[i]] == 0 || # zero length branch
						duplicated(shifts[i])) { # intersected other shift
						i <- i + 1L
						next
					}
					lkup <- .getLkup()
					baseline <- bestPsi
					baseline[i] <- psis[shifts[i]]
					opt <- nlminb(baseline,
						.lnL,
						lower=baseline - offset,
						upper=baseline + offset,
						control=list(rel.tol=relTol/prevLnL))
					lnL <- opt$objective
					lnL <- lnL - sum(log(length[shifts])) + length(shifts)*logTreeL
					if (lnL < bestLnL) {
						if (verbose && interactive()) {
							cat("\rFitting clade #", k, ". -ln(L) = ",
								format(lnL, nsmall=1, digits=1),
								" ",
								sep="")
							flush.console()
						}
						bestLnL <- lnL
						bestPsi <- opt$par
						bestShifts <- shifts
					} else {
						i <- i + 1L
						next # no improvement
					}
				}
			}
		}
		if (verbose)
			cat("\rFitting clade #", k, ". -ln(L) = ",
				format(bestLnL, nsmall=1, digits=1),
				" \n",
				sep="")
		if (bestLnL < prevLnL - penalty) {
			prevLnL <- bestLnL
			prevShifts <- bestShifts
			prevPsi <- bestPsi
			baseline <- c(0, bestPsi)
		} else {
			break
		}
	}
	
	shifts <- prevShifts
	lkup <- integer(nodes) # index in psi
	lkup[shifts] <- seq_along(shifts)
	lkup[1L] <- length(shifts) + 1L
	for (j in 2L:nodes)
		if (lkup[j] == 0L)
			lkup[j] <- lkup[parent[j]]
	psi <- c(prevPsi, 0) # root psi value always zero
	scores <- .lnL(prevPsi, probs=TRUE)
	
	.labelTree <- function(y) {
		isLeaf <- is.leaf(y)
		if (length(y) == 1L && !isLeaf) { # descend branch
			y[] <- .labelTree(y[[1L]])
		} else {
			count <<- count + 1L
			if (o[count] == 1L) { # root
				attr(y, "shift") <- 0
			} else {
				if (lkup[parent[o[count]]] != lkup[o[count]])
					attr(y, "shift") <- psi[lkup[o[count]]] - psi[lkup[parent[o[count]]]]
			}
			attr(y, "logodds") <- scores[o[count]]
			if (!isLeaf) {
				y[] <- lapply(y, .labelTree)
			}
		}
		y
	}
	count <- 0L
	z <- .labelTree(x)
	
	if (verbose) {
		time.2 <- Sys.time()
		
		cat("\n")
		print(round(difftime(time.2,
			time.1,
			units='secs'),
			digits=2))
		cat("\n")
	}
	
	return(z)
}
