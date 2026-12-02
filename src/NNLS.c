/****************************************************************************
 *                         Solves SCA NNLS PROBLEM                          *
 *                           Author: Erik Wright                            *
 ****************************************************************************/

// for OpenMP parallel processing
#ifdef _OPENMP
#include <omp.h>
#undef match
#endif

/*
 * Rdefines.h is needed for the SEXP typedef, for the error(), INTEGER(),
 * GET_DIM(), LOGICAL(), NEW_INTEGER(), PROTECT() and UNPROTECT() macros,
 * and for the NA_INTEGER constant symbol.
 */
#include <Rdefines.h>

/*
 * R_ext/Rdynload.h is needed for the R_CallMethodDef typedef and the
 * R_registerRoutines() prototype.
 */
#include <R_ext/Rdynload.h>

/* for R_CheckUserInterrupt */
#include <R_ext/Utils.h>

/* for Calloc/Free */
#include <R_ext/RS.h>

// for math functions
#include <math.h>

// DECIPHER header file
#include "DECIPHER.h"

//ans_start <- .Call("NNLS", i, j, x, nrows, ncols, b, tol, verbose, pBar, PACKAGE="DECIPHER")
SEXP NNLS(SEXP row, SEXP col, SEXP value, SEXP nrows, SEXP ncols, SEXP b, SEXP tol, SEXP verbose, SEXP pBar, SEXP nThreads)
{
	int i, j, k, before, v, *rPercentComplete;
	int *rows = INTEGER(row);
	int *cols = INTEGER(col);
	double *values = REAL(value);
	unsigned long int n = asInteger(ncols);
	unsigned long int r = asInteger(nrows);
	int reps = length(b)/r;
	R_len_t l = length(row);
	SEXP percentComplete, utilsPackage;
	v = asLogical(verbose);
	int nthreads = asInteger(nThreads);
	
	float *H = R_Calloc(n*n, float); // initialized to zero
	
	if (v) { // initialize progress variables
		before = 0;
		PROTECT(percentComplete = NEW_INTEGER(1));
		rPercentComplete = INTEGER(percentComplete);
		// make it possible to access R functions from the utils package for the progress bar
		PROTECT(utilsPackage = eval(lang2(install("getNamespace"), ScalarString(mkChar("utils"))), R_GlobalEnv));
	}
	
	// calculate H = t(A) %*% A
	
	int start = 0, stop = 0;
	for (i = 0; i < l; i++) {
		if (i == stop) {
			start = i;
			stop = l;
			for (j = start + 1; j < l; j++) {
				if (*(rows + i) != *(rows + j)) {
					stop = j;
					break;
				}
			}
			
			if (v) {
				// print the percent completed so far
				*rPercentComplete = floor(100*((double)i + 1)/(double)l);
				
				if (*rPercentComplete > before) { // when the percent has changed
					// tell the progress bar to update in the R console
					eval(lang4(install("setTxtProgressBar"), pBar, percentComplete, R_NilValue), utilsPackage);
					before = *rPercentComplete;
				}
			} else {
				R_CheckUserInterrupt();
			}
		}
		
		#ifdef _OPENMP
		#pragma omp parallel for private(j) schedule(guided) num_threads(nthreads)
		#endif
		for (j = start; j < stop; j++)
			H[(*(cols + i) - 1)*n + *(cols + j) - 1] += *(values + i) * *(values + j);
	}
	
	if (v) { // ensure 100% completion
		// print the percent completed so far
		*rPercentComplete = 100;
		
		if (*rPercentComplete > before) { // when the percent has changed
			// tell the progress bar to update in the R console
			eval(lang4(install("setTxtProgressBar"), pBar, percentComplete, R_NilValue), utilsPackage);
			before = *rPercentComplete;
		}
	} else {
		R_CheckUserInterrupt();
	}
	
	double *B = REAL(b);
	SEXP ans;
	//PROTECT(ans = allocVector(REALSXP, n));
	PROTECT(ans = allocMatrix(REALSXP, n, reps));
	double *rans = REAL(ans);
	
	for (j = 0; j < reps; j++) {
		int startIndex1 = j*n;
		int startIndex2 = j*r;
		double *mu = (double *) R_alloc(n, sizeof(double));
		
		// calculate mu = -t(A) %*% b
		for (i = 0; i < n; i++)
			*(mu + i) = 0;
		for (i = 0; i < l; i++)
			*(mu + (*(cols + i) - 1)) -= *(values + i) * *(B + (*(rows + i) - 1) + startIndex2);
		
		// Solve NNLS
		
		double temp;
		double ep = asReal(tol);
		double error = ep;
		
		for (i = 0; i < n; i++)
			*(rans + i + startIndex1) = 0;
		
		while (error >= ep) {
			error = 0;
			for (i = 0; i < n; i++) {
				temp = *(rans + i + startIndex1);
				*(rans + i + startIndex1) -= *(mu + i) / H[i*n + i];
				if (*(rans + i + startIndex1) < 0)
					*(rans + i + startIndex1) = 0;
				if (*(rans + i + startIndex1) != temp) {
					if (fabs(*(rans + i + startIndex1) - temp) > error)
						error = fabs(*(rans + i + startIndex1) - temp);
					for (k = 0; k < n; k++)
						*(mu + k) += (*(rans + i + startIndex1) - temp) * H[i*n + k];
				}
			}
			R_CheckUserInterrupt();
		}
	}
	
	R_Free(H);
	
	if (v) {
		UNPROTECT(3);
	} else {
		UNPROTECT(1);
	}
	
	return ans;
}

//ans_start <- .Call("sparseMult", i, j, x, nrows, ncols, b, PACKAGE="DECIPHER")
SEXP sparseMult(SEXP row, SEXP col, SEXP value, SEXP nrows, SEXP ncols, SEXP b)
{
	int i, j;
	int *rows = INTEGER(row);
	int *cols = INTEGER(col);
	double *values = REAL(value);
	R_len_t l = length(row);
	unsigned long int r = asInteger(nrows);
	unsigned long int n = asInteger(ncols);
	int reps = length(b)/n;
	double *B = REAL(b);
	
	double *rans;
	SEXP ans;
	//PROTECT(ans = allocVector(REALSXP, r));
	PROTECT(ans = allocMatrix(REALSXP, r, reps));
	rans = REAL(ans);
	
	// zero the result
	for (i = 0; i < r*reps; i++)
		*(rans + i) = 0;
	
	// calculate A %*% x
	for (j = 0; j < reps; j++) {
		int startIndex1 = j*n;
		int startIndex2 = j*r;
		for (i = 0; i < l; i++)
			*(rans + (*(rows + i) - 1) + startIndex2) += *(values + i) * *(B + (*(cols + i) - 1) + startIndex1);
	}
	
	UNPROTECT(1);
	
	return ans;
}

//ans_start <- .Call("SCD", W, U, V, N, K, maxIterations, precision, processors, PACKAGE="DECIPHER")
SEXP SCD(SEXP X, SEXP U, SEXP V, SEXP nrows, SEXP ncols, SEXP maxIterations, SEXP precision, SEXP nThreads)
{
	if (MAYBE_SHARED(X))
		error(".Call function 'SCD' called in incorrect context.");
	if (MAYBE_SHARED(U))
		error(".Call function 'SCD' called in incorrect context.");
	
	int i, j, k, it;
	double *x = REAL(X); // matrix [N x M]
	double *u = REAL(U); // matrix [M x N]
	double *v = REAL(V); // matrix [M x M]
	int N = asInteger(nrows);
	int M = asInteger(ncols);
	int maxIt = asInteger(maxIterations);
	double epsilon = asReal(precision);
	int nthreads = asInteger(nThreads);
	
	// perform sequential coordinate-wise descent (SCD)
	for (it = 0; it < maxIt; it++) {
		int done = 1;
		for (k = 0; k < M; k++) {
			double Vdiag = v[k + k*M]; // V[k, k]
			if (Vdiag > 0) {
				#ifdef _OPENMP
				#pragma omp parallel for private(i,j) num_threads(nthreads)
				#endif
				for (j = 0; j < N; j++) {
					double delta = x[j + k*N]; // X[j, k]
					x[j + k*N] -= u[k + j*M]/Vdiag; // X[j, k] - U[k, j]/Vdiag
					if (x[j + k*N] < 0)
						x[j + k*N] = 0;
					delta = x[j + k*N] - delta;
					if (delta != 0) {
						if (fabs(delta) > epsilon)
							#ifdef _OPENMP
							#pragma omp atomic write
							#endif
							done = 0;
						for (i = 0; i < M; i++)
							u[i + j*M] += delta*v[i + k*M]; // U[, j] + delta*V[, k]
					}
				}
			} else {
				#ifdef _OPENMP
				#pragma omp parallel for private(i,j) num_threads(nthreads)
				#endif
				for (j = 0; j < N; j++) {
					double delta = -1*x[j + k*N]; // -X[j, k]
					if (delta != 0) {
						x[j + k*N] = 0;
						if (fabs(delta) > epsilon)
							done = 0;
						for (i = 0; i < M; i++)
							u[i + j*M] += delta*v[i + k*M]; // U[, j] + delta*V[, k]
					}
				}
			}
		}
		if (done)
			break;
		R_CheckUserInterrupt();
	}
	
	return R_NilValue;
}
