/****************************************************************************
 *                      Population Genetics Functions                       *
 *                           Author: Erik Wright                            *
 ****************************************************************************/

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

// for math functions
#include <math.h>

/* for R_CheckUserInterrupt */
#include <R_ext/Utils.h>

/* for Calloc/Free */
#include <R_ext/RS.h>

/*
 * Biostrings_interface.h is needed for the DNAencode(), get_XString_asRoSeq(),
 * init_match_reporting(), report_match() and reported_matches_asSEXP()
 * protoypes, and for the COUNT_MRMODE and START_MRMODE constant symbols.
 */
#include "Biostrings_interface.h"

// DECIPHER header file
#include "DECIPHER.h"

SEXP correlationProfile(SEXP x, SEXP readingFrame, SEXP maxN, SEXP verbose, SEXP pBar)
{
	int i, j, k, p, I, J, minL, warn = NA_INTEGER, v, before, *rPercentComplete;
	double weight, soFar, tot;
	int *rF = INTEGER(readingFrame);
	int N = asInteger(maxN);
	v = asLogical(verbose);
	
	XStringSet_holder x_set;
	R_xlen_t x_length;
	Chars_holder x_i, x_j;
	
	SEXP percentComplete, utilsPackage;
	if (v) { // percent complete variables
		soFar = 0;
		before = 0;
		PROTECT(percentComplete = NEW_INTEGER(1));
		rPercentComplete = INTEGER(percentComplete);
		// make it possible to access R functions from the utils package for the progress bar
		PROTECT(utilsPackage = eval(lang2(install("getNamespace"), ScalarString(mkChar("utils"))), R_GlobalEnv));
		
		tot = 0;
		for (i = 0; i < length(x); i++) {
			x_set = hold_XStringSet(VECTOR_ELT(x, i));
			x_length = get_length_from_XStringSet_holder(&x_set);
			if (x_length > 0)
				tot += ((double)x_length*(double)(x_length - 1))/2;
		}
	}
	
	// initialize results
	SEXP ans1, ans2, ans3;
	PROTECT(ans1 = allocVector(REALSXP, N));
	double *P = REAL(ans1);
	PROTECT(ans2 = allocVector(REALSXP, N));
	double *C = REAL(ans2);
	PROTECT(ans3 = allocVector(REALSXP, 2));
	double *subs = REAL(ans3);
	
	// clear memory
	subs[0] = 0;
	subs[1] = 0;
	for (i = 0; i < N; i++) {
		P[i] = 0;
		C[i] = 0;
	}
	
	for (i = 0; i < length(x); i++) {
		x_set = hold_XStringSet(VECTOR_ELT(x, i));
		x_length = get_length_from_XStringSet_holder(&x_set);
		
		weight = 1/((double)x_length - 1);
		I = 0;
		while (I < x_length - 1) {
			x_i = get_elt_from_XStringSet_holder(&x_set, I);
			J = I + 1;
			while (J < x_length) {
				x_j = get_elt_from_XStringSet_holder(&x_set, J);
				
				minL = x_i.length;
				if (minL != x_j.length) {
					warn = i;
					if (minL > x_j.length)
						minL = x_j.length;
				}
				
				for (j = 0; j < minL; j++) {
					if (x_i.ptr[j] < 16) { // base
						subs[1] += weight;
						
						if (!((x_i.ptr[j]) & (x_j.ptr[j]))) { // unequal
							subs[0] += weight;
							
							k = j + 1;
							if (rF[i] == NA_INTEGER) {
								p = 0;
							} else {
								p = ((k - rF[i] + 1) % 3);
							}
							while (p < N && k < x_i.length && k < x_j.length) {
								if ((x_i.ptr[k] == 16 || x_i.ptr[k] == 64) &&
									(x_j.ptr[k] == 16 || x_j.ptr[k] == 64)) { // both gap
									k += 3; // maintain reading frame
									continue;
								}
								if (x_i.ptr[k] >= 16 || x_j.ptr[k] >= 16) // non-base
									break;
								if (!((x_i.ptr[k]) & (x_j.ptr[k]))) // unequal
									P[p] += weight;
								C[p] += weight;
								k++;
								p++;
							}
						}
					}
				}
				J++;
			}
			I++;
			
			if (v) { // print the percent completed so far
				soFar += (double)(J - I);
				*rPercentComplete = floor(100*soFar/tot);
				if (*rPercentComplete > before) { // when the percent has changed
					// tell the progress bar to update in the R console
					eval(lang4(install("setTxtProgressBar"), pBar, percentComplete, R_NilValue), utilsPackage);
					before = *rPercentComplete;
				}
			} else {
				R_CheckUserInterrupt();
			}
		}
	}
	
	if (warn != NA_INTEGER) {
		if (warn == 0) {
			warning("x contains unaligned sequences.");
		} else {
			warning("x[[%d]] contains unaligned sequences.", warn + 1);
		}
	}
	
	SEXP ret_list;
	PROTECT(ret_list = allocVector(VECSXP, 3));
	SET_VECTOR_ELT(ret_list, 0, ans1);
	SET_VECTOR_ELT(ret_list, 1, ans2);
	SET_VECTOR_ELT(ret_list, 2, ans3);
	
	if (v) {
		UNPROTECT(6);
	} else {
		UNPROTECT(4);
	}
	
	return ret_list;
}

SEXP conditionalProbs(SEXP V, SEXP D, SEXP S, SEXP M)
{
	int i, j, k;
	double *v = REAL(V); // eigenvectors of scaled rate matrix
	double *d = REAL(D); // transformed eigenvalues of scaled rate matrix
	double *s = REAL(S); // square root of equilibrium frequencies
	double m = asReal(M); // minimum value (machine precision)
	const int n = length(S);
	
	SEXP ans;
	PROTECT(ans = allocMatrix(REALSXP, n, n));
	double *rans = REAL(ans);
	
	for (i = 0; i < n*n; i++)
		rans[i] = 0;
	
	for (i = 0; i < n; i++)
		for (j = 0; j < n; j++)
			for (k = 0; k < n; k++)
				rans[i + j*n] += v[i + k*n]*v[j + k*n]*d[k];
	
	for (i = 0; i < n; i++) {
		for (j = 0; j < n; j++) {
			rans[i + j*n] /= s[i];
			rans[j + i*n] *= s[i];
		}
	}
	
	for (i = 0; i < n*n; i++)
		if (rans[i] < m)
			rans[i] = m;
	
	for (i = 0; i < n; i++)
		for (j = 0; j < n; j++)
			if (i != j)
				rans[i + j*n] /= rans[i + i*n];
	
	for (i = 0; i < n; i++)
		rans[i + i*n] = 1;
	
	UNPROTECT(1);
	
	return ans;
}

SEXP applyFreqs(SEXP T, SEXP S)
{
	int i, j;
	double *s = REAL(S); // square root of equilibrium frequencies
	const int n = length(S);
	
	SEXP ans;
	PROTECT(ans = duplicate(T)); // symmetric substitution rate matrix (zero diagonal)
	double *rans = REAL(ans);
	
	double *ss = R_Calloc(n, double); // initialized to zero
	for (i = 0; i < n; i++) {
		ss[i] = sqrt(s[i]);
		for (j = 0; j < n; j++) {
			rans[i + j*n] *= s[i];
			rans[j + i*n] *= s[i];
		}
	}
	
	for (i = 0; i < n; i++)
		for (j = 0; j < n; j++)
			if (i != j)
				rans[i + i*n] -= rans[i + j*n]*s[j]/s[i];
	
	R_Free(ss);
	
	UNPROTECT(1);
	
	return ans;
}

SEXP coalescentOdds(SEXP PSI, SEXP LKUP, SEXP PROBS, SEXP CHILDL, SEXP CHILDR, SEXP MINVAL)
{
	int i, psiL, psiR, psiP;
	int A = 0; // number of active lineages
	double r = 0, r2 = 0, S;
	
	double *psiInput = REAL(PSI); // Psi values for each cluster
	int *lkup = INTEGER(LKUP); // per branch index values in psi
	int probs = asInteger(PROBS); // logical whether to return likelihood (0) or logodds (1)
	int *childL = INTEGER(CHILDL); // index of left child
	int *childR = INTEGER(CHILDR); // index of right child
	double minval = asReal(MINVAL); // smallest possible double
	double logMinval = -log(minval);
	
	const int nodes = length(LKUP);
	const int m = length(PSI);
	
	// initialize output
	SEXP ans;
	if (probs) { // return log(observed/expected)
		PROTECT(ans = allocVector(REALSXP, nodes));
	} else { // return negative log-likelihood
		PROTECT(ans = allocVector(REALSXP, 1));
	}
	double *rans = REAL(ans);
	rans[0] = 0;
	
	// initialize variable set max psi = 0 to prevent overflow
	int maxval = 0;
	for (i = 1; i < m; i++)
		if (psiInput[i] > psiInput[maxval])
			maxval = i;
	double psiMax = psiInput[maxval];
	double *psi = R_Calloc(m, double); // initialized to zero
	double *expPsi = R_Calloc(m, double); // initialized to zero
	double *expPsi2 = R_Calloc(m, double); // initialized to zero
	for (i = 0; i < m; i++) {
		psi[i] = psiInput[i] - psiMax;
		expPsi[i] = exp(psi[i]);
		expPsi2[i] = expPsi[i]*expPsi[i];
	}
	
	for (i = nodes - 1; i >= 0; i--) {
		if (childR[i] == 0) { // row is leaf
			// activate leaf (childL)
			psiL = lkup[i] - 1;
			r += expPsi[psiL];
			r2 += expPsi2[psiL];
			A++; // add a child
		} else { // row is merger
			psiL = lkup[childL[i] - 1] - 1;
			psiR = lkup[childR[i] - 1] - 1;
			if (probs) { // ignore likelihood
				rans[childL[i] - 1] = psi[psiL] - log(r) + log(A);
				rans[childR[i] - 1] = psi[psiR] - log(r) + log(A);
			} else if (A > 2) { // more than two active lineages
				S = 0.5*(r*r - r2); // always >= 0
				if (S < minval) { // underflow
					S = logMinval;
				} else {
					S = log(S);
				}
				S = psi[psiL] + psi[psiR] - S;
				if (S >= 0) { // underflow
					rans[0] += logMinval;
				} else {
					rans[0] -= S;
				}
			} // else likelihood is unchanged
			if (i > 0) { // not root
				A--; // deactivate two children, add one parent
				psiP = lkup[i] - 1;
				r += expPsi[psiP] - expPsi[psiL] - expPsi[psiR];
				r2 += expPsi2[psiP] - expPsi2[psiL] - expPsi2[psiR];
			}
		}
	}
	
	R_Free(psi);
	R_Free(expPsi);
	R_Free(expPsi2);
	
	UNPROTECT(1);
	
	return ans;
}
