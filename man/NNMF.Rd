\name{NNMF}
\alias{NNMF}
\title{
Sparse Non-negative Matrix Factorization
}
\description{
Consider the linear system \eqn{\bold{A} \approx \bold{W}\bold{H}} where \eqn{\bold{A} \in  R\textsuperscript{N x M}}, \eqn{W \in R\textsuperscript{N x K}}, and \eqn{H \in R\textsuperscript{K x M}}.  Matrix factorization consists of computing \eqn{\bold{W}} and \eqn{\bold{H}} such that the error with \eqn{\bold{A}} is minimized.  \code{NNMF} solves the problem \eqn{\min{||\bold{A} - \bold{W}\bold{H}||\textsuperscript{2}}} (with optional regularization) subject to the constraints \eqn{W \ge 0} and  \eqn{H \ge 0}.  This implementation factorizes a sparse input matrix \eqn{\bold{A}}, which makes it efficient for large sparse problems.
}
\usage{
NNMF(A,
     K,
     precision = sqrt(.Machine$double.eps),
     tolerance = 1e-04,
     maxIterations = 100,
     ridge = 0,
     ortho = 0,
     lasso = 0,
     processors = 1,
     verbose = TRUE)
}
\arguments{
  \item{A}{
List representing the sparse matrix with integer components i and j, numeric component x.  The fourth component, dimnames, is a list of two components that contains the names for every row (component 1) and column (component 2).  May contain negative (but not missing) values.  Absent indices (i & j pairs) are assumed to have zero value.
}
  \item{K}{
Integer specifying the rank (inner dimensions) of the factorized matrices.
}
  \item{precision}{
Numeric determining the magnitude of difference in all matrix values below which convergence is achieved.
}
  \item{tolerance}{
Numeric giving the relative error in the objective below which iterations terminate.
}
  \item{maxIterations}{
Integer providing the maximum number of allowed iterations.
}
  \item{ridge}{
Either a single numeric giving the L2 (ridge-like) penalty controlling factor magnitude and numerical stability, or two penalties applying to \eqn{W} and \eqn{H}, respectively.  This penalty is intended to prevent scaling drift, where changes in \eqn{W} are offset by reciprocal changes in \eqn{H}.
}
  \item{ortho}{
Either a single numeric giving the penalty for non-orthogonality between factors, or two penalties applying to \eqn{W} and \eqn{H}, respectively.  This penalty encourages less overlap between columns of \eqn{W} and/or rows of \eqn{H}, promoting the formation of distinct factor profiles.
}
  \item{lasso}{
Either a single numeric giving the L1 (LASSO-like) penalty, or two penalties applying to \eqn{W} and \eqn{H}, respectively.  This penalty encourages sparsity in values of \eqn{W} and \eqn{H}.
}
  \item{processors}{
The number of processors to use, or \code{NULL} to automatically detect and use all available processors.
}
  \item{verbose}{
Logical indicating whether to display progress.
}
}
\details{
Matrix factorization decomposes a matrix (\eqn{A}) into the multiplication of two matrices that are typically (much) lower in rank (\code{K}).  Non-negative matrix factorization (\code{NNMF}) additionally requires the two matrices (\eqn{W} and \eqn{H}) to contain zero or positive values.  This is particularly useful for inferring latent structure in data that cannot be negative.

There is a close connection between K-means clustering and non-negative matrix factorization under the least squared objective.  The matrix \eqn{W} can be thought of as containing the cluster centroids, while \eqn{H} contains cluster membership indicators.  In fact, if an orthogonality constraint is imposed on \eqn{H} (i.e., \eqn{HH^T} equals the identity matrix), then non-negative least squares is mathematically equivalent to K-means.

The \code{NNMF} algorithm used here is a sparse version of the method proposed by Lin & Boutros (2020) that makes use of sequential coordinate-wise descent for solving non-negative least squares to alternatively optimize \eqn{W} and \eqn{H}.  A warm start approach based on (sparse) K-means is used to initialize \eqn{W} and \eqn{H}.  The two matrices are optimized, alternating back-and-forth, until the relative error falls below \code{tolerance} or \code{maxIterations} is reached.

The optimization objective includes the sum of squared errors plus regularization penalties controlled by \code{ridge}, \code{ortho}, and \code{lasso}.  These penalties are set to zero by default, but can take on (typically relatively small) positive values to encourage certain properties in the solution.  Their values, as well as the value of \code{K}, can be set through a variety of different approaches.
}
\value{
A list of four components:
  \item{W}{
The left matrix of non-negative values.
}
  \item{H}{
The right matrix of non-negative values.
}
  \item{objective}{
The minimized error including any regularization penalties.
}
  \item{SSE}{
The sum of squared errors of the reconstruction (\eqn{WH}).
}
}
\references{
Lin, X. and Boutros, P. (2020). Optimization and expansion of non-negative matrix factorization.  BMC Bioinformatics, \bold{21(7)}.
}
\author{
Erik Wright \email{Erik.Wright@bcm.edu}
}
\seealso{
\code{\link{NNLS}}
}
\examples{
A <- volcano # example matrix

nonzero <- which(A != 0)
I <- as.vector(row(A))[nonzero]
J <- as.vector(col(A))[nonzero]
X <- as.vector(A)[nonzero]
N <- nrow(A)
M <- ncol(A)

out <- NNMF(list(i=I, j=J, x=X,
dimnames=list(seq_len(N), seq_len(M))),
K=5)

W <- out$W
H <- out$H

length(nonzero) # original number of non-zero values
prod(dim(W)) + prod(dim(H)) # compressed size

layout(matrix(1:2))
image(A, main="Original volcano data")
image(W \%*\% H, main="Reconstructed after NNMF")

# optimize K by the elbow method
Ks <- 1:10
errs <- numeric(length(Ks))
for (i in seq_along(Ks)) {
out <- NNMF(list(i=I, j=J, x=X, dimnames=list(seq_len(N), seq_len(M))),
K=Ks[i], verbose=FALSE)
errs[i] <- out$SSE
}
plot(Ks, errs, xlab="K", ylab="Sum of Squared Errors", main="Elbow curve")
}
