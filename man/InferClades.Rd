\name{InferClades}
\alias{InferClades}
\title{
Infer Phylogenetic Clades Based on Coalescent Propensity
}
\description{
Annotates a time tree with shifts in the relative propensity for lineages to coalesce.  Returns the input tree with shifts demarcating the evolution of new clades.
}
\usage{
InferClades(x,
            informationCriterion = "BIC",
            verbose = TRUE)
}
\arguments{
  \item{x}{
An object of class \code{dendrogram} representing a dated, rooted, and strictly bifurcating phylogenetic tree with branch lengths representing time.
}
  \item{informationCriterion}{
Character string specifying which information criterion (i.e., \code{"AIC"} or \code{"BIC"}) to use in determining the number of clades, or an integer specifying the number of clades to fit.
}
  \item{verbose}{
Logical indicating whether to display progress.
}
}
\details{
The shape of phylogenetic trees can provide valuable clues about evolutionary processes.  Under the neutral coalescent, all lineages have an equal probability of coalescing (i.e., branches merging), resulting in relatively balanced trees.  Deviations from neutrality provide evidence for population structure, biased sampling, or natural selection.  For example, the evolution of a fitter lineage may result in an expansion in its relative abundance that imbalances the tree.  These changes in coalescent rate can be used to pinpoint the evolution of new clades and estimate their relative advantage.

\code{InferClades} uses maximum likelihood estimation to fit a coalescent-based model to a time calibrated phylogeny.  Its objective is to identify clades with higher (or lower) likelihood of having descendants.  The model optimizes the propensity for lineages (branches) to merge relative to other lineages present at the same time (Volz and Didelot, 2026).  \code{InferClades} uses a heuristic algorithm to determine the number and location of discrete shifts in coalescent propensity on the input timetree (\code{x}).  These shifts effectively cut the tree into clades of related coalescence patterns (and, possibly, growth rates).

The model consists of two components:  (a) the likelihood of the observed coalescence, which is defined as the probability two lineages coalesced relative to all other active lineages given their coalescent propensities (Volz and Didelot, 2026), and (b) the likelihood of the shifts, which is given by (the product of) the proportion of total tree length encompassed by the branch undergoing each shift.  This modeling framework reflects the fact that longer branches span more time, so a shift in coalescent propensity is more likely.  Therefore, the model incorporates both topology and branch lengths, and the overall likelihood depends on only a single free parameter per shift.

Models with increasing numbers of shifts are fitted to the tree until the \code{informationCriterion} is met.  The default, \code{"BIC"} typically fits fewer shifts per tree than when \code{informationCriterion} is \code{"AIC"}.  It is also possible to specify a number of shifts, i.e., one less than the number of clades.  The model implemented here differs from the published approach (Volz and Didelot, 2026) in that it is fully likelihood based, and its statistical framework is free of tunable hyperparameters.  Also, coalescence rate is modeled as a heritable property but with discrete shifts rather than assuming Gaussian variability.  Discrete shifts have the advantage of cutting the tree into clades without requiring a subsequent clustering step.

Coalescent propensity is given as the log transformed odds ratio that a lineage will coalesce relative to other lineages present at the same point in time (i.e., the variable \eqn{\psi} in Volz & Didelot, 2026).  Only inferred shifts in coalescent propensity are recorded in the output, but it is straightforward to determine the value of coalescent propensity at any branch by accumulating the shifts starting from the root (defined as zero).  Shifts represent predictable changes in the relative proportions of clades and demarcate the origin of new clades on the tree.  Therefore, other genotypic/phenotypic changes that occurred on the same branch as a shift are potentially of biological interest.

Coalescent propensity is difficult to compare across lineages at different time points, since it is relative to the propensity of other lineages present at the same time.  For this reason, the log-odds of coalescence is annotated on every branch in the returned tree, and it provides the chance a given lineage will coalesce relative to other lineages present at the time of coalescence.  Since the log of the odds is provided, values above zero imply a higher chance of coalescence and below zero a lower chance.  The log-odds is indicative of where new lineages will arise on the tree, in that a higher log-odds suggests new lineages will arise on a branch.

An advantage of this modeling approach is that coalescence odds are independent of fluctuations in population size.  This feature allows results to be interpreted independently of changes in population size over time.  Additional information beyond the tree is required to interpret the log-odds as a proxy for absolute growth rate or fitness.  The interplay of many factors could contribute to retrospective shifts -- in particular sampling biases among lineages could induce artifactual shifts.  If potential confounders (such as sampling location) are known, a test for association with clade assignments may reveal previously unknown sampling biases.

In principle, the coalescence-based approach employed here is applicable to any phylogenetic tree, assuming a null model of equal coalescent propensity across lineages.  However, interpretation is facilitated by analyzing trees representing populations of the same species.  The method was originally intended to be applied to co-circulating pathogen lineages with random sampling and an accurately dated phylogeny.  In such cases, the resulting clades may provide insights into phylodynamics, arising variants of concern, and traits underlying clade-level changes in pathogenicity.
}
\value{
The input dendrogram object annotated with ``shift'' and ``logodds'' attributes on nodes.

Each node where there is a shift represents the inferred evolution of a new clade along the preceding branch, with the root node always having a shift of zero.  The value of ``shift'' equals the fitted change in log(coalescent propensity) from the parent node, which can be added from root-to-tips to determine the value at any node.  Positive shifts imply an increase in coalescent propensity for child nodes and vice versa for negative shifts.

The value of ``logodds'' gives the log-odds that a specific lineage (branch) coalesces relative to the neutral expectation at the observed time of coalescence.  A log-odds value greater than zero at a node implies the preceding branch is more likely to coalesce than other branches that exist at the same time and vice versa for negative values.
}
\references{
Volz E. and Didelot X. (2026) Quantifying the predictability of evolution by analysis of coalescent rate variation. \emph{Molecular Biology and Evolution}, \bold{43}, 1-13.
}
\author{
Erik Wright \email{Erik.Wright@bcm.edu}
}
\seealso{
\code{\link{DateTree}}, \code{\link{InferDemography}}, \code{\link{InferRecombination}}, \code{\link{InferSelection}}

Run \code{vignette("PopulationGenetics", package = "DECIPHER")} to see a related vignette.
}
\examples{
# construct the input timetree
fpath <- system.file("extdata", "SARS-CoV-2.newick.gz", package="DECIPHER")
tree <- ReadDendrogram(fpath)
# parse sampling dates from labels
times <- labels(tree)
times <- setNames(sapply(strsplit(times, " "), tail, n=1),
	times)
times <- as.Date(times)
times <- times - as.Date("2020-01-01")
times <- setNames(as.numeric(times), names(times))
times <- 2020 + times/365
head(times) # sampling year
# time calibrate the phylogeny
timetree <- DateTree(tree, times)

# infer clades on the timetree
output <- InferClades(timetree)

# label shifts in coalescent propensity on the tree
timeRange <- rev(range(attr(output, "height"),
	rapply(output, attr, which="height")))
plot(dendrapply(output,
	function(subtree) {
		if (is.null(attr(subtree, "shift"))) {
			attr(subtree, "edgetext") <- NULL
		} else {
			attr(subtree, "edgetext") <- formatC(attr(subtree, "shift"))
		}
		subtree
	}),
	leaflab="none",
	ylim=timeRange,
	edge.root=FALSE)

# color branches by log-odds of coalescing
colors <- colorRampPalette(c("blue", "gray", "red"))(7)
plot(dendrapply(output,
	function(subtree) {
		col <- attr(subtree, "logodds")
		col <- round(col + 4) # offset to middle
		col <- pmin(pmax(col, 1), 7)
		col <- list(col=colors[col])
		attr(subtree, "edgetext") <- NULL
		attr(subtree, "edgePar") <- col
		subtree
	}),
	leaflab="none",
	ylim=timeRange)

# color branches by inferred lineage
.colorClades <- function(x, num) {
	count <<- count + 1
	if (!is.null(attr(x, "shift")))
		num <- clade <<- clade + 1
	attr(x, "edgetext") <- NULL
	attr(x, "edgePar") <- list(col=num)
	if (!is.leaf(x))
		x[] <- lapply(x, .colorClades, num)
	x
}
count <- 0
clade <- 0
plot(.colorClades(output), # separated colors are clades
	leaflab="none",
	ylim=timeRange)
count # total number of nodes
clade # total number of clades
}
