library(testthat)
library(gUtils)
library(Matrix)

setDTthreads(1)

## gGnome issue #164: convex.basis() died with
##   Error in if (... > maxchunks) { : argument is of length zero
## because a row-reduction of its k x nrow(A) "exclude" matrices dropped to a
## plain vector, so nrow() returned NULL.  The same defect class killed
## all.paths(A, exclude = ...) with
##   'x' must be an array of at least two dimensions
## in rowSums(exclude.range).  Both are regressed by the tests below.
##
## NB the exclusion semantics of convex.basis, taken from its code: a basis
## vector is DROPPED when it intersects a non-zero entry of exclude.range /
## exclude.basis, so excluding one vertex of a cycle removes the whole cycle
## and the function returns its "nothing found" value, a 1 x 1 NA matrix.

## directed 4-cycle 1 -> 2 -> 3 -> 4 -> 1, as an n x m signed incidence matrix
## (one row per vertex, one signed column per edge)
cycle.incidence = function() {
    A = matrix(0, 4, 4)
    A[cbind(1:4, 1:4)] = -1            ## tails
    A[cbind(c(2, 3, 4, 1), 1:4)] = 1   ## heads
    A
}

## the same cycle as a binary adjacency matrix (A[i, j] = 1 for edge i -> j)
cycle.adjacency = function() {
    B = matrix(0, 4, 4)
    B[cbind(1:4, c(2, 3, 4, 1))] = 1
    B
}

test_that('convex.basis returns the single cycle of a directed 4-cycle', {
    K = convex.basis(cycle.incidence())
    expect_equal(dim(K), c(4, 1))
    expect_true(all(K == 1))
})

test_that('convex.basis tolerates a single-row exclude.range (gGnome #164)', {
    A = cycle.incidence()
    ex = matrix(0, 1, nrow(A))
    ex[1, 1] = 1
    ## pre-fix: "argument is of length zero" from the nrow(exclude.range) guard
    K = expect_no_error(convex.basis(A, exclude.range = ex))
    ## the pattern touches every basis vector of the cycle, so none survive
    expect_true(all(is.na(K)))

    ## a pattern that no basis vector touches leaves the cycle alone
    ex.none = matrix(0, 1, nrow(A))
    K.all = expect_no_error(convex.basis(A, exclude.range = ex.none))
    expect_equal(dim(K.all), c(4, 1))
    expect_true(all(K.all == 1))
})

test_that('convex.basis tolerates a single-row exclude.basis (gGnome #164)', {
    A = cycle.incidence()
    ## excludes are over edges (columns of A)
    eb = matrix(0, 1, ncol(A))
    K = expect_no_error(convex.basis(A, exclude.basis = eb))
    expect_equal(dim(K), c(4, 1))
    expect_true(all(K == 1))

    ## a pattern on edge 1, which the cycle uses, removes it
    eb[1, 1] = 1
    K.empty = expect_no_error(convex.basis(A, exclude.basis = eb))
    expect_true(all(is.na(K.empty)))
})

test_that('all.paths accepts a single-row exclude matrix (gGnome #164)', {
    B = cycle.adjacency()
    ## exclude is k x nrow(A): here a one-vertex pattern
    ex = matrix(0, 1, nrow(B))
    ex[1, 1] = 1
    ## pre-fix: "'x' must be an array of at least two dimensions" in
    ## rowSums(exclude.range)
    ap = expect_no_error(all.paths(B, exclude = ex))
    expect_true(is.list(ap))
    expect_true(all(c('cycles', 'paths') %in% names(ap)))

    ## with no exclusion, the 4-cycle is reported as a cycle over all vertices
    ap.all = all.paths(B)
    expect_equal(length(ap.all$cycles), 1)
    expect_equal(sort(ap.all$cycles[[1]]), 1:4)

    ## excluding one vertex removes the cycle (see the semantics note above)
    expect_null(ap$cycles)
})
