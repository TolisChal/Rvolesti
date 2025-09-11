context("Shake and Bake Sampling test")

library(volesti)

# Helper function to test shake and bake sampling
test_shake_and_bake <- function(P, walk_type, n_points = 50, name_string = "") {
  
  # Test basic sampling
  result <- shake_and_bake_sampling(P, n = n_points, 
                                    random_walk = list("walk" = walk_type))
  
  # Check return structure
  if (!is.list(result) || !all(c("samples", "facets") %in% names(result))) {
    return(0)
  }
  
  samples <- result$samples
  facets <- result$facets
  
  # Check dimensions
  if (ncol(samples) != n_points || length(facets) != n_points) {
    return(0)
  }
  
  if (nrow(samples) != P$dimension()) {
    return(0)
  }
  
  # Check for NaN or infinite values
  if (length(samples[is.nan(samples)]) > 0 || length(samples[is.infinite(samples)]) > 0) {
    return(0)
  }
  
  # Check facet indices are valid
  if (any(facets < 0) || any(facets >= nrow(P$A))) {
    return(0)
  }
  
  # Check that points are approximately on the boundary
  # For each point, check if it lies on the corresponding facet
  tolerance <- 1e-8
  for (i in 1:n_points) {
    point <- samples[, i]
    facet_idx <- facets[i] + 1  # R uses 1-based indexing
    
    # Check if point satisfies the facet equation: A[facet_idx, ] %*% point ≈ b[facet_idx]
    constraint_value <- sum(P$A[facet_idx, ] * point) - P$b[facet_idx]
    if (abs(constraint_value) > tolerance) {
      return(0)
    }
  }
  
  return(1)
}

# Helper function to test parameter variations
test_parameters <- function(P, walk_type) {
  
  # Test with different walk lengths
  result1 <- shake_and_bake_sampling(P, n = 10, 
                                     random_walk = list("walk" = walk_type, "walk_length" = 1))
  result2 <- shake_and_bake_sampling(P, n = 10, 
                                     random_walk = list("walk" = walk_type, "walk_length" = 5))
  
  # Test with burn-in
  result3 <- shake_and_bake_sampling(P, n = 10, 
                                     random_walk = list("walk" = walk_type, "nburns" = 5))
  
  # Check all results are valid
  if (!is.list(result1) || !is.list(result2) || !is.list(result3)) {
    return(0)
  }
  
  if (ncol(result1$samples) != 10 || ncol(result2$samples) != 10 || ncol(result3$samples) != 10) {
    return(0)
  }
  
  return(1)
}

# Test both walk types
walk_types <- c("ShaB", "BiShaB")

for (walk_type in walk_types) {
  
  test_that(paste("Basic", walk_type, "sampling on H-cube"), {
    P <- gen_cube(3, 'H')
    res <- test_shake_and_bake(P, walk_type, 30, paste('H-cube3', walk_type))
    expect_equal(res, 1)
  })
  
  test_that(paste("Basic", walk_type, "sampling on H-simplex"), {
    P <- gen_simplex(4, 'H')
    res <- test_shake_and_bake(P, walk_type, 25, paste('H-simplex4', walk_type))
    expect_equal(res, 1)
  })
  
  test_that(paste("Basic", walk_type, "sampling on H-cross"), {
    P <- gen_cross(3, 'H')
    res <- test_shake_and_bake(P, walk_type, 20, paste('H-cross3', walk_type))
    expect_equal(res, 1)
  })
  
  test_that(paste("Parameter variations for", walk_type), {
    P <- gen_cube(3, 'H')
    res <- test_parameters(P, walk_type)
    expect_equal(res, 1)
  })
}

# Test error handling
test_that("Error handling for invalid inputs", {
  P <- gen_cube(3, 'H')
  
  # Test invalid walk type
  expect_error(shake_and_bake_sampling(P, n = 10, 
                                       random_walk = list("walk" = "InvalidWalk")))
  
  # Test invalid number of points
  expect_error(shake_and_bake_sampling(P, n = 0))
  expect_error(shake_and_bake_sampling(P, n = -5))
  
  # Test invalid walk_length
  expect_error(shake_and_bake_sampling(P, n = 10, 
                                       random_walk = list("walk" = "ShaB", "walk_length" = 0)))
  
  # Test invalid nburns
  expect_error(shake_and_bake_sampling(P, n = 10, 
                                       random_walk = list("walk" = "ShaB", "nburns" = -1)))
})

# Test with custom starting point and facet
test_that("Custom starting point and facet", {
  P <- gen_cube(3, 'H')
  
  # Use a point on the boundary (e.g., [1, 0, 0] on facet 0 of unit cube)
  boundary_point <- c(1, 0, 0)
  facet_idx <- 0  # First constraint: x1 <= 1
  
  result <- shake_and_bake_sampling(P, n = 10, 
                                    random_walk = list("walk" = "ShaB",
                                                       "starting_point" = boundary_point,
                                                       "facet_idx" = facet_idx))
  
  expect_equal(ncol(result$samples), 10)
  expect_equal(length(result$facets), 10)
  expect_true(all(is.finite(result$samples)))
})

# Test reproducibility with seed
test_that("Reproducibility with seed", {
  P <- gen_cube(3, 'H')
  
  result1 <- shake_and_bake_sampling(P, n = 10, seed = 123)
  result2 <- shake_and_bake_sampling(P, n = 10, seed = 123)
  
  # Results should be identical with same seed
  expect_equal(result1$samples, result2$samples)
  expect_equal(result1$facets, result2$facets)
})

# Test with higher dimensions
test_that("Higher dimensional polytopes", {
  P <- gen_cube(5, 'H')
  
  for (walk_type in c("ShaB", "BiShaB")) {
    result <- shake_and_bake_sampling(P, n = 15, 
                                      random_walk = list("walk" = walk_type))
    
    expect_equal(ncol(result$samples), 15)
    expect_equal(nrow(result$samples), 5)
    expect_equal(length(result$facets), 15)
    expect_true(all(is.finite(result$samples)))
  }
})

# Performance test with larger sample size
test_that("Larger sample size", {
  P <- gen_cube(3, 'H')
  
  result <- shake_and_bake_sampling(P, n = 100, 
                                    random_walk = list("walk" = "ShaB"))
  
  expect_equal(ncol(result$samples), 100)
  expect_equal(length(result$facets), 100)
  expect_true(all(is.finite(result$samples)))
  
  # Check that we get points on different facets
  unique_facets <- unique(result$facets)
  expect_true(length(unique_facets) > 1)
})

# Test PSRF (Potential Scale Reduction Factor) for sampling quality
test_that("PSRF test for sampling quality", {
  P <- gen_cube(4, 'H')  # 4D cube for meaningful PSRF analysis
  
  # Generate a larger sample for both walk types to assess convergence
  n_samples <- 200
  
  for (walk_type in c("ShaB", "BiShaB")) {
    result <- shake_and_bake_sampling(P, n = n_samples, 
                                      random_walk = list("walk" = walk_type,
                                                         "walk_length" = 2,
                                                         "nburns" = 20))
    
    # Extract samples matrix (transpose to have samples as rows)
    samples_matrix <- t(result$samples)
    
    # Calculate PSRF using psrf_univariate function
    psrf_scores <- psrf_univariate(samples_matrix, method = "normal")
    
    # Check that maximum PSRF score is < 1.1 (indicating good convergence)
    max_psrf <- max(psrf_scores)
    
    expect_true(max_psrf < 1.1, 
                info = paste("PSRF test failed for", walk_type, "walk. Max PSRF:", max_psrf))
    
    # Also check that all individual scores are reasonable
    expect_true(all(psrf_scores < 1.2), 
                info = paste("Some PSRF scores too high for", walk_type, "walk"))
    
    # Ensure no NaN or infinite PSRF values
    expect_true(all(is.finite(psrf_scores)), 
                info = paste("Non-finite PSRF scores for", walk_type, "walk"))
  }
})
