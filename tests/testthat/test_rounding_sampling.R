context("rounding_sampling_full_dim")

library(testthat)

test_that("rounding_sampling_full_dim works with basic example", {
  skip_on_cran()
  
  # Create a simple lower dimensional polytope: x1 + x2 = 1, x1 >= 0, x2 >= 0, x1 <= 1, x2 <= 1
  # Equality constraint: x1 + x2 = 1
  Aeq <- Matrix::sparseMatrix(i = 1, j = 1:2, x = c(1, 1), dims = c(1, 2))
  beq <- c(1)
  
  # Inequality constraints: x1 >= 0, x2 >= 0, x1 <= 1, x2 <= 1
  # Written as: -x1 <= 0, -x2 <= 0, x1 <= 1, x2 <= 1
  Aineq <- matrix(c(-1, 0, 0, -1, 1, 0, 0, 1), nrow = 4, ncol = 2, byrow = TRUE)
  bineq <- c(0, 0, 1, 1)
  
  # Create HpolytopeSparse object
  P <- HpolytopeSparse(Aeq = Aeq, beq = beq, Aineq = Aineq, bineq = bineq)
  
  # Test basic functionality
  result <- rounding_sampling_full_dim(P, numpoints = 100, seed = 42)
  
  expect_true(is.list(result))
  expect_true("samples" %in% names(result))
  expect_true("A_full" %in% names(result))
  expect_true("b_full" %in% names(result))
  expect_true("shift" %in% names(result))
  expect_true("N" %in% names(result))
  
  # Check dimensions
  samples <- result$samples
  expect_equal(nrow(samples), 2)  # original dimension
  expect_equal(ncol(samples), 100)  # number of points
  
  # Check that samples approximately satisfy the equality constraint x1 + x2 = 1
  constraint_values <- colSums(samples)
  expect_true(all(abs(constraint_values - 1) < 1e-10))
  
  # Check that samples satisfy inequality constraints
  expect_true(all(samples[1, ] >= -1e-10))  # x1 >= 0
  expect_true(all(samples[2, ] >= -1e-10))  # x2 >= 0
  expect_true(all(samples[1, ] <= 1 + 1e-10))  # x1 <= 1
  expect_true(all(samples[2, ] <= 1 + 1e-10))  # x2 <= 1
})

test_that("rounding_sampling_full_dim works with different methods", {
  skip_on_cran()
  
  # Create a 3D polytope with one equality constraint: x1 + x2 + x3 = 2
  # And box constraints: 0 <= xi <= 1 for i=1,2,3
  Aeq <- Matrix::sparseMatrix(i = 1, j = 1:3, x = c(1, 1, 1), dims = c(1, 3))
  beq <- c(2)
  
  # Inequality constraints: xi >= 0 and xi <= 1 for i=1,2,3
  Aineq <- rbind(diag(-1, 3), diag(1, 3))  # -xi <= 0 and xi <= 1
  bineq <- c(rep(0, 3), rep(1, 3))
  
  P <- HpolytopeSparse(Aeq = Aeq, beq = beq, Aineq = Aineq, bineq = bineq)
  
  methods <- c("max_ellipsoid", "log_barrier", "volumetric_barrier", "vaidya_barrier")
  
  for (method in methods) {
    result <- rounding_sampling_full_dim(P, numpoints = 50, method = method, seed = 123)
    
    expect_true(is.list(result))
    expect_true("samples" %in% names(result))
    
    samples <- result$samples
    expect_equal(nrow(samples), 3)
    expect_equal(ncol(samples), 50)
    
    # Check equality constraint
    constraint_values <- colSums(samples)
    expect_true(all(abs(constraint_values - 2) < 1e-8), 
                info = paste("Method:", method, "failed equality constraint"))
    
    # Check inequality constraints
    expect_true(all(samples >= -1e-8), 
                info = paste("Method:", method, "failed lower bounds"))
    expect_true(all(samples <= 1 + 1e-8), 
                info = paste("Method:", method, "failed upper bounds"))
  }
})

test_that("rounding_sampling_full_dim with custom parameters", {
  skip_on_cran()
  
  # Simple 2D example: x + y = 0.5, 0 <= x <= 1, 0 <= y <= 1  
  Aeq <- Matrix::sparseMatrix(i = 1, j = 1:2, x = c(1, 1), dims = c(1, 2))
  beq <- c(0.5)
  
  Aineq <- matrix(c(-1, 0, 0, -1, 1, 0, 0, 1), nrow = 4, ncol = 2, byrow = TRUE)
  bineq <- c(0, 0, 1, 1)
  
  P <- HpolytopeSparse(Aeq = Aeq, beq = beq, Aineq = Aineq, bineq = bineq)
  
  # Test with custom parameters
  result <- rounding_sampling_full_dim(P, 
                                       numpoints = 200,
                                       method = "max_ellipsoid",
                                       walkL = 5,
                                       nburns = 50,
                                       max_iterations = 3,
                                       max_eig_ratio = 5.0,
                                       seed = 456)
  
  expect_true(is.list(result))
  expect_equal(ncol(result$samples), 200)
  
  # Check constraint satisfaction
  constraint_values <- colSums(result$samples)
  expect_true(all(abs(constraint_values - 0.5) < 1e-10))
})

test_that("rounding_sampling_full_dim PSRF diagnostic test", {
  skip_on_cran()
  
  # Create a 3D polytope: x + y + z = 1.5, 0 <= x,y,z <= 1
  Aeq <- Matrix::sparseMatrix(i = 1, j = 1:3, x = c(1, 1, 1), dims = c(1, 3))
  beq <- c(1.5)
  
  Aineq <- rbind(diag(-1, 3), diag(1, 3))
  bineq <- c(rep(0, 3), rep(1, 3))
  
  P <- HpolytopeSparse(Aeq = Aeq, beq = beq, Aineq = Aineq, bineq = bineq)
  
  # Generate multiple chains for PSRF diagnostic
  n_chains <- 4
  n_samples <- 1000
  chains <- vector("list", n_chains)
  
  for (i in 1:n_chains) {
    result <- rounding_sampling_full_dim(P, 
                                         numpoints = n_samples,
                                         method = "max_ellipsoid",
                                         walkL = 10,
                                         nburns = 100,
                                         seed = 100 + i)
    chains[[i]] <- t(result$samples)  # psrf expects samples in rows
  }
  
  # Combine chains into array format expected by psrf_univariate
  # psrf_univariate expects a list of matrices where each matrix is one chain
  
  # Calculate PSRF for each coordinate
  psrf_values <- numeric(3)
  
  for (j in 1:3) {
    # Extract coordinate j from all chains
    coord_chains <- lapply(chains, function(chain) chain[, j])
    
    # Convert to matrix format for psrf_univariate (chains as columns)
    chain_matrix <- do.call(cbind, coord_chains)
    
    # Calculate PSRF for this coordinate
    psrf_result <- psrf_univariate(chain_matrix)
    psrf_values[j] <- psrf_result
  }
  
  # Test that PSRF values are reasonable (< 1.1 indicates good convergence)
  expect_true(all(psrf_values < 1.1), 
              info = paste("PSRF values:", paste(round(psrf_values, 3), collapse = ", ")))
  
  # Additional check: PSRF should be >= 1.0 by definition
  expect_true(all(psrf_values >= 1.0))
  
  # Print PSRF values for debugging
  cat("\nPSRF values for coordinates 1, 2, 3:", round(psrf_values, 4), "\n")
})

test_that("rounding_sampling_full_dim handles edge cases", {
  skip_on_cran()
  
  # Test with no equality constraints (full dimensional case)
  # Simple 2D box: 0 <= x <= 1, 0 <= y <= 1
  Aeq <- Matrix::sparseMatrix(i = integer(0), j = integer(0), x = numeric(0), dims = c(0, 2))
  beq <- numeric(0)
  
  Aineq <- matrix(c(-1, 0, 0, -1, 1, 0, 0, 1), nrow = 4, ncol = 2, byrow = TRUE)
  bineq <- c(0, 0, 1, 1)
  
  P <- HpolytopeSparse(Aeq = Aeq, beq = beq, Aineq = Aineq, bineq = bineq)
  
  result <- rounding_sampling_full_dim(P, numpoints = 100, seed = 789)
  
  expect_true(is.list(result))
  expect_equal(ncol(result$samples), 100)
  
  # Check bounds
  expect_true(all(result$samples >= -1e-10))
  expect_true(all(result$samples <= 1 + 1e-10))
})

test_that("rounding_sampling_full_dim error handling", {
  skip_on_cran()
  
  # Create a valid polytope
  Aeq <- Matrix::sparseMatrix(i = 1, j = 1:2, x = c(1, 1), dims = c(1, 2))
  beq <- c(1)
  Aineq <- matrix(c(-1, 0, 0, -1, 1, 0, 0, 1), nrow = 4, ncol = 2, byrow = TRUE)
  bineq <- c(0, 0, 1, 1)
  
  P <- HpolytopeSparse(Aeq = Aeq, beq = beq, Aineq = Aineq, bineq = bineq)
  
  # Test invalid number of points
  expect_error(rounding_sampling_full_dim(P, numpoints = 0))
  expect_error(rounding_sampling_full_dim(P, numpoints = -5))
  
  # Test invalid method
  expect_error(rounding_sampling_full_dim(P, numpoints = 100, method = "invalid_method"))
})
