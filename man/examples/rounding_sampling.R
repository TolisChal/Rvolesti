# Examples for rounding_sampling_full_dim function
# This function samples from lower-dimensional polytopes by computing the full-dimensional
# projection, rounding with inscribed ellipsoid methods, and sampling with accelerated billiard walk

# Load required libraries
library(Matrix)

# Example 1: Simple 2D line segment
# Polytope: x + y = 1, 0 <= x <= 1, 0 <= y <= 1
# This represents a line segment from (0,1) to (1,0)

cat("Example 1: 2D Line Segment\n")
cat("==========================\n")

# Equality constraint: x + y = 1
Aeq <- sparseMatrix(i = 1, j = 1:2, x = c(1, 1), dims = c(1, 2))
beq <- c(1)

# Inequality constraints: 0 <= x <= 1, 0 <= y <= 1
# Written as: -x <= 0, -y <= 0, x <= 1, y <= 1
Aineq <- matrix(c(-1, 0,   # -x <= 0
                  0, -1,   # -y <= 0  
                  1, 0,    # x <= 1
                  0, 1),   # y <= 1
                nrow = 4, ncol = 2, byrow = TRUE)
bineq <- c(0, 0, 1, 1)

# Create HpolytopeSparse object
P1 <- HpolytopeSparse(Aeq = Aeq, beq = beq, Aineq = Aineq, bineq = bineq)

# Sample points using different methods
methods <- c("max_ellipsoid", "log_barrier", "volumetric_barrier", "vaidya_barrier")
results1 <- list()

for (method in methods) {
  cat("Sampling with method:", method, "\n")
  result <- rounding_sampling_full_dim(P1, 
                                       numpoints = 1000,
                                       method = method,
                                       seed = 42)
  results1[[method]] <- result
  
  # Verify constraint satisfaction
  samples <- result$samples
  constraint_vals <- colSums(samples)  # x + y should equal 1
  constraint_error <- max(abs(constraint_vals - 1))
  
  cat("  - Generated", ncol(samples), "samples\n")
  cat("  - Max constraint error:", sprintf("%.2e", constraint_error), "\n")
  cat("  - Sample range: x in [", sprintf("%.3f", min(samples[1,])), ",", 
      sprintf("%.3f", max(samples[1,])), "], y in [", sprintf("%.3f", min(samples[2,])), 
      ",", sprintf("%.3f", max(samples[2,])), "]\n")
  cat("\n")
}

# Visualize results (if plotting is available)
if (requireNamespace("graphics", quietly = TRUE)) {
  par(mfrow = c(2, 2), mar = c(4, 4, 3, 1))
  for (method in methods) {
    samples <- results1[[method]]$samples
    plot(samples[1,], samples[2,], 
         main = paste("Method:", method),
         xlab = "x", ylab = "y", 
         pch = 20, cex = 0.5, col = "blue",
         xlim = c(-0.1, 1.1), ylim = c(-0.1, 1.1))
    
    # Add constraint line x + y = 1
    abline(a = 1, b = -1, col = "red", lwd = 2, lty = 2)
    
    # Add boundary lines
    abline(v = c(0, 1), col = "gray", lty = 3)
    abline(h = c(0, 1), col = "gray", lty = 3)
  }
  par(mfrow = c(1, 1))
}

cat("\n" %+% rep("=", 50) %+% "\n")

# Example 2: 3D Triangle in 3D Space  
# Polytope: x + y + z = 1.5, 0 <= x,y,z <= 1
# This represents a triangular region in 3D space

cat("Example 2: 3D Triangular Region\n")
cat("===============================\n")

# Equality constraint: x + y + z = 1.5
Aeq2 <- sparseMatrix(i = 1, j = 1:3, x = c(1, 1, 1), dims = c(1, 3))
beq2 <- c(1.5)

# Inequality constraints: 0 <= x,y,z <= 1
Aineq2 <- rbind(-diag(3),  # -x,-y,-z <= 0
                diag(3))   # x,y,z <= 1
bineq2 <- c(rep(0, 3), rep(1, 3))

P2 <- HpolytopeSparse(Aeq = Aeq2, beq = beq2, Aineq = Aineq2, bineq = bineq2)

# Sample with max_ellipsoid method
result2 <- rounding_sampling_full_dim(P2, 
                                      numpoints = 2000,
                                      method = "max_ellipsoid",
                                      walkL = 10,
                                      nburns = 200,
                                      seed = 123)

samples2 <- result2$samples

# Verify constraints
constraint_vals2 <- colSums(samples2)
constraint_error2 <- max(abs(constraint_vals2 - 1.5))
bounds_satisfied <- all(samples2 >= -1e-10) && all(samples2 <= 1 + 1e-10)

cat("3D Triangle Results:\n")
cat("  - Generated", ncol(samples2), "samples\n") 
cat("  - Max constraint error (x+y+z=1.5):", sprintf("%.2e", constraint_error2), "\n")
cat("  - Bounds satisfied (0 <= x,y,z <= 1):", bounds_satisfied, "\n")
cat("  - Sample statistics:\n")
for (i in 1:3) {
  coord_name <- c("x", "y", "z")[i]
  cat("    ", coord_name, ": mean =", sprintf("%.3f", mean(samples2[i,])), 
      ", std =", sprintf("%.3f", sd(samples2[i,])), 
      ", range = [", sprintf("%.3f", min(samples2[i,])), ",", 
      sprintf("%.3f", max(samples2[i,])), "]\n")
}

cat("\n" %+% rep("=", 50) %+% "\n")

# Example 3: Metabolic Network Constraint (More Realistic Example)
# Simulate a simple metabolic flux balance constraint
# v1 + v2 - v3 = 0 (mass balance), v1,v2,v3 >= 0, v1,v2 <= 10

cat("Example 3: Metabolic Flux Balance\n")
cat("==================================\n")

# Equality constraint: v1 + v2 - v3 = 0 (steady state)
Aeq3 <- sparseMatrix(i = 1, j = 1:3, x = c(1, 1, -1), dims = c(1, 3))
beq3 <- c(0)

# Inequality constraints: v1,v2,v3 >= 0, v1,v2 <= 10
Aineq3 <- matrix(c(-1, 0, 0,   # -v1 <= 0
                   0, -1, 0,   # -v2 <= 0  
                   0, 0, -1,   # -v3 <= 0
                   1, 0, 0,    # v1 <= 10
                   0, 1, 0),   # v2 <= 10
                 nrow = 5, ncol = 3, byrow = TRUE)
bineq3 <- c(0, 0, 0, 10, 10)

P3 <- HpolytopeSparse(Aeq = Aeq3, beq = beq3, Aineq = Aineq3, bineq = bineq3)

# Sample fluxes
result3 <- rounding_sampling_full_dim(P3,
                                      numpoints = 1500,
                                      method = "volumetric_barrier",
                                      walkL = 15,
                                      seed = 456)

samples3 <- result3$samples

# Analyze metabolic flux results
flux_balance <- samples3[1,] + samples3[2,] - samples3[3,]  # Should be ~0
balance_error <- max(abs(flux_balance))

cat("Metabolic Flux Results:\n")
cat("  - Generated", ncol(samples3), "flux samples\n")
cat("  - Max flux balance error:", sprintf("%.2e", balance_error), "\n")
cat("  - Flux statistics:\n")

flux_names <- c("v1", "v2", "v3")
for (i in 1:3) {
  flux <- samples3[i,]
  cat("    ", flux_names[i], ": mean =", sprintf("%.3f", mean(flux)),
      ", std =", sprintf("%.3f", sd(flux)),
      ", range = [", sprintf("%.3f", min(flux)), ",", 
      sprintf("%.3f", max(flux)), "]\n")
}

# Check flux correlations (expected due to the constraint v1+v2=v3)
if (requireNamespace("stats", quietly = TRUE)) {
  corr_matrix <- cor(t(samples3))
  cat("  - Flux correlations:\n")
  cat("    cor(v1,v2) =", sprintf("%.3f", corr_matrix[1,2]), "\n")
  cat("    cor(v1,v3) =", sprintf("%.3f", corr_matrix[1,3]), "\n") 
  cat("    cor(v2,v3) =", sprintf("%.3f", corr_matrix[2,3]), "\n")
}

cat("\n" %+% rep("=", 50) %+% "\n")

# Example 4: Convergence Diagnostics with PSRF
cat("Example 4: Convergence Diagnostics\n")
cat("===================================\n")

# Use the same 3D triangle from Example 2
# Generate multiple chains to check convergence

n_chains <- 4
chains <- vector("list", n_chains)

cat("Generating", n_chains, "independent chains for convergence analysis...\n")

for (i in 1:n_chains) {
  cat("  Chain", i, "...")
  result <- rounding_sampling_full_dim(P2,
                                       numpoints = 1000,
                                       method = "max_ellipsoid", 
                                       walkL = 10,
                                       nburns = 100,
                                       seed = 1000 + i)
  chains[[i]] <- t(result$samples)  # Convert to row format for PSRF
  cat(" done\n")
}

# Calculate PSRF (Potential Scale Reduction Factor) for convergence assessment
psrf_values <- numeric(3)

for (j in 1:3) {
  # Extract coordinate j from all chains
  coord_chains <- lapply(chains, function(chain) chain[, j])
  chain_matrix <- do.call(cbind, coord_chains)
  
  # Calculate PSRF 
  psrf_values[j] <- psrf_univariate(chain_matrix)
}

cat("\nConvergence Diagnostics (PSRF):\n")
coord_names <- c("x", "y", "z")
for (j in 1:3) {
  status <- ifelse(psrf_values[j] < 1.1, "GOOD", "NEEDS MORE SAMPLING")
  cat("  ", coord_names[j], ": PSRF =", sprintf("%.4f", psrf_values[j]), 
      " (", status, ")\n")
}

if (all(psrf_values < 1.1)) {
  cat("\n✓ All chains have converged well (PSRF < 1.1)\n")
} else {
  cat("\n⚠ Some chains may need more burn-in or longer sampling\n")
}

cat("\n" %+% rep("=", 50) %+% "\n")

# Example 5: Comparing Transformation Matrices
cat("Example 5: Understanding the Transformation\n")
cat("==========================================\n")

# Use a simple example to understand the transformation components
result_detailed <- rounding_sampling_full_dim(P1,
                                              numpoints = 100,
                                              method = "max_ellipsoid",
                                              seed = 789)

cat("Transformation Analysis (2D line segment example):\n")
cat("Original polytope: x + y = 1, 0 <= x,y <= 1\n\n")

cat("1. Full-dimensional projection:\n")
cat("   - A_full dimensions:", dim(result_detailed$A_full), "\n")
cat("   - b_full dimensions:", length(result_detailed$b_full), "\n")
cat("   - Shift vector:", sprintf("%.3f", result_detailed$shift), "\n")
cat("   - Nullspace matrix N dimensions:", dim(result_detailed$N), "\n")

# Show how points are transformed
original_samples <- result_detailed$samples
cat("\n2. Sample verification:\n")
cat("   - Generated", ncol(original_samples), "samples in original space\n")
cat("   - All samples satisfy x + y = 1:", 
    all(abs(colSums(original_samples) - 1) < 1e-10), "\n")
cat("   - Sample range in original coordinates:\n")
cat("     x: [", sprintf("%.3f", min(original_samples[1,])), ",", 
    sprintf("%.3f", max(original_samples[1,])), "]\n")
cat("     y: [", sprintf("%.3f", min(original_samples[2,])), ",", 
    sprintf("%.3f", max(original_samples[2,])), "]\n")

cat("\n" %+% rep("=", 50) %+% "\n")
cat("Examples completed! The rounding_sampling_full_dim function successfully\n")
cat("samples from lower-dimensional polytopes by:\n")
cat("1. Computing the full-dimensional projection using nullspace methods\n")
cat("2. Rounding the polytope with inscribed ellipsoid techniques\n") 
cat("3. Sampling uniformly with accelerated billiard walk\n")
cat("4. Transforming samples back to the original constraint space\n")
