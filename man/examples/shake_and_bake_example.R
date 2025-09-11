# Example usage of shake_and_bake_sampling function

library(volesti)

# Create a 3D unit cube
P <- gen_cube(3, 'H')

# Sample 100 boundary points using Shake and Bake walk
result1 <- shake_and_bake_sampling(P, n = 100)
points1 <- result1$samples
facets1 <- result1$facets

cat("Sampled", ncol(points1), "points using Shake and Bake walk\n")
cat("Points lie on facets:", unique(facets1), "\n")

# Sample using Billiard Shake and Bake walk with custom parameters
result2 <- shake_and_bake_sampling(P, n = 50, 
                                   random_walk = list(
                                     "walk" = "BiShaB", 
                                     "walk_length" = 5,
                                     "nburns" = 10
                                   ))
points2 <- result2$samples
facets2 <- result2$facets

cat("Sampled", ncol(points2), "points using Billiard Shake and Bake walk\n")
cat("Points lie on facets:", unique(facets2), "\n")

# Check that points are on the boundary
# For a unit cube, boundary points should have at least one coordinate equal to ±1
is_on_boundary <- function(pts) {
  apply(pts, 2, function(p) any(abs(abs(p) - 1) < 1e-10))
}

cat("All Shake and Bake points on boundary:", all(is_on_boundary(points1)), "\n")
cat("All Billiard Shake and Bake points on boundary:", all(is_on_boundary(points2)), "\n")
