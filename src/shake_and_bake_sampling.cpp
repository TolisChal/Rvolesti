// [[Rcpp::depends(BH)]]

// VolEsti (volume computation and sampling library)

// Copyright (c) 2012-2025 Vissarion Fisikopoulos
// Copyright (c) 2018-2025 Apostolos Chalkis
// Copyright (c) 2025-2025 Iva Janković

// Contributed and/or modified by Iva Janković, as part of Google Summer of Code 2025 program.

// Licensed under GNU LGPL.3, see LICENCE file

#include <Rcpp.h>
#include <RcppEigen.h>
#include <chrono>
#include <boost/random.hpp>
#include <boost/random/uniform_int.hpp>
#include <boost/random/normal_distribution.hpp>
#include <boost/random/uniform_real_distribution.hpp>
#include "random_walks/shake_and_bake_walk.hpp"
#include "random_walks/billiard_shake_and_bake_walk.hpp"
#include "sampling/sampling.hpp"
#include "preprocess/feasible_point.hpp"
#include "extractMatPoly.h"

enum shake_and_bake_walks {
    shake_and_bake,
    billiard_shake_and_bake
};

//' Sample points from the boundary of a convex polytope using Shake and Bake algorithms.
//'
//' @param P A convex polytope (H-polytope representation).
//' @param n The number of points to sample from the polytope boundary.
//' @param random_walk Optional. A list that declares the random walk and related parameters:
//' \describe{
//' \item{\code{walk}}{A string to declare the random walk: i) \code{'ShaB'} for Shake and Bake walk, 
//' ii) \code{'BiShaB'} for Billiard Shake and Bake walk. The default walk is \code{'ShaB'}.}
//' \item{\code{walk_length}}{The number of steps per generated point for the random walk. The default value is \eqn{1}.}
//' \item{\code{nburns}}{The number of points to burn before start sampling. The default value is \eqn{1}.}
//' \item{\code{starting_point}}{A \eqn{d}-dimensional numerical vector that declares a starting point on the boundary of the polytope. If not provided, a random boundary point will be computed.}
//' \item{\code{facet_idx}}{The index of the facet where the starting point lies. If not provided and starting_point is given, it will be automatically detected.}
//' }
//' @param seed Optional. A fixed seed for the number generator.
//'
//' @return A list containing:
//' \describe{
//' \item{\code{samples}}{A \eqn{d \times n} matrix that contains, column-wise, the sampled boundary points from the convex polytope P.}
//' \item{\code{facets}}{A vector of length \eqn{n} containing the facet indices where each sampled point lies.}
//' }
//'
//' @examples
//' # Sample boundary points from a 3d unit cube using Shake and Bake walk
//' P = gen_cube(3, 'H')
//' result = shake_and_bake_sampling(P, n = 100)
//' points = result$samples
//' facets = result$facets
//'
//' # Sample using Billiard Shake and Bake walk
//' result = shake_and_bake_sampling(P, n = 100, 
//'                                  random_walk = list("walk" = "BiShaB", "walk_length" = 5))
//'
//' @export
// [[Rcpp::export]]
Rcpp::List shake_and_bake_sampling(Rcpp::Reference P,
                                   Rcpp::Nullable<unsigned int> n,
                                   Rcpp::Nullable<Rcpp::List> random_walk = R_NilValue,
                                   Rcpp::Nullable<double> seed = R_NilValue){

    typedef double NT;
    typedef Cartesian<NT> Kernel;
    typedef BoostRandomNumberGenerator<boost::mt19937, NT> RNGType;
    typedef typename Kernel::Point Point;
    typedef HPolytope<Point> Hpolytope;
    typedef Eigen::Matrix<NT,Eigen::Dynamic,1> VT;
    typedef Eigen::Matrix<NT,Eigen::Dynamic,Eigen::Dynamic> MT;

    unsigned int dim;
    unsigned int type;

    std::string type_str = Rcpp::as<std::string>(P.slot("type"));

    if (type_str.compare(std::string("Hpolytope")) == 0) {
        dim = Rcpp::as<MT>(P.slot("A")).cols();
        type = 1;
    } else {
        throw Rcpp::exception("Shake and Bake sampling is currently supported only for H-polytopes!");
    }

    unsigned int numpoints = Rcpp::as<unsigned int>(n);
    unsigned int nburns = 1;
    unsigned int walkL = 1;

    RNGType rng(dim);
    if (seed.isNotNull()) {
        unsigned seed_rcpp = Rcpp::as<double>(seed);
        rng.set_seed(seed_rcpp);
    }

    bool set_starting_point = false;
    bool set_facet_idx = false;
    shake_and_bake_walks walk = shake_and_bake; // default walk

    std::list<std::pair<Point, int>> randPoints;
    std::pair<Point, NT> InnerBall;
    
    Point StartingPoint(dim);
    int facet_idx = -1;

    if (numpoints <= 0) throw Rcpp::exception("The number of samples has to be a positive integer!");

    // Parse random walk parameters
    if (random_walk.isNotNull()) {
        Rcpp::List rw_list = Rcpp::as<Rcpp::List>(random_walk);
        
        if (rw_list.containsElementNamed("walk")) {
            std::string walk_str = Rcpp::as<std::string>(rw_list["walk"]);
            if (walk_str.compare(std::string("ShaB")) == 0) {
                walk = shake_and_bake;
            } else if (walk_str.compare(std::string("BiShaB")) == 0) {
                walk = billiard_shake_and_bake;
            } else {
                throw Rcpp::exception("Unknown walk type! Use 'ShaB' or 'BiShaB'.");
            }
        }

        if (rw_list.containsElementNamed("walk_length")) {
            walkL = Rcpp::as<int>(rw_list["walk_length"]);
            if (walkL <= 0) {
                throw Rcpp::exception("The walk length has to be a positive integer!");
            }
        }

        if (rw_list.containsElementNamed("nburns")) {
            nburns = Rcpp::as<int>(rw_list["nburns"]);
            if (nburns < 0) {
                throw Rcpp::exception("The number of points to burn before sampling has to be a non-negative integer!");
            }
        }

        if (rw_list.containsElementNamed("starting_point")) {
            if (Rcpp::as<VT>(rw_list["starting_point"]).size() != dim) {
                throw Rcpp::exception("Starting Point has to lie in the same dimension as the polytope P");
            } else {
                set_starting_point = true;
                VT temp = Rcpp::as<VT>(rw_list["starting_point"]);
                StartingPoint = Point(dim, std::vector<NT>(&temp[0], temp.data() + temp.cols() * temp.rows()));
            }
        }

        if (rw_list.containsElementNamed("facet_idx")) {
            facet_idx = Rcpp::as<int>(rw_list["facet_idx"]);
            set_facet_idx = true;
        }
    }

    // Create polytope
    Hpolytope HP(dim, Rcpp::as<MT>(P.slot("A")), Rcpp::as<VT>(P.slot("b")));
    
    // If starting point is not provided, compute a boundary point
    if (!set_starting_point) {
        try {
            auto boundary_result = compute_boundary_point<Point>(HP, rng, NT(1e-10));
            StartingPoint = Point(boundary_result.first);
            facet_idx = boundary_result.second;
        } catch (const std::exception& e) {
            throw Rcpp::exception("Failed to compute boundary point!");
        }
    }

    if (walk == shake_and_bake) {
        shakeandbake_sampling<ShakeAndBakeWalk>(randPoints, HP, rng, walkL, numpoints, 
                                                StartingPoint, nburns, facet_idx);
    } else if (walk == billiard_shake_and_bake) {
        shakeandbake_sampling<BilliardShakeAndBakeWalk>(randPoints, HP, rng, walkL, numpoints, 
                                                        StartingPoint, nburns, facet_idx);
    } else {
        throw Rcpp::exception("Unknown shake and bake walk!");
    }

    // Extract results
    MT RetMat(dim, numpoints);
    Rcpp::IntegerVector facets(numpoints);
    unsigned int jj = 0;

    for (auto rpit = randPoints.begin(); rpit != randPoints.end(); rpit++, jj++) {
        RetMat.col(jj) = rpit->first.getCoefficients();
        facets[jj] = rpit->second;
    }

    return Rcpp::List::create(Rcpp::Named("samples") = Rcpp::wrap(RetMat),
                              Rcpp::Named("facets") = facets);
}
