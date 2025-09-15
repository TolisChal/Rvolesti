// [[Rcpp::depends(BH)]]

// VolEsti (volume computation and sampling library)

// Copyright (c) 2012-2024 Vissarion Fisikopoulos
// Copyright (c) 2018-2024 Apostolos Chalkis

// Licensed under GNU LGPL.3, see LICENCE file

#include <Rcpp.h>
#include <RcppEigen.h>
#include <chrono>
#include "cartesian_geom/cartesian_kernel.h"
#include <boost/random.hpp>
#include <boost/random/uniform_int.hpp>
#include <boost/random/normal_distribution.hpp>
#include <boost/random/uniform_real_distribution.hpp>
#include "random_walks/random_walks.hpp"
#include "sampling/sampling.hpp"
#include "preprocess/inscribed_ellipsoid_rounding.hpp"
#include "preprocess/rounding_util_functions.hpp"
#include "preprocess/feasible_point.hpp"
#include "preprocess/full_dimensional_polytope.hpp"
#include "convex_bodies/hpolytope.h"

template<int ellipsoid_type>
Rcpp::List rounding_sampling_full_dim_template(
    const Eigen::SparseMatrix<double, Eigen::ColMajor>& Aeq,
    const Eigen::Matrix<double, Eigen::Dynamic, 1>& beq,
    const Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic>& A,
    const Eigen::Matrix<double, Eigen::Dynamic, 1>& b,
    unsigned int numpoints,
    unsigned int walkL,
    unsigned int nburns,
    unsigned int max_iterations,
    double max_eig_ratio,
    Rcpp::Nullable<unsigned int> seed)
{
    typedef double NT;
    typedef Cartesian<NT> Kernel;
    typedef typename Kernel::Point Point;
    typedef BoostRandomNumberGenerator<boost::mt19937, NT> RNGType;
    typedef HPolytope<Point> Hpolytope;
    typedef Eigen::Matrix<NT, Eigen::Dynamic, 1> VT;
    typedef Eigen::Matrix<NT, Eigen::Dynamic, Eigen::Dynamic> MT;
    typedef Eigen::SparseMatrix<NT, Eigen::ColMajor> SpMT;

    // Compute full dimensional polytope
    auto full_dim_result = compute_full_dimensional_polytope<NT, SpMT, MT, VT>(Aeq, beq, A, b);
    MT A_full = std::get<0>(full_dim_result);
    VT b_full = std::get<1>(full_dim_result); 
    VT shift = std::get<2>(full_dim_result);
    MT N = std::get<3>(full_dim_result);

    unsigned int full_dim = A_full.cols();
    
    // Create HPolytope from full dimensional data
    Hpolytope HP(full_dim, A_full, b_full);
    
    // Compute a feasible point for the full dimensional polytope
    VT x0 = compute_feasible_point<MT, VT>(A_full, b_full);

    // Step 3: Apply inscribed ellipsoid rounding
    std::tuple<MT, VT, NT> round_result = 
        inscribed_ellipsoid_rounding<MT, VT, NT, Hpolytope, Point, ellipsoid_type>(
            HP, x0, max_iterations, NT(max_eig_ratio));
    
    MT T = std::get<0>(round_result);     // Rounding transformation matrix
    VT round_shift = std::get<1>(round_result);  // Rounding shift vector
    NT round_val = std::get<2>(round_result);    // Rounding determinant

    // Sample from the rounded polytope using Accelerated Billiard Walk
    RNGType rng(full_dim);
    if (seed.isNotNull()) {
        unsigned seed_rcpp = Rcpp::as<double>(seed);
        rng.set_seed(seed_rcpp);
    }
    
    std::list<Point> randPoints;
    std::pair<Point, NT> InnerBall = HP.ComputeInnerBall();
    
    uniform_sampling<AcceleratedBilliardWalk>(randPoints, HP, rng, walkL, numpoints, 
        InnerBall.first, nburns);

    // Apply inverse transformations
    MT result_points(A.cols(), numpoints);  // Original dimension × number of points
    
    unsigned int point_idx = 0;
    for (typename std::list<Point>::iterator it = randPoints.begin(); 
         it != randPoints.end() && point_idx < numpoints; ++it, ++point_idx) {
        
        VT point_rounded = it->getCoefficients();
        
        // Apply inverse rounding transformation
        VT point_full = T * point_rounded + round_shift;
        
        // Map back to original space using N and shift
        VT point_original = N * point_full + shift;
        
        result_points.col(point_idx) = point_original;
    }

    return Rcpp::List::create(
        Rcpp::Named("samples") = Rcpp::wrap(result_points),
        Rcpp::Named("N") = Rcpp::wrap(N),
        Rcpp::Named("shift") = Rcpp::wrap(shift),
        Rcpp::Named("T") = Rcpp::wrap(T),
        Rcpp::Named("round_shift") = Rcpp::wrap(round_shift),
        Rcpp::Named("round_val") = round_val,
        Rcpp::Named("A_full") = Rcpp::wrap(A_full),
        Rcpp::Named("b_full") = Rcpp::wrap(b_full)
    );
}

//' Sample from a lower dimensional polytope by computing the full dimensional polytope, rounding, and sampling
//'
//' @param P A HpolytopeSparse object representing the lower dimensional polytope
//' @param numpoints Number of points to sample
//' @param method Rounding method: "max_ellipsoid", "log_barrier", "volumetric_barrier", or "vaidya_barrier"
//' @param walkL Walk length for the random walk (default: 10)
//' @param nburns Number of burn-in samples (default: 100)
//' @param max_iterations Maximum iterations for rounding (default: 5)
//' @param max_eig_ratio Maximum eigenvalue ratio for rounding (default: 6.0)
//' @param seed Random seed (default: 1)
//'
//' @return A list containing:
//' \describe{
//'   \item{samples}{Matrix with sampled points (original dimension × numpoints)}
//'   \item{N}{Nullspace transformation matrix}
//'   \item{shift}{Translation vector from full dimensional transformation}
//'   \item{T}{Rounding transformation matrix}
//'   \item{round_shift}{Rounding shift vector}
//'   \item{round_val}{Rounding determinant}
//'   \item{A_full}{Full dimensional inequality matrix}
//'   \item{b_full}{Full dimensional inequality vector}
//' }
//'
//' @export
// [[Rcpp::export]]
Rcpp::List rounding_sampling_full_dim(
    Rcpp::Reference P,
    unsigned int numpoints,
    Rcpp::Nullable<std::string> method = R_NilValue,
    Rcpp::Nullable<unsigned int> walkL = R_NilValue,
    Rcpp::Nullable<unsigned int> nburns = R_NilValue,
    Rcpp::Nullable<unsigned int> max_iterations = R_NilValue,
    Rcpp::Nullable<double> max_eig_ratio = R_NilValue,
    Rcpp::Nullable<unsigned int> seed = R_NilValue)
{
    typedef Eigen::SparseMatrix<double, Eigen::ColMajor> SpMT;
    typedef Eigen::Matrix<double, Eigen::Dynamic, 1> VT;
    typedef Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic> MT;
    
    // Validate that P is a HpolytopeSparse object
    std::string type_str = Rcpp::as<std::string>(P.slot("type"));
    if (type_str.compare(std::string("HpolytopeSparse")) != 0) {
        throw Rcpp::exception("Input must be a HpolytopeSparse object!");
    }
    
    // Extract matrices from HpolytopeSparse object
    SpMT Aeq_mat = Rcpp::as<SpMT>(P.slot("Aeq"));
    VT beq_vec = Rcpp::as<VT>(P.slot("beq"));
    SpMT Aineq_sparse = Rcpp::as<SpMT>(P.slot("Aineq"));
    VT bineq_vec = Rcpp::as<VT>(P.slot("bineq"));
    
    // Convert sparse Aineq to dense matrix for compatibility
    MT A_mat = MT(Aineq_sparse);
    VT b_vec = bineq_vec;
    
    // Get dimension
    unsigned int dim = A_mat.cols();
    
    // Validate dimensions
    if (A_mat.rows() != b_vec.size()) {
        throw Rcpp::exception("Aineq and bineq dimension mismatch");
    }
    if (Aeq_mat.rows() != beq_vec.size()) {
        throw Rcpp::exception("Aeq and beq dimension mismatch");
    }
    if (Aeq_mat.cols() != dim) {
        throw Rcpp::exception("Aeq and Aineq must have the same number of columns");
    }
    if (numpoints <= 0) {
        throw Rcpp::exception("Number of points must be positive");
    }
    
    // Set default parameters
    std::string method_str = "max_ellipsoid";
    if (method.isNotNull()) {
        method_str = Rcpp::as<std::string>(method);
    }
    
    unsigned int walkL_val = 10;
    if (walkL.isNotNull()) {
        walkL_val = Rcpp::as<unsigned int>(walkL);
    }
    
    unsigned int nburns_val = 100;
    if (nburns.isNotNull()) {
        nburns_val = Rcpp::as<unsigned int>(nburns);
    }
    
    unsigned int max_iter_val = 5;
    if (max_iterations.isNotNull()) {
        max_iter_val = Rcpp::as<unsigned int>(max_iterations);
    }
    
    double max_eig_ratio_val = 6.0;
    if (max_eig_ratio.isNotNull()) {
        max_eig_ratio_val = Rcpp::as<double>(max_eig_ratio);
    }

    // Call the appropriate template function based on the method
    if (method_str == "max_ellipsoid") {
        return rounding_sampling_full_dim_template<EllipsoidType::MAX_ELLIPSOID>(
            Aeq_mat, beq_vec, A_mat, b_vec, numpoints, walkL_val, nburns_val, 
            max_iter_val, max_eig_ratio_val, seed);
    } else if (method_str == "log_barrier") {
        return rounding_sampling_full_dim_template<EllipsoidType::LOG_BARRIER>(
            Aeq_mat, beq_vec, A_mat, b_vec, numpoints, walkL_val, nburns_val, 
            max_iter_val, max_eig_ratio_val, seed);
    } else if (method_str == "volumetric_barrier") {
        return rounding_sampling_full_dim_template<EllipsoidType::VOLUMETRIC_BARRIER>(
            Aeq_mat, beq_vec, A_mat, b_vec, numpoints, walkL_val, nburns_val, 
            max_iter_val, max_eig_ratio_val, seed);
    } else if (method_str == "vaidya_barrier") {
        return rounding_sampling_full_dim_template<EllipsoidType::VAIDYA_BARRIER>(
            Aeq_mat, beq_vec, A_mat, b_vec, numpoints, walkL_val, nburns_val, 
            max_iter_val, max_eig_ratio_val, seed);
    } else {
        throw Rcpp::exception("Unknown rounding method. Use: max_ellipsoid, log_barrier, volumetric_barrier, or vaidya_barrier");
    }
}
