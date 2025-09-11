// VolEsti (volume computation and sampling library)

// Copyright (c) 2012-2025 Vissarion Fisikopoulos
// Copyright (c) 2018-2025 Apostolos Chalkis

// Licensed under GNU LGPL.3, see LICENCE file

#ifndef RANDOM_WALKS_BILLIARD_SHAKE_AND_BAKE_WALK_HPP
#define RANDOM_WALKS_BILLIARD_SHAKE_AND_BAKE_WALK_HPP

#include <Eigen/Eigen>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <type_traits>
#include <iostream>

#include "sampling/sphere.hpp"
#include "convex_bodies/hpolytope.h"
#include "convex_bodies/convex_body.h"
#include "random_walks/shake_and_bake_walk.hpp"
#include <boost/random/exponential_distribution.hpp>


struct BilliardShakeAndBakeWalk
{
    // Billiard-specific update parameters extending the base ones
    struct billiard_update_parameters
    {
        billiard_update_parameters()
                :   facet_prev(-1), hit_ball(false), inner_vi_ak(0.0), ball_inner_norm(0.0), moved_dist(0.0) 
        {}
        int facet_prev;
        bool hit_ball;
        double inner_vi_ak;
        double ball_inner_norm;
        double moved_dist;
    };

    template
    <
            typename Polytope,
            typename RandomNumberGenerator
    >
    struct Walk : public ShakeAndBakeWalk::Walk<Polytope, RandomNumberGenerator>
    {
        using BaseWalk = typename ShakeAndBakeWalk::Walk<Polytope, RandomNumberGenerator>;
        using Point = typename Polytope::PointType;
        using VT = typename Polytope::VT;
        using NT = typename Point::FT;
        using MT = typename Polytope::MT;

        static constexpr NT kDefaultEpsilon = NT(1e-10);

        Walk(Polytope &P, 
            Point const& p, 
            RandomNumberGenerator &rng,
            int facet_idx, 
            int nr, //upper bound for reflections
            NT eps = kDefaultEpsilon) 
            : BaseWalk(P, p, facet_idx, rng, eps)
        {
            _billiard_params = billiard_update_parameters();
            // if not given, square root of dimension
            _nr = (nr > 0)? nr : static_cast<unsigned int>(std::ceil(std::sqrt(P.dimension())));
            _AA.noalias() = P.get_mat() * P.get_mat().transpose();
        }

        // Constructor compatible with ShakeAndBakeRandomPointGenerator
        Walk(Polytope &P, 
            Point const& p, 
            int facet_idx,
            RandomNumberGenerator &rng,
            NT eps = kDefaultEpsilon) 
            : BaseWalk(P, p, facet_idx, rng, eps)
        {
            _billiard_params = billiard_update_parameters();
            // default: square root of dimension
            _nr = static_cast<unsigned int>(std::ceil(std::sqrt(P.dimension())));
            _AA.noalias() = P.get_mat() * P.get_mat().transpose();
        }

        void apply(Polytope& P, unsigned int walk_len, RandomNumberGenerator& rng)
        {
            for (unsigned int step = 0; step < walk_len; ++step)
            {
                unsigned int r = (_nr == 1) ? 1 : 1 + static_cast<unsigned int>(rng.sample_urdist() * _nr); // FOR UNIFORM

                Point _v = get_direction(P, rng);       
                auto pbair = P.line_first_positive_intersect(this->_p, _v, this->_Ar, this->_Av, _billiard_params);
                NT _lambda_prev = pbair.first;
                if (!std::isfinite(_lambda_prev) || _lambda_prev <= this->epsilon_ || pbair.second < 0 || pbair.second >= P.num_of_hyperplanes()) 
                {
                    _lambda_prev = NT(0);
                    continue;
                }
                this->_p += (_lambda_prev * _v);
                P.compute_reflection(_v, this->_p, _billiard_params);
                this->_A_row_k = P.get_row(pbair.second);
                _billiard_params.facet_prev = pbair.second;
                this->_params.facet_prev = pbair.second;

                for (unsigned int k = 1; k < r; ++k) // from there we do reflections
                {
                    pbair = P.line_positive_intersect(this->_p, _v, this->_Ar, this->_Av, _lambda_prev, _AA, _billiard_params);
                    _lambda_prev = pbair.first;
                    if (!std::isfinite(_lambda_prev) || _lambda_prev <= this->epsilon_ || pbair.second < 0 || pbair.second >= P.num_of_hyperplanes()) 
                    {
                        _lambda_prev = NT(0);
                        continue;
                    }
                    this->_p += _lambda_prev * _v;
                    P.compute_reflection(_v, this->_p, _billiard_params);
                    this->_A_row_k = P.get_row(pbair.second);       
                    _billiard_params.facet_prev = pbair.second;
                    this->_params.facet_prev = pbair.second;
                }
            }
        }

        std::pair<Point, int> getCurrentPoint() const noexcept { return std::make_pair(this->_p, _billiard_params.facet_prev); }
        
    private :

        //From here same as Shake and Bake
        Point get_direction(Polytope& P, RandomNumberGenerator& rng)
        {
            int _dim = P.dimension();
            Point v;
            NT dot_product;
            // Acceptance-rejection method: sample uniform unit vectors until we find one
            // that satisfies the condition _A_row_k.dot(v) < -epsilon_
            do {
                v = GetDirection<Point>::apply(_dim, rng);
                dot_product = this->_A_row_k.dot(v.getCoefficients());
            } while (dot_product >= -this->epsilon_);
            
            return v;
        }

        // Billiard-specific members
        billiard_update_parameters _billiard_params;
        MT _AA;  // Billiard-specific matrix for reflections
        int _nr; // Number of reflections 
    };

};

#endif // RANDOM_WALKS_BILLIARD_SHAKE_AND_BAKE_WALK_HPP
