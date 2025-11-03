#pragma once
#include "SplineSegment.h"
#include "QPSolver.h"
#include <vector>

class PathOptimizer {
public:
    PathOptimizer(int num_segments, int spline_order = 5);
    bool OptimizePath(const State& start, const State& end,
                      const std::vector<Boundary>& boundaries,
                      const std::vector<double>& sample_s,
                      std::vector<SplineSegment>& optimal_segments);

private:
    int num_segments_;
    int spline_order_;
    QPSolver solver_;

    Matrix BuildHessian(const std::vector<double>& segment_lengths);
    Matrix BuildEqualityConstraint(const State& start, const State& end);
    Vector BuildEqualityBound(const State& start, const State& end);
    Matrix BuildInequalityConstraint(const std::vector<double>& sample_s,
                                     const std::vector<Boundary>& boundaries);
    Vector BuildInequalityBound(const std::vector<Boundary>& boundaries);
    Matrix BuildSmoothnessConstraints(const std::vector<double>& segment_lengths);
    Vector BuildSmoothnessBounds(int num_constraints);
};