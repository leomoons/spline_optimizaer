#pragma once
#include "SplineSegment.h"
#include "QPSolver.h"
#include "TypesSL.h"  // 使用s-l坐标系的类型
#include <vector>

class PathOptimizer {
public:
    PathOptimizer(int num_segments, int spline_order = 5);
    
    // 使用StateSL和BoundarySL类型
    bool OptimizePath(const StateSL& start, const StateSL& end,
                      const std::vector<BoundarySL>& boundaries,
                      const std::vector<double>& sample_s,
                      std::vector<SplineSegment>& optimal_segments);

private:
    int num_segments_;
    int spline_order_;
    QPSolver solver_;

    Matrix BuildHessian(const std::vector<double>& segment_lengths);
    Matrix BuildEqualityConstraint(const StateSL& start, const StateSL& end);
    Vector BuildEqualityBound(const StateSL& start, const StateSL& end);
    Matrix BuildInequalityConstraint(const std::vector<double>& sample_s,
                                     const std::vector<BoundarySL>& boundaries);
    Vector BuildInequalityBound(const std::vector<BoundarySL>& boundaries);
    Matrix BuildSmoothnessConstraints(const std::vector<double>& segment_lengths);
    Vector BuildSmoothnessBounds(int num_constraints);
};