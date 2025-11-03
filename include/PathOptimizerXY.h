#pragma once
#include "SplineSegment.h"
#include "QPSolver.h"
#include <vector>

class PathOptimizerXY {
public:
    PathOptimizerXY(int num_segments, int spline_order = 5);
    
    bool OptimizePath(const StateXY& start, const StateXY& end,
                      const std::vector<BoundaryXY>& boundaries,
                      const std::vector<double>& sample_s,
                      std::vector<SplineSegment>& optimal_segments);

private:
    int num_segments_;
    int spline_order_;
    QPSolver solver_;

    // 构建Hessian矩阵 (合并X和Y)
    Matrix BuildHessian(const std::vector<double>& segment_lengths);
    
    // 构建等式约束
    Matrix BuildEqualityConstraint(const StateXY& start, const StateXY& end);
    Vector BuildEqualityBound(const StateXY& start, const StateXY& end);
    
    // 构建不等式约束 (边界约束)
    Matrix BuildInequalityConstraint(const std::vector<double>& sample_s,
                                     const std::vector<BoundaryXY>& boundaries);
    Vector BuildInequalityBound(const std::vector<BoundaryXY>& boundaries);
    
    // 构建平滑约束
    Matrix BuildSmoothnessConstraints(const std::vector<double>& segment_lengths);
    Vector BuildSmoothnessBounds(int num_constraints);
};