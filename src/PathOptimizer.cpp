#include "PathOptimizer.h"
#include <cmath>
#include <iostream>

PathOptimizer::PathOptimizer(int num_segments, int spline_order) 
    : num_segments_(num_segments), spline_order_(spline_order) {}

Matrix PathOptimizer::BuildHessian(const std::vector<double>& segment_lengths) {
    int coeffs_per_segment = spline_order_ + 1;
    int total_coeffs = num_segments_ * coeffs_per_segment;
    
    // 正确初始化矩阵
    Matrix H(total_coeffs, std::vector<double>(total_coeffs, 0.0));

    // 权重系数
    double w1 = 1.0, w2 = 1.0, w3 = 1.0;

    for (int seg = 0; seg < num_segments_; ++seg) {
        double d = segment_lengths[seg];
        int start_idx = seg * coeffs_per_segment;

        // 构建导数积分矩阵
        for (int i = 0; i <= spline_order_; ++i) {
            for (int j = 0; j <= spline_order_; ++j) {
                if (i >= 1 && j >= 1) {  // 一阶导
                    double exp = i + j - 1;
                    if (exp != 0) {
                        H[start_idx + i][start_idx + j] += w1 * i * j * std::pow(d, exp) / exp;
                    }
                }
                if (i >= 2 && j >= 2) {  // 二阶导
                    double exp = i + j - 3;
                    if (exp != 0) {
                        H[start_idx + i][start_idx + j] += w2 * i * (i-1) * j * (j-1) * std::pow(d, exp) / exp;
                    }
                }
                if (i >= 3 && j >= 3) {  // 三阶导
                    double exp = i + j - 5;
                    if (exp != 0) {
                        H[start_idx + i][start_idx + j] += w3 * i * (i-1) * (i-2) * j * (j-1) * (j-2) * std::pow(d, exp) / exp;
                    }
                }
            }
        }
    }

    return H;
}

Matrix PathOptimizer::BuildEqualityConstraint(const State& start, const State& end) {
    int coeffs_per_segment = spline_order_ + 1;
    int total_coeffs = num_segments_ * coeffs_per_segment;
    
    // 6个等式约束: 起点(3) + 终点(3)
    Matrix A_eq(6, std::vector<double>(total_coeffs, 0.0));

    // 起点约束 (第一段)
    double s0 = 0.0;
    for (int i = 0; i <= spline_order_; ++i) {
        // 位置约束
        A_eq[0][i] = std::pow(s0, i);
        // 一阶导约束
        if (i >= 1) A_eq[1][i] = i * std::pow(s0, i-1);
        // 二阶导约束
        if (i >= 2) A_eq[2][i] = i * (i-1) * std::pow(s0, i-2);
    }

    // 终点约束 (最后一段)
    double se = 0.0;  // 在最后一段的局部s=0处
    int last_seg_start = (num_segments_ - 1) * coeffs_per_segment;
    for (int i = 0; i <= spline_order_; ++i) {
        // 位置约束
        A_eq[3][last_seg_start + i] = std::pow(se, i);
        // 一阶导约束
        if (i >= 1) A_eq[4][last_seg_start + i] = i * std::pow(se, i-1);
        // 二阶导约束
        if (i >= 2) A_eq[5][last_seg_start + i] = i * (i-1) * std::pow(se, i-2);
    }

    return A_eq;
}

Vector PathOptimizer::BuildEqualityBound(const State& start, const State& end) {
    Vector b_eq(6, 0.0);
    b_eq[0] = start.l;
    b_eq[1] = start.dl;
    b_eq[2] = start.ddl;
    b_eq[3] = end.l;
    b_eq[4] = end.dl;
    b_eq[5] = end.ddl;
    return b_eq;
}

Matrix PathOptimizer::BuildInequalityConstraint(const std::vector<double>& sample_s,
                                               const std::vector<Boundary>& boundaries) {
    int coeffs_per_segment = spline_order_ + 1;
    int total_coeffs = num_segments_ * coeffs_per_segment;
    int m = sample_s.size();
    
    if (m == 0) return Matrix();
    
    // 上下边界各m个约束
    Matrix A_ineq(2 * m, std::vector<double>(total_coeffs, 0.0));

    for (int j = 0; j < m; ++j) {
        double s = sample_s[j];
        // 简化: 假设均匀分段，根据s值确定段索引
        int seg_idx = static_cast<int>(s * num_segments_ / 10.0);  // 假设总长10
        if (seg_idx >= num_segments_) seg_idx = num_segments_ - 1;
        
        int start_idx = seg_idx * coeffs_per_segment;
        double local_s = s - seg_idx * (10.0 / num_segments_);
        
        // 下边界约束: f(s) >= lower_bound
        for (int i = 0; i <= spline_order_; ++i) {
            A_ineq[j][start_idx + i] = std::pow(local_s, i);
        }

        // 上边界约束: f(s) <= upper_bound  => -f(s) >= -upper_bound
        for (int i = 0; i <= spline_order_; ++i) {
            A_ineq[m + j][start_idx + i] = -std::pow(local_s, i);
        }
    }

    return A_ineq;
}

Vector PathOptimizer::BuildInequalityBound(const std::vector<Boundary>& boundaries) {
    int m = boundaries.size();
    if (m == 0) return Vector();
    
    Vector b_ineq(2 * m, 0.0);
    
    for (int j = 0; j < m; ++j) {
        b_ineq[j] = boundaries[j].lower_bound;
        b_ineq[m + j] = -boundaries[j].upper_bound;
    }

    return b_ineq;
}

bool PathOptimizer::OptimizePath(const State& start, const State& end,
                                const std::vector<Boundary>& boundaries,
                                const std::vector<double>& sample_s,
                                std::vector<SplineSegment>& optimal_segments) {
    
    // 假设每段长度相等
    std::vector<double> segment_lengths(num_segments_, 10.0 / num_segments_);

    // 构建QP问题
    Matrix H = BuildHessian(segment_lengths);
    Vector f(H.size(), 0.0);  // 线性项为0
    
    Matrix A_eq = BuildEqualityConstraint(start, end);
    Vector b_eq = BuildEqualityBound(start, end);
    
    Matrix A_ineq = BuildInequalityConstraint(sample_s, boundaries);
    Vector b_ineq = BuildInequalityBound(boundaries);
    
    // 变量边界 (无限制)
    Vector lb(H.size(), -1e10);  // 使用大数代替OSQP_INFTY
    Vector ub(H.size(), 1e10);

    std::cout << "Problem dimensions:" << std::endl;
    std::cout << "Variables: " << H.size() << std::endl;
    std::cout << "Equality constraints: " << A_eq.size() << std::endl;
    std::cout << "Inequality constraints: " << A_ineq.size() << std::endl;

    // 求解
    Vector solution;
    bool success = solver_.SolveQP(H, f, A_eq, b_eq, A_ineq, b_ineq, lb, ub, solution);
    
    if (success) {
        optimal_segments.clear();
        int coeffs_per_segment = spline_order_ + 1;
        
        for (int i = 0; i < num_segments_; ++i) {
            SplineSegment segment(spline_order_);
            Vector coeffs(coeffs_per_segment);
            
            for (int j = 0; j < coeffs_per_segment; ++j) {
                coeffs[j] = solution[i * coeffs_per_segment + j];
            }
            
            segment.SetParameters(coeffs);
            optimal_segments.push_back(segment);
        }
        
        std::cout << "Optimization successful! Found " << optimal_segments.size() << " segments." << std::endl;
    } else {
        std::cout << "Optimization failed!" << std::endl;
    }

    return success;
}