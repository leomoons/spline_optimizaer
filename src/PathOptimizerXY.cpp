#include "PathOptimizerXY.h"
#include <cmath>
#include <iostream>
#include <vector>

PathOptimizerXY::PathOptimizerXY(int num_segments, int spline_order) 
    : num_segments_(num_segments), spline_order_(spline_order) {}

Matrix PathOptimizerXY::BuildHessian(const std::vector<double>& segment_lengths) {
    int coeffs_per_segment = spline_order_ + 1;
    int coeffs_per_direction = num_segments_ * coeffs_per_segment;
    int total_coeffs = 2 * coeffs_per_direction;  // X和Y方向
    
    Matrix H(total_coeffs, std::vector<double>(total_coeffs, 0.0));

    // 权重系数
    double w1 = 1.0;   // 一阶导权重
    double w2 = 10.0;  // 二阶导权重
    double w3 = 1.0;   // 三阶导权重

    for (int seg = 0; seg < num_segments_; ++seg) {
        double d = segment_lengths[seg];
        
        // X方向的Hessian (放在矩阵左上部分)
        int start_idx_x = seg * coeffs_per_segment;
        for (int i = 0; i <= spline_order_; ++i) {
            for (int j = 0; j <= spline_order_; ++j) {
                double cost = 0.0;
                
                if (i >= 1 && j >= 1) {
                    int exponent = i + j - 1;
                    cost += w1 * i * j * std::pow(d, exponent) / exponent;
                }
                if (i >= 2 && j >= 2) {
                    int exponent = i + j - 3;
                    cost += w2 * i * (i-1) * j * (j-1) * std::pow(d, exponent) / exponent;
                }
                if (i >= 3 && j >= 3) {
                    int exponent = i + j - 5;
                    cost += w3 * i * (i-1) * (i-2) * j * (j-1) * (j-2) * std::pow(d, exponent) / exponent;
                }
                
                H[start_idx_x + i][start_idx_x + j] += cost;
            }
        }
        
        // Y方向的Hessian (放在矩阵右下部分，与X方向相同)
        int start_idx_y = coeffs_per_direction + seg * coeffs_per_segment;
        for (int i = 0; i <= spline_order_; ++i) {
            for (int j = 0; j <= spline_order_; ++j) {
                double cost = 0.0;
                
                if (i >= 1 && j >= 1) {
                    int exponent = i + j - 1;
                    cost += w1 * i * j * std::pow(d, exponent) / exponent;
                }
                if (i >= 2 && j >= 2) {
                    int exponent = i + j - 3;
                    cost += w2 * i * (i-1) * j * (j-1) * std::pow(d, exponent) / exponent;
                }
                if (i >= 3 && j >= 3) {
                    int exponent = i + j - 5;
                    cost += w3 * i * (i-1) * (i-2) * j * (j-1) * (j-2) * std::pow(d, exponent) / exponent;
                }
                
                H[start_idx_y + i][start_idx_y + j] += cost;
            }
        }
    }

    return H;
}

Matrix PathOptimizerXY::BuildEqualityConstraint(const StateXY& start, const StateXY& end) {
    int coeffs_per_segment = spline_order_ + 1;
    int coeffs_per_direction = num_segments_ * coeffs_per_segment;
    int total_coeffs = 2 * coeffs_per_direction;
    
    // 约束: 起点(4) + 终点(4) = 8个约束
    // 每个点: x, y, theta, kappa
    Matrix A_eq(8, std::vector<double>(total_coeffs, 0.0));

    double start_s = 0.0;
    
    // 起点X约束
    for (int i = 0; i <= spline_order_; ++i) {
        A_eq[0][i] = std::pow(start_s, i);  // x位置
        if (i >= 1) A_eq[2][i] = i * std::pow(start_s, i-1);  // dx/ds
        if (i >= 2) A_eq[4][i] = i * (i-1) * std::pow(start_s, i-2);  // d²x/ds²
    }
    
    // 起点Y约束
    int y_start_idx = coeffs_per_direction;
    for (int i = 0; i <= spline_order_; ++i) {
        A_eq[1][y_start_idx + i] = std::pow(start_s, i);  // y位置
        if (i >= 1) A_eq[3][y_start_idx + i] = i * std::pow(start_s, i-1);  // dy/ds
        if (i >= 2) A_eq[5][y_start_idx + i] = i * (i-1) * std::pow(start_s, i-2);  // d²y/ds²
    }

    // 终点约束
    double segment_length = 10.0 / num_segments_;
    double end_s_local = segment_length;
    int last_seg_start = (num_segments_ - 1) * coeffs_per_segment;
    int last_seg_start_y = coeffs_per_direction + last_seg_start;
    
    for (int i = 0; i <= spline_order_; ++i) {
        A_eq[6][last_seg_start + i] = std::pow(end_s_local, i);  // x位置
        if (i >= 1) A_eq[7][last_seg_start + i] = i * std::pow(end_s_local, i-1);  // dx/ds (简化)
        
        A_eq[6][last_seg_start_y + i] = 0.0;  // 占位
        A_eq[7][last_seg_start_y + i] = 0.0;  // 占位
    }
    
    // 简化: 只约束终点的x,y位置和朝向
    for (int i = 0; i <= spline_order_; ++i) {
        A_eq[7][last_seg_start_y + i] = i * std::pow(end_s_local, i-1);  // dy/ds
    }

    return A_eq;
}

Vector PathOptimizerXY::BuildEqualityBound(const StateXY& start, const StateXY& end) {
    Vector b_eq(8, 0.0);
    
    // 起点约束
    b_eq[0] = start.x;      // x位置
    b_eq[1] = start.y;      // y位置
    b_eq[2] = std::cos(start.theta);  // dx/ds = cos(theta)
    b_eq[3] = std::sin(start.theta);  // dy/ds = sin(theta)
    b_eq[4] = -std::sin(start.theta) * start.kappa;  // d²x/ds²
    b_eq[5] = std::cos(start.theta) * start.kappa;   // d²y/ds²
    
    // 终点约束 (简化)
    b_eq[6] = end.x;        // x位置
    b_eq[7] = std::tan(end.theta);  // dy/dx = tan(theta) 在终点

    return b_eq;
}

Matrix PathOptimizerXY::BuildInequalityConstraint(const std::vector<double>& sample_s,
                                                 const std::vector<BoundaryXY>& boundaries) {
    int coeffs_per_segment = spline_order_ + 1;
    int coeffs_per_direction = num_segments_ * coeffs_per_segment;
    int total_coeffs = 2 * coeffs_per_direction;
    int m = sample_s.size();
    
    if (m == 0) return Matrix();
    
    double total_length = 10.0;
    double segment_length = total_length / num_segments_;
    
    // 每个采样点有4个边界约束: x_lower, x_upper, y_lower, y_upper
    Matrix A_ineq(4 * m, std::vector<double>(total_coeffs, 0.0));

    for (int j = 0; j < m; ++j) {
        double global_s = sample_s[j];
        int seg_idx = static_cast<int>(global_s / segment_length);
        if (seg_idx >= num_segments_) seg_idx = num_segments_ - 1;
        
        int start_idx_x = seg_idx * coeffs_per_segment;
        int start_idx_y = coeffs_per_direction + seg_idx * coeffs_per_segment;
        double local_s = global_s - seg_idx * segment_length;
        
        if (local_s > segment_length) local_s = segment_length;
        
        // X下边界: x >= x_lower
        for (int i = 0; i <= spline_order_; ++i) {
            A_ineq[4*j][start_idx_x + i] = std::pow(local_s, i);
        }
        
        // X上边界: x <= x_upper => -x >= -x_upper
        for (int i = 0; i <= spline_order_; ++i) {
            A_ineq[4*j + 1][start_idx_x + i] = -std::pow(local_s, i);
        }
        
        // Y下边界: y >= y_lower
        for (int i = 0; i <= spline_order_; ++i) {
            A_ineq[4*j + 2][start_idx_y + i] = std::pow(local_s, i);
        }
        
        // Y上边界: y <= y_upper => -y >= -y_upper
        for (int i = 0; i <= spline_order_; ++i) {
            A_ineq[4*j + 3][start_idx_y + i] = -std::pow(local_s, i);
        }
    }

    return A_ineq;
}

Vector PathOptimizerXY::BuildInequalityBound(const std::vector<BoundaryXY>& boundaries) {
    int m = boundaries.size();
    if (m == 0) return Vector();
    
    Vector b_ineq(4 * m, 0.0);
    
    for (int j = 0; j < m; ++j) {
        b_ineq[4*j] = boundaries[j].x_lower;      // x下边界
        b_ineq[4*j + 1] = -boundaries[j].x_upper; // x上边界
        b_ineq[4*j + 2] = boundaries[j].y_lower;  // y下边界
        b_ineq[4*j + 3] = -boundaries[j].y_upper; // y上边界
    }

    return b_ineq;
}

Matrix PathOptimizerXY::BuildSmoothnessConstraints(const std::vector<double>& segment_lengths) {
    int coeffs_per_segment = spline_order_ + 1;
    int coeffs_per_direction = num_segments_ * coeffs_per_segment;
    int total_coeffs = 2 * coeffs_per_direction;
    
    // 每段连接点有4个约束（位置、一阶导、二阶导、三阶导连续）
    // 每个约束同时应用于X和Y方向
    int num_joints = num_segments_ - 1;
    int constraints_per_joint = 4;
    int total_constraints = num_joints * constraints_per_joint * 2;  // ×2 for X and Y
    
    if (total_constraints == 0) return Matrix();
    
    Matrix A_smooth(total_constraints, std::vector<double>(total_coeffs, 0.0));
    
    for (int joint = 0; joint < num_joints; ++joint) {
        double joint_s = segment_lengths[joint];  // 前一段的终点s值
        
        int constraint_start = joint * constraints_per_joint * 2;
        int seg1_start_x = joint * coeffs_per_segment;
        int seg2_start_x = (joint + 1) * coeffs_per_segment;
        int seg1_start_y = coeffs_per_direction + joint * coeffs_per_segment;
        int seg2_start_y = coeffs_per_direction + (joint + 1) * coeffs_per_segment;
        
        // X方向约束
        for (int order = 0; order < 4; ++order) {
            int constraint_idx = constraint_start + order;
            
            for (int i = order; i <= spline_order_; ++i) {
                double factor = 1.0;
                for (int j = 0; j < order; ++j) {
                    factor *= (i - j);
                }
                
                // 前一段在joint_s处的导数
                A_smooth[constraint_idx][seg1_start_x + i] = factor * std::pow(joint_s, i - order);
                
                // 后一段在0处的导数（负号）
                A_smooth[constraint_idx][seg2_start_x + i] = -factor * std::pow(0.0, i - order);
            }
        }
        
        // Y方向约束
        for (int order = 0; order < 4; ++order) {
            int constraint_idx = constraint_start + constraints_per_joint + order;
            
            for (int i = order; i <= spline_order_; ++i) {
                double factor = 1.0;
                for (int j = 0; j < order; ++j) {
                    factor *= (i - j);
                }
                
                // 前一段在joint_s处的导数
                A_smooth[constraint_idx][seg1_start_y + i] = factor * std::pow(joint_s, i - order);
                
                // 后一段在0处的导数（负号）
                A_smooth[constraint_idx][seg2_start_y + i] = -factor * std::pow(0.0, i - order);
            }
        }
    }
    
    return A_smooth;
}

Vector PathOptimizerXY::BuildSmoothnessBounds(int num_constraints) {
    return Vector(num_constraints, 0.0);
}

bool PathOptimizerXY::OptimizePath(const StateXY& start, const StateXY& end,
                                  const std::vector<BoundaryXY>& boundaries,
                                  const std::vector<double>& sample_s,
                                  std::vector<SplineSegment>& optimal_segments) {
    
    std::vector<double> segment_lengths(num_segments_, 10.0 / num_segments_);

    Matrix H = BuildHessian(segment_lengths);
    Vector f(H.size(), 0.0);
    
    // 基础等式约束（起点+终点）
    Matrix A_eq_base = BuildEqualityConstraint(start, end);
    Vector b_eq_base = BuildEqualityBound(start, end);
    
    // 平滑约束
    Matrix A_smooth = BuildSmoothnessConstraints(segment_lengths);
    Vector b_smooth = BuildSmoothnessBounds(A_smooth.size());
    
    // 合并所有等式约束
    Matrix A_eq;
    Vector b_eq;
    
    if (!A_smooth.empty()) {
        A_eq.resize(A_eq_base.size() + A_smooth.size());
        b_eq.resize(b_eq_base.size() + b_smooth.size());
        
        // 复制基础约束
        for (size_t i = 0; i < A_eq_base.size(); ++i) {
            A_eq[i] = A_eq_base[i];
            b_eq[i] = b_eq_base[i];
        }
        // 复制平滑约束
        for (size_t i = 0; i < A_smooth.size(); ++i) {
            A_eq[A_eq_base.size() + i] = A_smooth[i];
            b_eq[b_eq_base.size() + i] = b_smooth[i];
        }
    } else {
        A_eq = A_eq_base;
        b_eq = b_eq_base;
    }
    
    Matrix A_ineq = BuildInequalityConstraint(sample_s, boundaries);
    Vector b_ineq = BuildInequalityBound(boundaries);
    
    Vector lb(H.size(), -1e10);
    Vector ub(H.size(), 1e10);

    std::cout << "XY Problem dimensions:" << std::endl;
    std::cout << "Variables: " << H.size() << std::endl;
    std::cout << "Equality constraints: " << A_eq.size() << std::endl;
    std::cout << "Inequality constraints: " << A_ineq.size() << std::endl;
    std::cout << "Smoothness constraints: " << A_smooth.size() << std::endl;

    Vector solution;
    bool success = solver_.SolveQP(H, f, A_eq, b_eq, A_ineq, b_ineq, lb, ub, solution);
    
    if (success) {
        optimal_segments.clear();
        int coeffs_per_segment = spline_order_ + 1;
        int coeffs_per_direction = num_segments_ * coeffs_per_segment;
        
        for (int i = 0; i < num_segments_; ++i) {
            SplineSegment segment(spline_order_);
            
            Vector coeffs_x(coeffs_per_segment);
            Vector coeffs_y(coeffs_per_segment);
            
            for (int j = 0; j < coeffs_per_segment; ++j) {
                coeffs_x[j] = solution[i * coeffs_per_segment + j];
                coeffs_y[j] = solution[coeffs_per_direction + i * coeffs_per_segment + j];
            }
            
            segment.SetParametersX(coeffs_x);
            segment.SetParametersY(coeffs_y);
            optimal_segments.push_back(segment);
        }
        
        std::cout << "XY Optimization successful! Found " << optimal_segments.size() << " segments." << std::endl;
        
        // 验证段间连续性
        std::cout << "\nSegment continuity check:" << std::endl;
        for (int i = 0; i < num_segments_ - 1; ++i) {
            double seg_end_s = segment_lengths[i];
            double x1 = optimal_segments[i].EvalX(seg_end_s);
            double y1 = optimal_segments[i].EvalY(seg_end_s);
            double x2 = optimal_segments[i+1].EvalX(0.0);
            double y2 = optimal_segments[i+1].EvalY(0.0);
            
            std::cout << "Segment " << i << " to " << i+1 << ": "
                      << "X diff = " << std::abs(x1 - x2) << ", "
                      << "Y diff = " << std::abs(y1 - y2) << std::endl;
        }
    } else {
        std::cout << "XY Optimization failed!" << std::endl;
    }

    return success;
}