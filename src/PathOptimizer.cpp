#include "PathOptimizer.h"
#include <cmath>
#include <iostream>

PathOptimizer::PathOptimizer(int num_segments, int spline_order) 
    : num_segments_(num_segments), spline_order_(spline_order) {}

Matrix PathOptimizer::BuildHessian(const std::vector<double>& segment_lengths) {
    int coeffs_per_segment = spline_order_ + 1;
    int total_coeffs = num_segments_ * coeffs_per_segment;
    
    Matrix H(total_coeffs, std::vector<double>(total_coeffs, 0.0));

    // 调整权重 - 增加平滑性权重
    double w1 = 1.0;  // 一阶导权重
    double w2 = 10.0;   // 二阶导权重  
    double w3 = 1.0;   // 三阶导权重

    for (int seg = 0; seg < num_segments_; ++seg) {
        double d = segment_lengths[seg];
        int start_idx = seg * coeffs_per_segment;

        // 为当前段构建Hessian子矩阵
        for (int i = 0; i <= spline_order_; ++i) {
            for (int j = 0; j <= spline_order_; ++j) {
                double cost = 0.0;
                
                // 一阶导成本 ∫(f'(s))² ds
                if (i >= 1 && j >= 1) {
                    int exponent = i + j - 1;
                    cost += w1 * i * j * std::pow(d, exponent) / exponent;
                }
                
                // 二阶导成本 ∫(f''(s))² ds
                if (i >= 2 && j >= 2) {
                    int exponent = i + j - 3;
                    cost += w2 * i * (i-1) * j * (j-1) * std::pow(d, exponent) / exponent;
                }
                
                // 三阶导成本 ∫(f'''(s))² ds
                if (i >= 3 && j >= 3) {
                    int exponent = i + j - 5;
                    cost += w3 * i * (i-1) * (i-2) * j * (j-1) * (j-2) * std::pow(d, exponent) / exponent;
                }
                
                H[start_idx + i][start_idx + j] += cost;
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

    // 起点约束 (第一段的起点，s=0)
    double start_s = 0.0;
    for (int i = 0; i <= spline_order_; ++i) {
        // 位置约束: f(0) = start.l
        A_eq[0][i] = std::pow(start_s, i);
        // 一阶导约束: f'(0) = start.dl
        if (i >= 1) A_eq[1][i] = i * std::pow(start_s, i-1);
        // 二阶导约束: f''(0) = start.ddl
        if (i >= 2) A_eq[2][i] = i * (i-1) * std::pow(start_s, i-2);
    }

    // 终点约束 (最后一段的终点，不是起点！)
    // 假设每段长度相等，计算最后一段的终点s值
    double segment_length = 10.0 / num_segments_;  // 总长10.0
    double end_s_local = segment_length;  // 最后一段的终点
    
    int last_seg_start = (num_segments_ - 1) * coeffs_per_segment;
    for (int i = 0; i <= spline_order_; ++i) {
        // 位置约束: f(segment_length) = end.l
        A_eq[3][last_seg_start + i] = std::pow(end_s_local, i);
        // 一阶导约束: f'(segment_length) = end.dl
        if (i >= 1) A_eq[4][last_seg_start + i] = i * std::pow(end_s_local, i-1);
        // 二阶导约束: f''(segment_length) = end.ddl
        if (i >= 2) A_eq[5][last_seg_start + i] = i * (i-1) * std::pow(end_s_local, i-2);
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
    
    double total_length = 10.0;  // 假设总长度
    double segment_length = total_length / num_segments_;
    
    // 上下边界各m个约束
    Matrix A_ineq(2 * m, std::vector<double>(total_coeffs, 0.0));

    for (int j = 0; j < m; ++j) {
        double global_s = sample_s[j];
        
        // 确定属于哪个段
        int seg_idx = static_cast<int>(global_s / segment_length);
        if (seg_idx >= num_segments_) seg_idx = num_segments_ - 1;
        
        int start_idx = seg_idx * coeffs_per_segment;
        double local_s = global_s - seg_idx * segment_length;
        
        // 确保local_s在段长度范围内
        if (local_s > segment_length) local_s = segment_length;
        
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
    
    // 变量边界
    Vector lb(H.size(), -1e10);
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

Matrix PathOptimizer::BuildSmoothnessConstraints(const std::vector<double>& segment_lengths) {
    int coeffs_per_segment = spline_order_ + 1;
    int total_coeffs = num_segments_ * coeffs_per_segment;
    
    // 每段连接点有4个约束（位置、一阶导、二阶导、三阶导连续）
    // 有 (num_segments_-1) 个连接点
    int num_joints = num_segments_ - 1;
    int constraints_per_joint = 4;
    int total_constraints = num_joints * constraints_per_joint;
    
    if (total_constraints == 0) return Matrix();
    
    Matrix A_smooth(total_constraints, std::vector<double>(total_coeffs, 0.0));
    
    for (int joint = 0; joint < num_joints; ++joint) {
        double joint_s = segment_lengths[joint];  // 前一段的终点s值
        
        int constraint_start = joint * constraints_per_joint;
        int seg1_start = joint * coeffs_per_segment;
        int seg2_start = (joint + 1) * coeffs_per_segment;
        
        // 位置连续: f1(joint_s) = f2(0)
        for (int i = 0; i <= spline_order_; ++i) {
            A_smooth[constraint_start][seg1_start + i] = std::pow(joint_s, i);
            A_smooth[constraint_start][seg2_start + i] = -std::pow(0.0, i);
        }
        
        // 一阶导连续: f1'(joint_s) = f2'(0)
        for (int i = 0; i <= spline_order_; ++i) {
            if (i >= 1) {
                A_smooth[constraint_start + 1][seg1_start + i] = i * std::pow(joint_s, i-1);
                A_smooth[constraint_start + 1][seg2_start + i] = -i * std::pow(0.0, i-1);
            }
        }
        
        // 二阶导连续: f1''(joint_s) = f2''(0)
        for (int i = 0; i <= spline_order_; ++i) {
            if (i >= 2) {
                A_smooth[constraint_start + 2][seg1_start + i] = i * (i-1) * std::pow(joint_s, i-2);
                A_smooth[constraint_start + 2][seg2_start + i] = -i * (i-1) * std::pow(0.0, i-2);
            }
        }
        
        // 三阶导连续: f1'''(joint_s) = f2'''(0)
        for (int i = 0; i <= spline_order_; ++i) {
            if (i >= 3) {
                A_smooth[constraint_start + 3][seg1_start + i] = i * (i-1) * (i-2) * std::pow(joint_s, i-3);
                A_smooth[constraint_start + 3][seg2_start + i] = -i * (i-1) * (i-2) * std::pow(0.0, i-3);
            }
        }
    }
    
    return A_smooth;
}

Vector PathOptimizer::BuildSmoothnessBounds(int num_constraints) {
    return Vector(num_constraints, 0.0);  // 所有平滑约束都是 = 0
}