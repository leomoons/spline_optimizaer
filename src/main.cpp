#include "PathOptimizer.h"
#include <iostream>
#include <iomanip>
#include <fstream>
#include <cmath>  // 添加这个头文件
#include <algorithm>

void analyzePathQuality(const std::vector<SplineSegment>& segments, int num_segments, double total_length) {
    std::cout << "\n=== Path Quality Analysis ===" << std::endl;
    
    double max_curvature = 0.0;
    double max_curvature_rate = 0.0;
    double total_curvature_change = 0.0;
    double prev_ddl = 0.0;
    bool first_point = true;
    
    // 分析路径质量指标
    for (double s = 0.0; s <= total_length; s += 0.1) {
        int seg_idx = static_cast<int>(s / (total_length / num_segments));
        if (seg_idx >= num_segments) seg_idx = num_segments - 1;
        
        double local_s = s - seg_idx * (total_length / num_segments);
        
        double dl = segments[seg_idx].EvalDerivative(local_s, 1);
        double ddl = segments[seg_idx].EvalDerivative(local_s, 2);
        
        // 曲率近似 (对于小角度)
        double curvature = std::abs(ddl) / std::pow(1.0 + dl*dl, 1.5);
        max_curvature = std::max(max_curvature, curvature);
        
        if (!first_point) {
            double curvature_rate = std::abs(ddl - prev_ddl) / 0.1;
            max_curvature_rate = std::max(max_curvature_rate, curvature_rate);
            total_curvature_change += std::abs(ddl - prev_ddl);
        } else {
            first_point = false;
        }
        prev_ddl = ddl;
    }
    
    std::cout << "Max curvature: " << max_curvature << std::endl;
    std::cout << "Max curvature rate: " << max_curvature_rate << std::endl;
    std::cout << "Total curvature change: " << total_curvature_change << std::endl;
    std::cout << "Smoothness score: " << (1.0 / (1.0 + total_curvature_change)) << " (higher is better)" << std::endl;
}

void test_obstacle_avoidance() {
    std::cout << "\n=== Obstacle Avoidance Test ===" << std::endl;
    
    PathOptimizer optimizer(5);
    State start = {0.0, 0.0, 0.0, 0.0};
    State end = {10.0, 0.0, 0.0, 0.0};  // 回到原车道
    
    // 设置障碍物约束
    std::vector<double> sample_s;
    std::vector<Boundary> boundaries;
    
    for (double s = 0.0; s <= 10.0; s += 0.5) {
        sample_s.push_back(s);
        
        if (s >= 3.0 && s <= 7.0) {
            // 障碍物区域，只能从上方绕行
            boundaries.push_back({0.5, 2.0});
        } else {
            // 正常区域
            boundaries.push_back({-1.0, 2.0});
        }
    }
    
    std::vector<SplineSegment> segments;
    if (optimizer.OptimizePath(start, end, boundaries, sample_s, segments)) {
        std::cout << "Obstacle avoidance successful!" << std::endl;
        analyzePathQuality(segments, 5, 10.0);
        
        // 输出绕障路径的关键点
        std::cout << "\nObstacle avoidance path points:" << std::endl;
        std::cout << std::setw(8) << "s" << std::setw(12) << "l" << std::endl;
        std::cout << "----------------" << std::endl;
        
        for (double s = 0.0; s <= 10.0; s += 1.0) {
            int seg_idx = static_cast<int>(s / (10.0 / 5));
            if (seg_idx >= 5) seg_idx = 4;
            
            double local_s = s - seg_idx * (10.0 / 5);
            double l = segments[seg_idx].Eval(local_s);
            
            std::cout << std::setw(8) << std::fixed << std::setprecision(2) << s 
                      << std::setw(12) << std::fixed << std::setprecision(4) << l << std::endl;
        }
    } else {
        std::cout << "Obstacle avoidance failed!" << std::endl;
    }
}

void test_lane_change() {
    std::cout << "\n=== Lane Change Test ===" << std::endl;
    
    PathOptimizer optimizer(4);
    State start = {0.0, 0.0, 0.0, 0.0};    // 当前车道
    State end = {8.0, 3.5, 0.0, 0.0};      // 相邻车道（假设车道宽3.5m）
    
    std::vector<double> sample_s;
    std::vector<Boundary> boundaries;
    
    for (double s = 0.0; s <= 8.0; s += 0.5) {
        sample_s.push_back(s);
        boundaries.push_back({-1.0, 4.0});  // 宽松的边界
    }
    
    std::vector<SplineSegment> segments;
    if (optimizer.OptimizePath(start, end, boundaries, sample_s, segments)) {
        std::cout << "Lane change successful!" << std::endl;
        analyzePathQuality(segments, 4, 8.0);
    }
}

void test_path_optimization() {
    std::cout << "=== QP-Spline Path Optimization Test ===" << std::endl;
    
    int num_segments = 5;
    PathOptimizer optimizer(num_segments);

    // 定义起点和终点状态
    State start = {0.0, 0.0, 0.0, 0.0};  // s, l, dl, ddl
    State end = {10.0, 1.0, 0.0, 0.0};   // 目标横向偏移1米

    // 更密集的采样点和边界约束
    std::vector<double> sample_s;
    std::vector<Boundary> boundaries;
    for (double s = 0.0; s <= 10.0; s += 0.5) {
        sample_s.push_back(s);
        boundaries.push_back({-2.0, 2.0});  // 宽松的边界
    }

    std::vector<SplineSegment> optimal_segments;
    
    if (optimizer.OptimizePath(start, end, boundaries, sample_s, optimal_segments)) {
        std::cout << "✓ Path optimization successful!" << std::endl;
        std::cout << "Optimal path segments: " << optimal_segments.size() << std::endl;
        
        // 输出路径点
        std::cout << "\nPath points:" << std::endl;
        std::cout << std::setw(8) << "s" << std::setw(12) << "l" 
                  << std::setw(12) << "dl" << std::setw(12) << "ddl" << std::endl;
        std::cout << "----------------------------------------" << std::endl;
        
        // 保存到文件用于绘图
        std::ofstream outfile("path_results.csv");
        outfile << "s,l,dl,ddl\n";
        
        for (double s = 0.0; s <= 10.0; s += 0.2) {
            int seg_idx = static_cast<int>(s / (10.0 / num_segments));
            if (seg_idx >= num_segments) seg_idx = num_segments - 1;
            
            double local_s = s - seg_idx * (10.0 / num_segments);
            double l = optimal_segments[seg_idx].Eval(local_s);
            double dl = optimal_segments[seg_idx].EvalDerivative(local_s, 1);
            double ddl = optimal_segments[seg_idx].EvalDerivative(local_s, 2);
            
            std::cout << std::setw(8) << std::fixed << std::setprecision(2) << s 
                      << std::setw(12) << std::fixed << std::setprecision(4) << l
                      << std::setw(12) << std::fixed << std::setprecision(4) << dl
                      << std::setw(12) << std::fixed << std::setprecision(4) << ddl << std::endl;
            
            outfile << s << "," << l << "," << dl << "," << ddl << "\n";
        }
        outfile.close();
        std::cout << "\nPath data saved to 'path_results.csv'" << std::endl;
        
        // 分析路径质量
        analyzePathQuality(optimal_segments, num_segments, 10.0);
    } else {
        std::cout << "✗ Path optimization failed." << std::endl;
    }
}

void test_different_scenarios() {
    std::cout << "\n=== Testing Different Scenarios ===" << std::endl;
    
    // 场景1: 平滑曲线
    {
        std::cout << "\nScenario 1: Smooth curve" << std::endl;
        PathOptimizer optimizer(4);
        State start = {0.0, 0.0, 0.0, 0.0};
        State end = {8.0, 2.0, 0.0, 0.0};
        
        std::vector<double> sample_s = {0.0, 2.0, 4.0, 6.0, 8.0};
        std::vector<Boundary> boundaries = {
            {-1.0, 3.0}, {-1.0, 3.0}, {-1.0, 3.0}, {-1.0, 3.0}, {-1.0, 3.0}
        };
        
        std::vector<SplineSegment> segments;
        if (optimizer.OptimizePath(start, end, boundaries, sample_s, segments)) {
            std::cout << "Smooth curve optimization successful!" << std::endl;
            analyzePathQuality(segments, 4, 8.0);
        }
    }
    
    // 场景2: 保持直线
    {
        std::cout << "\nScenario 2: Straight line" << std::endl;
        PathOptimizer optimizer(3);
        State start = {0.0, 0.0, 0.0, 0.0};
        State end = {10.0, 0.0, 0.0, 0.0};
        
        std::vector<double> sample_s = {0.0, 3.0, 6.0, 10.0};
        std::vector<Boundary> boundaries = {
            {-0.5, 0.5}, {-0.5, 0.5}, {-0.5, 0.5}, {-0.5, 0.5}
        };
        
        std::vector<SplineSegment> segments;
        if (optimizer.OptimizePath(start, end, boundaries, sample_s, segments)) {
            std::cout << "Straight line optimization successful!" << std::endl;
            analyzePathQuality(segments, 3, 10.0);
        }
    }
}

int main() {
    test_path_optimization();
    test_different_scenarios(); 
    test_obstacle_avoidance();
    test_lane_change();
    return 0;
}