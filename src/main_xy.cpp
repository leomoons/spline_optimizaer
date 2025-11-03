#include "PathOptimizerXY.h"
#include <iostream>
#include <iomanip>
#include <fstream>
#include <cmath>

// 在 main_xy.cpp 中添加一个简单测试
void test_simple_xy_path() {
    std::cout << "\n=== Simple XY Path Test ===" << std::endl;
    
    int num_segments = 3;  // 减少段数
    PathOptimizerXY optimizer(num_segments);

    // 简单的直线运动测试
    StateXY start = {0.0, 0.0, 0.0, 0.0};  // 起点在原点，朝向X轴
    StateXY end = {5.0, 5.0, M_PI/4, 0.0}; // 终点在(5,5)，朝向45度

    // 宽松的边界约束
    std::vector<double> sample_s;
    std::vector<BoundaryXY> boundaries;
    
    for (double s = 0.0; s <= 10.0; s += 1.0) {  // 减少采样点
        sample_s.push_back(s);
        boundaries.push_back({-2.0, 8.0, -2.0, 8.0});
    }

    std::vector<SplineSegment> optimal_segments;
    
    if (optimizer.OptimizePath(start, end, boundaries, sample_s, optimal_segments)) {
        std::cout << "✓ Simple XY Path optimization successful!" << std::endl;
        
        // 输出路径点
        std::cout << "\nSimple XY Path points:" << std::endl;
        std::cout << std::setw(8) << "s" << std::setw(10) << "x" << std::setw(10) << "y" << std::endl;
        std::cout << "----------------------------" << std::endl;
        
        for (double s = 0.0; s <= 10.0; s += 0.5) {
            int seg_idx = static_cast<int>(s / (10.0 / num_segments));
            if (seg_idx >= num_segments) seg_idx = num_segments - 1;
            
            double local_s = s - seg_idx * (10.0 / num_segments);
            double x = optimal_segments[seg_idx].EvalX(local_s);
            double y = optimal_segments[seg_idx].EvalY(local_s);
            
            std::cout << std::setw(8) << std::fixed << std::setprecision(2) << s 
                      << std::setw(10) << std::fixed << std::setprecision(4) << x
                      << std::setw(10) << std::fixed << std::setprecision(4) << y << std::endl;
        }
    } else {
        std::cout << "✗ Simple XY Path optimization failed." << std::endl;
    }
}

void test_xy_path_optimization() {
    std::cout << "=== XY Coordinate Path Optimization Test ===" << std::endl;
    
    int num_segments = 5;
    PathOptimizerXY optimizer(num_segments);

    // 定义起点和终点状态
    StateXY start = {0.0, 0.0, 0.0, 0.0};  // x, y, theta, kappa
    StateXY end = {8.0, 5.0, M_PI/4, 0.0}; // 目标位置和朝向

    // 采样点和边界约束
    std::vector<double> sample_s;
    std::vector<BoundaryXY> boundaries;
    
    for (double s = 0.0; s <= 10.0; s += 0.5) {
        sample_s.push_back(s);
        // 创建走廊式边界
        boundaries.push_back({-1.0, 10.0, -1.0, 7.0});
    }

    std::vector<SplineSegment> optimal_segments;
    
    if (optimizer.OptimizePath(start, end, boundaries, sample_s, optimal_segments)) {
        std::cout << "✓ XY Path optimization successful!" << std::endl;
        
        // 输出路径点
        std::cout << "\nXY Path points:" << std::endl;
        std::cout << std::setw(8) << "s" << std::setw(10) << "x" << std::setw(10) << "y" 
                  << std::setw(12) << "theta" << std::setw(12) << "kappa" << std::endl;
        std::cout << "------------------------------------------------" << std::endl;
        
        // 保存到文件
        std::ofstream outfile("path_xy_results.csv");
        outfile << "s,x,y,theta,kappa\n";
        
        for (double s = 0.0; s <= 10.0; s += 0.2) {
            int seg_idx = static_cast<int>(s / (10.0 / num_segments));
            if (seg_idx >= num_segments) seg_idx = num_segments - 1;
            
            double local_s = s - seg_idx * (10.0 / num_segments);
            double x = optimal_segments[seg_idx].EvalX(local_s);
            double y = optimal_segments[seg_idx].EvalY(local_s);
            double theta = optimal_segments[seg_idx].EvalTheta(local_s);
            double kappa = optimal_segments[seg_idx].EvalKappa(local_s);
            
            std::cout << std::setw(8) << std::fixed << std::setprecision(2) << s 
                      << std::setw(10) << std::fixed << std::setprecision(4) << x
                      << std::setw(10) << std::fixed << std::setprecision(4) << y
                      << std::setw(12) << std::fixed << std::setprecision(4) << theta
                      << std::setw(12) << std::fixed << std::setprecision(4) << kappa << std::endl;
            
            outfile << s << "," << x << "," << y << "," << theta << "," << kappa << "\n";
        }
        outfile.close();
        std::cout << "\nXY Path data saved to 'path_xy_results.csv'" << std::endl;
    } else {
        std::cout << "✗ XY Path optimization failed." << std::endl;
    }
}

int main() {
    test_simple_xy_path();  // 先测试简单场景
    test_xy_path_optimization();  // 再测试复杂场景
    return 0;
}