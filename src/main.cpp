#include "PathOptimizer.h"
#include <iostream>
#include <iomanip>

void test_path_optimization() {
    std::cout << "=== QP-Spline Path Optimization Test ===" << std::endl;
    
    int num_segments = 3;
    PathOptimizer optimizer(num_segments);

    // 定义起点和终点状态
    State start = {0.0, 0.0, 0.0, 0.0};  // s, l, dl, ddl
    State end = {10.0, 1.0, 0.0, 0.0};   // 目标横向偏移1米

    // 采样点和边界约束
    std::vector<double> sample_s = {0.0, 2.0, 4.0, 6.0, 8.0, 10.0};
    std::vector<Boundary> boundaries = {
        {-1.0, 1.0}, {-1.0, 1.0}, {-0.5, 1.5},
        {-0.5, 1.5}, {-1.0, 1.0}, {-1.0, 1.0}
    };

    std::vector<SplineSegment> optimal_segments;
    
    if (optimizer.OptimizePath(start, end, boundaries, sample_s, optimal_segments)) {
        std::cout << "✓ Path optimization successful!" << std::endl;
        std::cout << "Optimal path segments: " << optimal_segments.size() << std::endl;
        
        // 输出路径点
        std::cout << "\nPath points:" << std::endl;
        std::cout << std::setw(8) << "s" << std::setw(10) << "l" << std::endl;
        std::cout << "----------------" << std::endl;
        
        for (double s = 0.0; s <= 10.0; s += 1.0) {
            int seg_idx = static_cast<int>(s / (10.0 / num_segments));
            if (seg_idx >= num_segments) seg_idx = num_segments - 1;
            
            double local_s = s - seg_idx * (10.0 / num_segments);
            double l = optimal_segments[seg_idx].Eval(local_s);
            
            std::cout << std::setw(8) << std::fixed << std::setprecision(2) << s 
                      << std::setw(10) << std::fixed << std::setprecision(4) << l << std::endl;
        }
    } else {
        std::cout << "✗ Path optimization failed." << std::endl;
    }
}

int main() {
    test_path_optimization();
    return 0;
}