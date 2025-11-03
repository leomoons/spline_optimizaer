#pragma once
#include <vector>

// XY坐标系下的状态
struct StateXY {
    double x;
    double y;
    double theta;    // 朝向角
    double kappa;    // 曲率
};

// XY坐标系下的边界约束
struct BoundaryXY {
    double x_lower;
    double x_upper;
    double y_lower;
    double y_upper;
};

using Matrix = std::vector<std::vector<double>>;
using Vector = std::vector<double>;