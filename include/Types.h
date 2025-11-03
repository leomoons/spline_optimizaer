#pragma once
#include <vector>

// XY坐标系下的状态
struct StateXY {
    double x;
    double y;
    double theta;    // 朝向角
    double kappa;    // 曲率
};

// 边界约束（多边形或走廊约束）
struct BoundaryXY {
    double x_lower;
    double x_upper;
    double y_lower;
    double y_upper;
};

// 路径点约束
struct PathPoint {
    double x;
    double y;
    double theta;    // 可选
    double kappa;    // 可选
};

using Matrix = std::vector<std::vector<double>>;
using Vector = std::vector<double>;