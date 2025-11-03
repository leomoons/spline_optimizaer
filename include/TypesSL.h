#pragma once
#include <vector>

// s-l坐标系下的状态
struct StateSL {
    double s;
    double l;
    double dl;      // 一阶导数
    double ddl;     // 二阶导数
};

// s-l坐标系下的边界约束
struct BoundarySL {
    double lower_bound;
    double upper_bound;
};

using Matrix = std::vector<std::vector<double>>;
using Vector = std::vector<double>;