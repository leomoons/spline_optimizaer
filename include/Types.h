#pragma once
#include <vector>

struct State {
    double s;
    double l;
    double dl;      // first derivative
    double ddl;     // second derivative
};

struct Boundary {
    double lower_bound;
    double upper_bound;
};

using Matrix = std::vector<std::vector<double>>;
using Vector = std::vector<double>;