#pragma once
#include "Types.h"
#include <vector>

class QPSolver {
public:
    bool SolveQP(const Matrix& H, const Vector& f,
                 const Matrix& A_eq, const Vector& b_eq,
                 const Matrix& A_ineq, const Vector& b_ineq,
                 const Vector& lb, const Vector& ub,
                 Vector& solution);
};