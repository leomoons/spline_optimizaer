#pragma once
#include "Types.h"

class SplineSegment {
public:
    SplineSegment(int order = 5);
    void SetParameters(const Vector& coeffs);
    double Eval(double s) const;
    double EvalDerivative(double s, int order) const;
    Vector GetCoeffs() const;

private:
    Vector coeffs_;
    int order_;
};