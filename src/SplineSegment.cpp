#include "SplineSegment.h"
#include <cmath>

SplineSegment::SplineSegment(int order) : order_(order) {
    coeffs_.resize(order + 1, 0.0);
}

void SplineSegment::SetParameters(const Vector& coeffs) {
    coeffs_ = coeffs;
}

double SplineSegment::Eval(double s) const {
    double value = 0.0;
    for (size_t i = 0; i < coeffs_.size(); ++i) {
        value += coeffs_[i] * std::pow(s, i);
    }
    return value;
}

double SplineSegment::EvalDerivative(double s, int order) const {
    double value = 0.0;
    for (size_t i = order; i < coeffs_.size(); ++i) {
        double factor = 1.0;
        for (int j = 0; j < order; ++j) {
            factor *= (i - j);
        }
        value += factor * coeffs_[i] * std::pow(s, i - order);
    }
    return value;
}

Vector SplineSegment::GetCoeffs() const {
    return coeffs_;
}