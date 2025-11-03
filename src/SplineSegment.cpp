#include "SplineSegment.h"
#include <cmath>
#include <vector>  // 添加这个头文件

SplineSegment::SplineSegment(int order) : order_(order) {
    coeffs_.resize(order + 1, 0.0);
    coeffs_x_.resize(order + 1, 0.0);
    coeffs_y_.resize(order + 1, 0.0);
}

// s-l坐标系方法
void SplineSegment::SetParameters(const std::vector<double>& coeffs) {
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

std::vector<double> SplineSegment::GetCoeffs() const {
    return coeffs_;
}

// XY坐标系方法
void SplineSegment::SetParametersX(const std::vector<double>& coeffs) {
    coeffs_x_ = coeffs;
}

void SplineSegment::SetParametersY(const std::vector<double>& coeffs) {
    coeffs_y_ = coeffs;
}

double SplineSegment::EvalX(double s) const {
    double value = 0.0;
    for (size_t i = 0; i < coeffs_x_.size(); ++i) {
        value += coeffs_x_[i] * std::pow(s, i);
    }
    return value;
}

double SplineSegment::EvalY(double s) const {
    double value = 0.0;
    for (size_t i = 0; i < coeffs_y_.size(); ++i) {
        value += coeffs_y_[i] * std::pow(s, i);
    }
    return value;
}

double SplineSegment::EvalDerivativeX(double s, int order) const {
    double value = 0.0;
    for (size_t i = order; i < coeffs_x_.size(); ++i) {
        double factor = 1.0;
        for (int j = 0; j < order; ++j) {
            factor *= (i - j);
        }
        value += factor * coeffs_x_[i] * std::pow(s, i - order);
    }
    return value;
}

double SplineSegment::EvalDerivativeY(double s, int order) const {
    double value = 0.0;
    for (size_t i = order; i < coeffs_y_.size(); ++i) {
        double factor = 1.0;
        for (int j = 0; j < order; ++j) {
            factor *= (i - j);
        }
        value += factor * coeffs_y_[i] * std::pow(s, i - order);
    }
    return value;
}

double SplineSegment::EvalTheta(double s) const {
    double dx_ds = EvalDerivativeX(s, 1);
    double dy_ds = EvalDerivativeY(s, 1);
    return std::atan2(dy_ds, dx_ds);
}

double SplineSegment::EvalKappa(double s) const {
    double dx_ds = EvalDerivativeX(s, 1);
    double dy_ds = EvalDerivativeY(s, 1);
    double d2x_ds2 = EvalDerivativeX(s, 2);
    double d2y_ds2 = EvalDerivativeY(s, 2);
    
    double denominator = std::pow(dx_ds * dx_ds + dy_ds * dy_ds, 1.5);
    if (denominator < 1e-6) return 0.0;
    
    return (dx_ds * d2y_ds2 - dy_ds * d2x_ds2) / denominator;
}

std::vector<double> SplineSegment::GetCoeffsX() const {
    return coeffs_x_;
}

std::vector<double> SplineSegment::GetCoeffsY() const {
    return coeffs_y_;
}