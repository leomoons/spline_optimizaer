#pragma once
#include <vector>  // 确保包含vector头文件

class SplineSegment {
public:
    SplineSegment(int order = 5);
    
    // s-l坐标系方法
    void SetParameters(const std::vector<double>& coeffs);
    double Eval(double s) const;
    double EvalDerivative(double s, int order) const;
    std::vector<double> GetCoeffs() const;
    
    // XY坐标系方法
    void SetParametersX(const std::vector<double>& coeffs);
    void SetParametersY(const std::vector<double>& coeffs);
    double EvalX(double s) const;
    double EvalY(double s) const;
    double EvalDerivativeX(double s, int order) const;
    double EvalDerivativeY(double s, int order) const;
    double EvalTheta(double s) const;
    double EvalKappa(double s) const;
    std::vector<double> GetCoeffsX() const;
    std::vector<double> GetCoeffsY() const;

private:
    std::vector<double> coeffs_;    // s-l坐标系系数
    std::vector<double> coeffs_x_;  // XY坐标系X系数
    std::vector<double> coeffs_y_;  // XY坐标系Y系数
    int order_;
};