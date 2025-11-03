#include "QPSolver.h"
#include <osqp/osqp.h>
#include <iostream>
#include <cassert>
#include <vector>  // 添加这个头文件

bool QPSolver::SolveQP(const Matrix& H, const Vector& f,
                      const Matrix& A_eq, const Vector& b_eq,
                      const Matrix& A_ineq, const Vector& b_ineq,
                      const Vector& lb, const Vector& ub,
                      Vector& solution) {
    
    int n = H.size();
    if (n == 0) return false;

    // 转换为OSQP需要的格式: CSC矩阵
    std::vector<c_float> P_x, A_x;
    std::vector<c_int> P_i, P_p, A_i, A_p;
    
    // 构建Hessian矩阵P (CSC格式) - 只存储上三角部分
    P_p.push_back(0);
    for (int j = 0; j < n; ++j) {
        for (int i = 0; i <= j; ++i) {  // 只处理上三角
            if (H[i][j] != 0.0) {
                P_x.push_back(H[i][j]);
                P_i.push_back(i);
            }
        }
        P_p.push_back(P_x.size());
    }

    // 计算总约束数
    int m_eq = A_eq.empty() ? 0 : A_eq.size();
    int m_ineq = A_ineq.empty() ? 0 : A_ineq.size();
    int m = m_eq + m_ineq;

    // 构建约束矩阵A (CSC格式)
    if (m > 0) {
        A_p.push_back(0);
        for (int j = 0; j < n; ++j) {
            // 等式约束
            for (int i = 0; i < m_eq; ++i) {
                if (A_eq[i][j] != 0.0) {
                    A_x.push_back(A_eq[i][j]);
                    A_i.push_back(i);
                }
            }
            // 不等式约束
            for (int i = 0; i < m_ineq; ++i) {
                if (A_ineq[i][j] != 0.0) {
                    A_x.push_back(A_ineq[i][j]);
                    A_i.push_back(m_eq + i);
                }
            }
            A_p.push_back(A_x.size());
        }
    }

    // 构建向量
    std::vector<c_float> q(f.begin(), f.end());
    
    std::vector<c_float> l, u;
    
    if (m > 0) {
        l.resize(m);
        u.resize(m);
        // 等式约束: l = u = b_eq
        for (int i = 0; i < m_eq; ++i) {
            l[i] = b_eq[i];
            u[i] = b_eq[i];
        }
        // 不等式约束: l = b_ineq, u = INF
        for (int i = 0; i < m_ineq; ++i) {
            l[m_eq + i] = b_ineq[i];
            u[m_eq + i] = OSQP_INFTY;
        }
    }

    // OSQP问题设置
    OSQPSettings* settings = (OSQPSettings*)c_malloc(sizeof(OSQPSettings));
    OSQPData* data = (OSQPData*)c_malloc(sizeof(OSQPData));

    if (!settings || !data) {
        std::cerr << "Memory allocation failed" << std::endl;
        return false;
    }

    osqp_set_default_settings(settings);
    settings->verbose = false;

    data->n = n;
    data->m = m;
    
    // 构建P矩阵 (CSC格式)
    if (P_x.empty()) {
        // 如果Hessian为空，创建零矩阵
        data->P = csc_matrix(data->n, data->n, 0, nullptr, nullptr, nullptr);
    } else {
        data->P = csc_matrix(data->n, data->n, P_x.size(), P_x.data(), P_i.data(), P_p.data());
    }
    
    data->q = q.empty() ? nullptr : q.data();
    
    // 构建A矩阵 (CSC格式)
    if (m > 0) {
        data->A = csc_matrix(data->m, data->n, A_x.size(), A_x.data(), A_i.data(), A_p.data());
        data->l = l.data();
        data->u = u.data();
    } else {
        data->A = nullptr;
        data->l = nullptr;
        data->u = nullptr;
    }

    // 工作空间指针
    OSQPWorkspace* work = nullptr;
    
    // 设置问题 - 使用新API
    c_int exitflag = osqp_setup(&work, data, settings);
    
    if (exitflag != 0) {
        std::cerr << "OSQP setup failed with code: " << exitflag << std::endl;
        if (work) osqp_cleanup(work);
        c_free(data->P);
        c_free(data->A);
        c_free(data);
        c_free(settings);
        return false;
    }

    // 求解问题
    exitflag = osqp_solve(work);

    // 提取结果
    bool success = (exitflag == 0 && work->info->status_val == OSQP_SOLVED);
    
    if (success) {
        solution.resize(n);
        for (int i = 0; i < n; ++i) {
            solution[i] = work->solution->x[i];
        }
    } else {
        std::cerr << "OSQP solve failed. Status: " << work->info->status << std::endl;
    }

    // 清理
    osqp_cleanup(work);
    if (data->P) c_free(data->P);
    if (data->A) c_free(data->A);
    c_free(data);
    c_free(settings);

    return success;
}