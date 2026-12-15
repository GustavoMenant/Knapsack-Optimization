#pragma once

#include <Eigen/Dense>
#include <vector>

inline constexpr double tolerance = 1e-9; // sinais e otimalidade
inline constexpr double integer_tolerance = 1e-6; // "quase inteiro"

enum class Situation { Optimal, Unlimited, Infeasible };

struct Problem {
    Eigen::MatrixXd A;
    Eigen::VectorXd b;
    Eigen::VectorXd c;
};

struct Solution {
    Situation s;
    Eigen::VectorXd x;
    double z;
};

// Simplex de duas fases.
Solution solve_relaxation(const Problem& p, std::vector<int>& basis);

// Resolve um PL qualquer (troca o sinal das linhas com b < 0 antes).
Solution solve(Problem p);