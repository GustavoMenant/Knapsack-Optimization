#include "Gomory.hpp"

#include <cmath>
#include <stdexcept>

using Eigen::MatrixXd;
using Eigen::VectorXd;

double fractional_part(double v) {
    if (std::abs(v - std::round(v)) < integer_tolerance) return 0.0;
    return v - std::floor(v);
}

void add_gomory_cut(Problem& p, const std::vector<int>& basis, int row, double f0) {
    const int m = static_cast<int>(p.A.rows());
    const int n = static_cast<int>(p.A.cols());

    MatrixXd A_artificial(m, n + m);
    A_artificial << p.A, MatrixXd::Identity(m, m);

    // u^T = e_row^T B^{-1}, logo alfa_j = u^T a_j
    const MatrixXd B = A_artificial(Eigen::placeholders::all, basis);
    const VectorXd u = B.transpose().partialPivLu().solve(VectorXd::Unit(m, row));
    const VectorXd f = (p.A.transpose() * u).unaryExpr(&fractional_part);

    p.A.conservativeResizeLike(MatrixXd::Zero(m + 1, n + 1));
    p.A.row(m).head(n) = f.transpose();
    p.A(m, n) = -1.0;

    p.b.conservativeResize(m + 1);
    p.b(m) = f0;

    p.c.conservativeResize(n + 1);
    p.c(n) = 0.0;
}

Solution solve_integer(Problem p) {
    const int original_cols = static_cast<int>(p.A.cols());
    const int max_cuts = 500;

    // solve_relaxation exige b >= 0
    const VectorXd sign = 1.0 - 2.0 * (p.b.array() < 0.0).cast<double>();
    p.A.array().colwise() *= sign.array();
    p.b.array() *= sign.array();

    for (int cuts = 0; cuts <= max_cuts; ++cuts) {
        std::vector<int> basis;
        const Solution relaxation = solve_relaxation(p, basis);
        if (relaxation.s != Situation::Optimal) return relaxation;

        // O próximo corte sai da variável básica mais fracionária
        int row = -1;
        double largest = 0.0;
        for (int i = 0; i < static_cast<int>(basis.size()); ++i) {
            if (basis[i] >= p.A.cols()) continue;           // a artificial vale zero
            const double fraction = fractional_part(relaxation.x(basis[i]));
            if (fraction > largest) {
                largest = fraction;
                row = i;
            }
        }

        // Tudo é inteiro. Descarta as variáveis de excesso dos cortes
        if (row == -1) {
            return { Situation::Optimal, relaxation.x.head(original_cols), relaxation.z };
        }

        add_gomory_cut(p, basis, row, largest);
    }
    throw std::runtime_error("maximum number of cuts exceeded");
}