#include "Simplex.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <stdexcept>

using Eigen::MatrixXd;
using Eigen::VectorXd;

namespace {

    // x_B = B^{-1} b nas posições da base, zero nas demais
    VectorXd basic_solution(const MatrixXd& A, const VectorXd& b, const std::vector<int>& basis) {
        const MatrixXd B = A(Eigen::placeholders::all, basis);
        const VectorXd x_B = B.partialPivLu().solve(b);

        VectorXd x = VectorXd::Zero(A.cols());
        x(basis) = x_B;
        return x;
    }

    // Iterações do simplex a partir de uma base factível.
    // Só as colunas 0 .. allowed-1 podem entrar na base.
    Situation run_simplex(const MatrixXd& A, const VectorXd& b, const VectorXd& c,
        std::vector<int>& basis, int allowed) {
        const int m = static_cast<int>(A.rows());
        const int n = static_cast<int>(A.cols());
        const int max_iterations = 100 * (m + n);   // proteção contra ciclagem

        for (int iteration = 0; iteration < max_iterations; ++iteration) {
            const MatrixXd B = A(Eigen::placeholders::all, basis);
            const auto lu = B.partialPivLu();       // uma fatoração, três sistemas

            const VectorXd x_B = lu.solve(b);                    // B x_B = b
            const VectorXd c_B = c(basis);
            const VectorXd pi = lu.transpose().solve(c_B);       // B^T pi = c_B
            const VectorXd reduced_cost = c - A.transpose() * pi;  // c_j - pi^T a_j

            std::vector<bool> is_basic(n, false);
            for (int j : basis) is_basic[j] = true;

            // Entra a coluna de menor custo relativo (se negativo)
            int entering = -1;
            double lowest = -tolerance;
            for (int j = 0; j < allowed; ++j) {
                if (!is_basic[j] && reduced_cost(j) < lowest) {
                    lowest = reduced_cost(j);
                    entering = j;
                }
            }
            if (entering == -1) return Situation::Optimal;

            const VectorXd y = lu.solve(A.col(entering));        // B y = a_k

            // Teste da razão: sai a linha de menor x_Bi / y_i com y_i > 0
            int leaving = -1;
            double step = std::numeric_limits<double>::infinity();
            for (int i = 0; i < m; ++i) {
                if (y(i) > tolerance && x_B(i) / y(i) < step) {
                    step = x_B(i) / y(i);
                    leaving = i;
                }
            }
            if (leaving == -1) return Situation::Unlimited;      // y <= 0: custo cai sem limite

            basis[leaving] = entering;
        }
        throw std::runtime_error("maximum number of iterations exceeded (possible cycling)");
    }

    // Artificial que sobrou na base (com valor zero) é trocada por uma variável original.
    // Se nenhuma serve, a restrição é redundante e a artificial fica.
    void expel_artificials(const MatrixXd& A, std::vector<int>& basis, int n) {
        const int m = static_cast<int>(A.rows());

        for (int i = 0; i < m; ++i) {
            if (basis[i] < n) continue;

            // u^T = e_i^T B^{-1}
            const MatrixXd B = A(Eigen::placeholders::all, basis);
            const VectorXd u = B.transpose().partialPivLu().solve(VectorXd::Unit(m, i));

            for (int j = 0; j < n; ++j) {
                const bool is_basic = std::find(basis.begin(), basis.end(), j) != basis.end();
                if (!is_basic && std::abs(u.dot(A.col(j))) > tolerance) {
                    basis[i] = j;                   // pivô degenerado
                    break;
                }
            }
        }
    }

} // namespace

Solution solve_relaxation(const Problem& p, std::vector<int>& basis) {
    const int m = static_cast<int>(p.A.rows());
    const int n = static_cast<int>(p.A.cols());

    // Fase I:  min soma das artificiais  s.a.  Ax + Ia = b, s.a x, a >= 0
    // A base formada pelas artificiais já é factível (a = b >= 0).
    MatrixXd A_artificial(m, n + m);
    A_artificial << p.A, MatrixXd::Identity(m, m);

    VectorXd c_phase1 = VectorXd::Zero(n + m);
    c_phase1.tail(m).setOnes();

    basis.assign(m, 0);
    std::iota(basis.begin(), basis.end(), n);

    run_simplex(A_artificial, p.b, c_phase1, basis, n + m);

    const VectorXd x_phase1 = basic_solution(A_artificial, p.b, basis);
    if (c_phase1.dot(x_phase1) > tolerance) {
        return { Situation::Infeasible, VectorXd(), std::numeric_limits<double>::quiet_NaN() };
    }

    expel_artificials(A_artificial, basis, n);

    // Fase II: custo original, artificiais proibidas de entrar
    VectorXd c_phase2 = VectorXd::Zero(n + m);
    c_phase2.head(n) = p.c;

    const Situation situation = run_simplex(A_artificial, p.b, c_phase2, basis, n);

    const VectorXd x = basic_solution(A_artificial, p.b, basis).head(n);
    const double z = (situation == Situation::Unlimited)
        ? -std::numeric_limits<double>::infinity()
        : p.c.dot(x);
    return { situation, x, z };
}

Solution solve(Problem p) {
    const VectorXd sign = 1.0 - 2.0 * (p.b.array() < 0.0).cast<double>();
    p.A.array().colwise() *= sign.array();
    p.b.array() *= sign.array();

    std::vector<int> basis;
    return solve_relaxation(p, basis);
}