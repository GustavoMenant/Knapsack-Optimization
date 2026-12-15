#include "Simplex.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <stdexcept>

using Eigen::MatrixXd;
using Eigen::VectorXd;

namespace {

    // O quadro (tableau) tem m + 1 linhas. As m primeiras são as restrições e a
    // última guarda os custos relativos c_j - z_j. A última coluna é o lado direito b.

    // Monta o primeiro quadro [A | b] com a linha dos custos ainda vazia
    MatrixXd first_tableau(const MatrixXd& A, const VectorXd& b) {
        MatrixXd T = MatrixXd::Zero(A.rows() + 1, A.cols() + 1);
        T.topLeftCorner(A.rows(), A.cols()) = A;
        T.topRightCorner(A.rows(), 1) = b;
        return T;
    }

    // Lê a solução no quadro. Cada variável básica vale o b da sua linha e as outras valem zero
    VectorXd tableau_solution(const MatrixXd& T, const std::vector<int>& basis) {
        VectorXd x = VectorXd::Zero(T.cols() - 1);
        for (std::size_t i = 0; i < basis.size(); ++i) {
            x(basis[i]) = T(static_cast<Eigen::Index>(i), T.cols() - 1);
        }
        return x;
    }

    // Pivoteia no elemento (row, col). Divide a linha do pivô pelo pivô e zera a
    // coluna do pivô nas outras linhas, inclusive na linha dos custos
    void pivot(MatrixXd& T, std::vector<int>& basis, int row, int col) {
        T.row(row) /= T(row, col);
        for (int i = 0; i < T.rows(); ++i) {
            if (i == row) continue;
            const double factor = T(i, col);
            T.row(i) -= factor * T.row(row);
        }
        basis[row] = col;

        // Valores menores que a tolerância são erro de arredondamento e viram zero.
        // Sem isso, um b_i que deveria ser 0 fica como 1e-12, os empates da regra
        // de Bland deixam de ser detectados e o simplex pode ciclar.
        T = (T.array().abs() < tolerance).select(0.0, T);
    }

    // Coluna de folga "somada" da linha i, com 1 nessa linha e 0 nas outras.
    // Devolve -1 se não houver.
    int slack_column(const MatrixXd& A, int i) {
        for (int j = 0; j < A.cols(); ++j) {
            if (A(i, j) != 1.0) continue;
            bool unit = true;
            for (int k = 0; k < A.rows(); ++k) {
                if (k != i && A(k, j) != 0.0) unit = false;
            }
            if (unit) return j;
        }
        return -1;
    }

    // Iterações do simplex no quadro com o custo c.
    // Só as colunas 0 .. allowed-1 podem entrar na base.
    // Usa a regra de Bland, que evita ciclagem. Entra a primeira coluna com custo
    // relativo negativo e, no empate do teste da razão, sai a de menor índice.
    Situation run_simplex(MatrixXd& T, std::vector<int>& basis, const VectorXd& c, int allowed) {
        const int m = static_cast<int>(T.rows()) - 1;
        const int rhs = static_cast<int>(T.cols()) - 1;
        const int max_iterations = 1000 * (m + rhs);   // proteção contra laço infinito

        // A linha dos custos relativos recebe c_j menos c_B(i) vezes a linha i
        T.row(m).setZero();
        T.row(m).head(c.size()) = c.transpose();
        for (int i = 0; i < m; ++i) {
            const double cost_basic = c(basis[i]);
            T.row(m) -= cost_basic * T.row(i);
        }

        for (int iteration = 0; iteration < max_iterations; ++iteration) {
            int entering = -1;
            for (int j = 0; j < allowed; ++j) {
                if (T(m, j) < -tolerance) {
                    entering = j;
                    break;
                }
            }
            if (entering == -1) return Situation::Optimal;

            // Teste da razão. Sai a linha de menor b_i / T(i, k) com T(i, k) > 0
            int leaving = -1;
            double step = std::numeric_limits<double>::infinity();
            for (int i = 0; i < m; ++i) {
                if (T(i, entering) <= tolerance) continue;
                const double ratio = T(i, rhs) / T(i, entering);
                const bool smaller = ratio < step - tolerance;
                const bool tie = ratio <= step + tolerance && leaving != -1 && basis[i] < basis[leaving];
                if (leaving == -1 || smaller || tie) {
                    step = ratio;
                    leaving = i;
                }
            }
            if (leaving == -1) return Situation::Unlimited;      // coluna sem elemento positivo

            pivot(T, basis, leaving, entering);
        }
        throw std::runtime_error("maximum number of iterations exceeded");
    }

    // Artificial que sobrou na base (com valor zero) é trocada por uma variável original.
    // Se nenhuma serve, a restrição é redundante e a artificial fica.
    void expel_artificials(MatrixXd& T, std::vector<int>& basis, int n) {
        const int m = static_cast<int>(T.rows()) - 1;

        for (int i = 0; i < m; ++i) {
            if (basis[i] < n) continue;

            for (int j = 0; j < n; ++j) {
                if (std::abs(T(i, j)) > tolerance) {
                    pivot(T, basis, i, j);          // pivô degenerado (b_i = 0)
                    break;
                }
            }
        }
    }

} // namespace

Solution solve_relaxation(const Problem& p, std::vector<int>& basis) {
    const int m = static_cast<int>(p.A.rows());
    const int n = static_cast<int>(p.A.cols());

    // Fase I. Minimiza a soma das artificiais s.a. Ax + Ia = b com x >= 0 e a >= 0.
    // Pela Opção A, cada restrição que já tem uma folga "somada" começa com essa
    // folga na base. As outras começam com a sua artificial, na coluna n + i.
    MatrixXd A_artificial(m, n + m);
    A_artificial << p.A, MatrixXd::Identity(m, m);

    VectorXd c_phase1 = VectorXd::Zero(n + m);
    c_phase1.tail(m).setOnes();

    basis.assign(m, 0);
    for (int i = 0; i < m; ++i) {
        const int slack = slack_column(p.A, i);
        basis[i] = (slack != -1) ? slack : n + i;
    }

    // As artificiais nunca voltam para a base depois de sair
    MatrixXd T = first_tableau(A_artificial, p.b);
    run_simplex(T, basis, c_phase1, n);

    const VectorXd x_phase1 = tableau_solution(T, basis);
    if (c_phase1.dot(x_phase1) > tolerance) {
        return { Situation::Infeasible, VectorXd(), std::numeric_limits<double>::quiet_NaN() };
    }

    expel_artificials(T, basis, n);

    // Fase II. Usa o custo original e as artificiais não podem entrar
    VectorXd c_phase2 = VectorXd::Zero(n + m);
    c_phase2.head(n) = p.c;

    const Situation situation = run_simplex(T, basis, c_phase2, n);

    const VectorXd x = tableau_solution(T, basis).head(n);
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