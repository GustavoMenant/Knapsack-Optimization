#include "Gomory.hpp"

#include <iostream>
#include <vector>

using Eigen::MatrixXd;
using Eigen::VectorXd;

// Mochila 0-1 aplicada à seleção de projetos com orçamento limitado.
// Uma empresa tem R$ 47 mil para investir e 6 projetos candidatos. O projeto i
// custa w_i e tem retorno esperado v_i, em mil reais. x_i = 1 se ele é escolhido.
//
//   max  sum_i v_i x_i
//   s.a. sum_i w_i x_i <= W,   x_i em {0, 1}
//
// Forma padrão (min -v^T x) com n itens
//   sum_i w_i x_i + s0 = W       (folga da capacidade)
//   x_i + s_i = 1                (limite superior de cada item)
//   x, s >= 0 e inteiros
// São 2n + 1 colunas (x_0..x_{n-1}, s0, s_1..s_n) e n + 1 linhas.
Problem build_knapsack(const std::vector<int>& values, const std::vector<int>& weights,
    int capacity) {
    const int n = static_cast<int>(values.size());
    const int m = n + 1;
    const int cols = 2 * n + 1;

    Problem p;
    p.A = MatrixXd::Zero(m, cols);
    p.b = VectorXd::Zero(m);
    p.c = VectorXd::Zero(cols);

    for (int i = 0; i < n; ++i) p.A(0, i) = weights[i];
    p.A(0, n) = 1.0;
    p.b(0) = capacity;

    for (int i = 0; i < n; ++i) {
        p.A(i + 1, i) = 1.0;
        p.A(i + 1, n + 1 + i) = 1.0;
        p.b(i + 1) = 1.0;
        p.c(i) = -values[i];
    }
    return p;
}

int main() {
    const std::vector<int> values = { 10, 13, 18, 31, 7, 15 };
    const std::vector<int> weights = { 11, 15, 20, 35, 10, 33 };
    const int capacity = 47;
    const int n = static_cast<int>(values.size());

    const Problem knapsack = build_knapsack(values, weights, capacity);

    const Solution relaxation = solve(knapsack);
    std::cout << "Relaxacao linear: valor = " << -relaxation.z
        << "\n  x = " << relaxation.x.head(n).transpose() << "\n\n";

    const Solution integer = solve_integer(knapsack);
    if (integer.s != Situation::Optimal) {
        std::cout << "Nao foi possivel resolver o problema da mochila.\n";
        return 1;
    }

    std::cout << "Solucao inteira (Gomory) = " << -integer.z << "\n";
    int total_weight = 0;
    for (int i = 0; i < n; ++i) {
        if (integer.x(i) > 0.5) {
            std::cout << "  item " << i + 1 << " (valor " << values[i]
                << ", peso " << weights[i] << ")\n";
            total_weight += weights[i];
        }
    }
    std::cout << "  peso total = " << total_weight << " / " << capacity << "\n";
    return 0;
}