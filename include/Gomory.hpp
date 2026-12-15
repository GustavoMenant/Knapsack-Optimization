#pragma once

#include "Simplex.hpp"

// Valores quase inteiros contam como inteiros.
double fractional_part(double v);

// Acrescenta a p o corte de Gomory da linha 'row' da base.
// A variável básica dessa linha tem parte fracionária f0 > 0.
// O corte entra como uma nova igualdade com uma variável de excesso.
void add_gomory_cut(Problem& p, const std::vector<int>& basis, int row, double f0);

// Resolve min c^T x s.a. A x = b, x >= 0 e x inteiro. Exige A e b inteiros.
Solution solve_integer(Problem p);