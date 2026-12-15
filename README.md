# Knapsack Optimization

Integer programming from scratch: a tabular two-phase Simplex method with Gomory cutting planes,
applied to a 0-1 knapsack problem. Written in C++ with [Eigen](https://eigen.tuxfamily.org), which is
used only for the linear algebra. No optimization library is used.

## The problem

A company has a budget of R$ 47 thousand and 6 candidate projects. Project $i$ costs $w_i$ and has
an expected return $v_i$ (both in thousands of reais). Each project is either done in full or not
at all, and the goal is the largest total return within the budget.

| Project | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---|---|---|---|---|---|
| Cost $w_i$ | 11 | 15 | 20 | 35 | 10 | 33 |
| Return $v_i$ | 10 | 13 | 18 | 31 | 7 | 15 |

With $x_i = 1$ if project $i$ is chosen and $x_i = 0$ otherwise, this is a 0-1 knapsack problem:

$$
\max \; \sum_{i=1}^{6} v_i x_i
\quad \text{s.t.} \quad \sum_{i=1}^{6} w_i x_i \le 47,
\qquad x_i \in \{0, 1\}
$$

The solver works with the standard form $\min c^\top x$ s.t. $Ax = b$, $x \ge 0$. The knapsack
is written in that form with $c = -v$, a slack $s_0$ for the budget and one constraint
$x_i + s_i = 1$ per project, which keeps $x_i \le 1$. That gives 13 variables and 7 constraints,
all with integer data.

## Method

### Tabular Simplex (two phases)

The tableau has one row per constraint and a last row with the reduced costs $c_j - z_j$. The last
column holds $b$, and each pivot is a set of row operations.

- **First basis.** A constraint that already has a slack column (1 in its row and 0 elsewhere)
  starts with that slack in the basis. Every other constraint gets an artificial variable.
- **Phase I** minimizes the sum of the artificial variables. If that sum stays positive, the
  problem is infeasible. An artificial left in the basis at zero is swapped for a problem
  variable, and if none fits, the constraint is redundant.
- **Phase II** uses the original costs, and artificial variables may not re-enter the basis.
- **Pivoting rule.** The method uses Bland's rule, which prevents cycling. The first column with a
  negative reduced cost enters, and the ratio test picks the leaving row, with ties going to the
  smallest index. The method stops at optimality (all reduced costs $\ge 0$) or reports an
  unbounded problem (no positive entry in the entering column).
- **Rounding.** After each pivot, entries smaller than $10^{-9}$ are set to zero. Otherwise
  degenerate ties are missed and the method can cycle.

### Gomory cuts

1. Solve the linear relaxation with the Simplex method. If every basic variable is integer, stop.
2. Take the row of the final tableau whose basic variable has the largest fractional part,
   $x_B + \sum_j a_j x_j = b_r$.
3. Build the cut $\sum_j f_j x_j \ge f_0$ from that row, as explained below.
4. Add the cut as the new constraint $\sum_j f_j x_j - s = f_0$ with $s \ge 0$, and go back to step 1.

**Why the cut works.** Every number in the row is written as an integer part plus a fraction in
$[0, 1)$, that is $a_j = \lfloor a_j \rfloor + f_j$ and $b_r = \lfloor b_r \rfloor + f_0$. Moving
the integer parts to one side gives

$$
\sum_j f_j x_j - f_0 = \lfloor b_r \rfloor - x_B - \sum_j \lfloor a_j \rfloor x_j
$$

For any integer solution the right side is an integer, and the left side is greater than $-1$,
so it is $\ge 0$. This gives the cut

$$
\sum_j f_j x_j \ge f_0
$$

It holds for every integer point. At the current solution the nonbasic variables are zero, so
the cut would read $0 \ge f_0$, which is false, and that fractional solution is removed.

Because $A$ and $b$ are integer, the slack variables, including each new $s$, are integer as
well, so later cuts stay valid. After each cut the problem is solved again with the two-phase
Simplex method.

## Project structure

| File | Description |
|---|---|
| `include/Simplex.hpp`, `src/Simplex.cpp` | Tabular two-phase Simplex method. |
| `include/Gomory.hpp`, `src/Gomory.cpp` | Gomory cuts on top of the Simplex method. |
| `src/Knapsack.cpp` | The knapsack model and data. Solves the relaxation and the integer problem. |
| `CMakeLists.txt`, `CMakePresets.json` | CMake build (C++20). |
| `vcpkg.json` | Dependency manifest (Eigen). |

## Build and run

**Visual Studio:** open the folder, select a preset and run `Simplex`. vcpkg installs Eigen from
`vcpkg.json`.

**Command line** (needs CMake, a C++20 compiler and Eigen 3):

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build
./build/Simplex
```

If you get Eigen from vcpkg, also pass
`-DCMAKE_TOOLCHAIN_FILE=<vcpkg root>/scripts/buildsystems/vcpkg.cmake`.

## Result

```text
Relaxacao linear: valor = 42.1714
  x =        1        0        1 0.457143        0        0

Solucao inteira (Gomory) = 41
  item 1 (valor 10, peso 11)
  item 2 (valor 13, peso 15)
  item 3 (valor 18, peso 20)
  peso total = 46 / 47
```

- **Linear relaxation.** It reaches a return of 42.17 by taking 45.7% of project 4, which is not
  allowed in practice. It needs 5 pivots and no Phase I, because every row already has a slack.
- **Integer solution.** Projects 1, 2 and 3 give a return of 41 at a cost of 46. The method needs
  4 cuts and 5 linear programs, 49 pivots in total.
- **Checks.** Dynamic programming gives the same optimum of 41. Projects 1 and 4 tie with it, also
  returning 41 at a cost of 46.

## Notes

- Pure Gomory cuts converge slowly and accumulate rounding error. They work well here, but on
  larger or harder instances combining them with branch-and-bound (branch-and-cut) is more
  reliable.
- For the derivation of the cut, see
  [Generating Gomory's Cuts: the HOW and WHY](https://www.ou.edu/class/che-design/che5480-11/Gomory%20Cuts-The%20How%20and%20the%20Why.pdf).
