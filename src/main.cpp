#include "SchrodingerSolver.h"

#include <algorithm>
#include <iomanip>
#include <iostream>
#include <vector>

int main()
{
    const double alpha = 2.0;
    const std::vector<double> lengths = {1.0, 2.0, 3.0};
    const std::vector<double> steps = {0.1, 0.05, 0.025, 0.01, 0.005, 0.0025, 0.001};
    const int numStates = 3;
    constexpr double normTol = 1e-12;

    double maxNormErr = 0.0;

    std::cout << "L     h        N       n   E              res        I                  |I-1|\n";

    for (double L : lengths) {
        for (double h : steps) {
            SchrodingerSolver solver(alpha, L, h);
            maxNormErr = std::max(maxNormErr, solver.solve(numStates));
        }
        std::cout << '\n';
    }

    std::cout << "Check global de normalizacion: max|I - 1| = "
              << std::scientific << std::setprecision(2) << maxNormErr
              << ((maxNormErr < normTol) ? " [OK]\n" : " [REVISAR]\n");

    return 0;
}
