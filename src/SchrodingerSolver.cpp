#include "SchrodingerSolver.h"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>

SchrodingerSolver::SchrodingerSolver(double alpha, double L, double h, double tol)
    : alpha(alpha), L(L), h(0.0), N(0), tol(tol)
{
    if (L <= 0.0)
        throw std::invalid_argument("Length must be positive.");
    if (h <= 0.0)
        throw std::invalid_argument("Step size must be positive.");
    if (tol <= 0.0)
        throw std::invalid_argument("Tolerance must be positive.");

    const long long rawIntervals = std::llround(2.0 * L / h);
    if (rawIntervals < 2)
        throw std::invalid_argument("Number of intervals must be >= 2.");

    N = static_cast<std::size_t>(rawIntervals);
    this->h = 2.0 * L / static_cast<double>(N);
}

double SchrodingerSolver::potential(double x) const
{
    return alpha * x * x;
}

int SchrodingerSolver::countEigenvaluesBelow(double energy) const
{
    const double h2Factor = 2.0 * h * h;
    constexpr double tiny = 1e-30;

    int count = 0;
    double y = 0.0;

    for (std::size_t i = 1; i < N; ++i) {
        const double x = -L + static_cast<double>(i) * h;
        const double diag = 2.0 + h2Factor * (potential(x) - energy);

        if (i == 1) {
            y = diag;
        } else {
            if (std::abs(y) < tiny)
                y = (y >= 0.0) ? tiny : -tiny;
            y = diag - 1.0 / y;
        }

        // Cada cociente negativo equivale a un cambio de signo en phi
        if (y < 0.0)
            ++count;
    }

    return count;
}

double SchrodingerSolver::findEigenvalue(int stateIndex) const
{
    if (stateIndex < 1 || static_cast<std::size_t>(stateIndex) >= N)
        throw std::invalid_argument("findEigenvalue: stateIndex fuera de rango.");

    // Para V(x) >= 0, todos los autovalores son estrictamente positivos
    double eLow = 0.0;
    double eHigh = 1.0;

    while (countEigenvaluesBelow(eHigh) < stateIndex)
        eHigh *= 2.0;

    for (int iter = 0; iter < 100 && (eHigh - eLow) > tol; ++iter) {
        const double eMid = 0.5 * (eLow + eHigh);
        if (eMid == eLow || eMid == eHigh)
            break;

        if (countEigenvaluesBelow(eMid) < stateIndex)
            eLow = eMid;
        else
            eHigh = eMid;
    }

    return 0.5 * (eLow + eHigh);
}

std::vector<double> SchrodingerSolver::integrateWaveFunction(double energy) const
{
    const double h2Factor = 2.0 * h * h;

    std::vector<double> phi(N + 1, 0.0);
    phi[0] = 0.0;
    phi[1] = 1e-5;

    for (std::size_t i = 1; i < N; ++i) {
        const double x = -L + static_cast<double>(i) * h;
        phi[i + 1] = ((potential(x) - energy) * h2Factor + 2.0) * phi[i] - phi[i - 1];
    }

    return phi;
}

double SchrodingerSolver::integrateProbability(const std::vector<double>& phi) const
{
    if (phi.size() < 2)
        throw std::invalid_argument("integrateProbability: datos de malla invalidos.");

    const std::size_t N = phi.size() - 1;
    double integral = 0.0;

    if (N >= 2 && N % 2 == 0) {
        // Simpson when N is even
        integral = phi[0] * phi[0] + phi[N] * phi[N];
        for (std::size_t i = 1; i < N; ++i) {
            const double weight = (i % 2 == 1) ? 4.0 : 2.0;
            integral += weight * phi[i] * phi[i];
        }
        integral *= h / 3.0;
    } else {
        // Trapezoid when N is odd
        integral = 0.5 * (phi[0] * phi[0] + phi[N] * phi[N]);
        for (std::size_t i = 1; i < N; ++i)
            integral += phi[i] * phi[i];
        integral *= h;
    }

    return integral;
}

void SchrodingerSolver::normalizeWaveFunction(std::vector<double>& phi) const
{
    const double normSq = integrateProbability(phi);
    if (!std::isfinite(normSq) || normSq <= 0.0)
        throw std::runtime_error("normalizeWaveFunction: invalid norm.");

    const double invNorm = 1.0 / std::sqrt(normSq);
    for (double& val : phi)
        val *= invNorm;
}

// Residuals: |phi(L)| / max|phi|
double SchrodingerSolver::boundaryResidual(const std::vector<double>& phi)
{
    double maxAbs = 0.0;
    for (double val : phi)
        maxAbs = std::max(maxAbs, std::abs(val));
    return (maxAbs > 0.0) ? std::abs(phi.back()) / maxAbs : 0.0;
}

double SchrodingerSolver::solve(int numStates) const
{
    if (numStates < 1)
        throw std::invalid_argument("solve: numStates must be >= 1.");

    double maxNormErr = 0.0;

    for (int n = 0; n < numStates; ++n) {
        const double energy = findEigenvalue(n + 1);
        std::vector<double> phi = integrateWaveFunction(energy);
        normalizeWaveFunction(phi);

        const double res = boundaryResidual(phi);
        const double normCheck = integrateProbability(phi);
        const double normErr = std::abs(normCheck - 1.0);
        maxNormErr = std::max(maxNormErr, normErr);

        std::cout << std::fixed << std::setprecision(1) << std::setw(3) << L << "   "
                  << std::setprecision(4) << std::setw(6) << h << "   "
                  << std::setw(5) << N << "   "
                  << (n + 1) << "   "
                  << std::setprecision(8) << std::setw(12) << energy << "   "
                  << std::scientific << std::setprecision(2) << res << "   "
                  << std::fixed << std::setprecision(14) << normCheck << "   "
                  << std::scientific << std::setprecision(2) << normErr << '\n';
    }

    return maxNormErr;
}
