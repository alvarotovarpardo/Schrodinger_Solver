#include <cmath>
#include <cstddef>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

static double potential(double x, double alpha)
{
    return alpha * x * x;
}

static std::vector<double> integrateWaveFunction(double energy, double L, double alpha, double h)
{
    if (h <= 0.0)
        throw std::invalid_argument("integrateWaveFunction: h debe ser positivo.");

    const std::size_t N = static_cast<std::size_t>(std::llround(2.0 * L / h));
    const double step = 2.0 * L / static_cast<double>(N);
    const double h2Factor = 2.0 * step * step;

    std::vector<double> phi(N + 1, 0.0);
    phi[0] = 0.0;
    phi[1] = 1e-5;

    for (std::size_t i = 1; i < N; ++i) {
        const double x = -L + static_cast<double>(i) * step;
        phi[i + 1] = ((potential(x, alpha) - energy) * h2Factor + 2.0) * phi[i] - phi[i - 1];
    }

    return phi;
}

static int countEigenvaluesBelow(double energy, double L, double alpha, double h)
{
    if (h <= 0.0)
        throw std::invalid_argument("countEigenvaluesBelow: h debe ser positivo.");

    const std::size_t N = static_cast<std::size_t>(std::llround(2.0 * L / h));
    const double step = 2.0 * L / static_cast<double>(N);
    const double h2Factor = 2.0 * step * step;
    constexpr double tiny = 1e-30;

    int count = 0;
    double y = 0.0;

    for (std::size_t i = 1; i < N; ++i) {
        const double x = -L + static_cast<double>(i) * step;
        const double diag = 2.0 + h2Factor * (potential(x, alpha) - energy);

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

static double findEigenvalue(int stateIndex, double L, double alpha, double h, double tol = 1e-12)
{
    if (h <= 0.0)
        throw std::invalid_argument("findEigenvalue: h debe ser positivo.");

    const std::size_t N = static_cast<std::size_t>(std::llround(2.0 * L / h));

    if (stateIndex < 1 || static_cast<std::size_t>(stateIndex) >= N)
        throw std::invalid_argument("findEigenvalue: stateIndex fuera de rango.");

    // Para V(x) >= 0, todos los autovalores son estrictamente positivos
    double eLow = 0.0;
    double eHigh = 1.0;

    while (countEigenvaluesBelow(eHigh, L, alpha, h) < stateIndex)
        eHigh *= 2.0;

    for (int iter = 0; iter < 100 && (eHigh - eLow) > tol; ++iter) {
        const double eMid = 0.5 * (eLow + eHigh);
        if (eMid == eLow || eMid == eHigh)
            break;

        if (countEigenvaluesBelow(eMid, L, alpha, h) < stateIndex)
            eLow = eMid;
        else
            eHigh = eMid;
    }

    return 0.5 * (eLow + eHigh);
}

int main()
{
    const double alpha = 2.0;
    const std::vector<double> L = {1.0, 2.0, 3.0};
    const std::vector<double> steps = {0.1, 0.05, 0.025, 0.01, 0.005, 0.0025, 0.001};
    const int numStates = 3;

    for (double length : L) {
        for (std::size_t i = 0; i < steps.size(); ++i) {
            const double h = steps[i];
            std::vector<double> energies(numStates, 0.0);
            std::vector<std::vector<double>> wavefunctions(numStates);

            for (int n = 0; n < numStates; ++n) {
                const double energy = findEigenvalue(n + 1, length, alpha, h);
                std::vector<double> phi = integrateWaveFunction(energy, length, alpha, h);

                energies[n] = energy;
                wavefunctions[n] = std::move(phi);
            }
        }
    }
    return 0;
}
