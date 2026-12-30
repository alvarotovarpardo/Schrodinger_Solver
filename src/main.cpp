#include <algorithm>
#include <cmath>
#include <cstddef>
#include <iomanip>
#include <iostream>
#include <stdexcept>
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
    if (N < 2)
        throw std::invalid_argument("integrateWaveFunction: N debe ser >= 2.");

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
    if (N < 2)
        throw std::invalid_argument("countEigenvaluesBelow: N debe ser >= 2.");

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
    if (N < 2)
        throw std::invalid_argument("findEigenvalue: N debe ser >= 2.");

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

static double integrateProbability(const std::vector<double>& phi, double step)
{
    if (phi.size() < 2 || step <= 0.0)
        throw std::invalid_argument("integrateProbability: datos de malla invalidos.");

    const std::size_t N = phi.size() - 1;
    double integral = 0.0;

    if (N >= 2 && N % 2 == 0) {
        // Regla de Simpson compuesta cuando N es par
        integral = phi[0] * phi[0] + phi[N] * phi[N];
        for (std::size_t i = 1; i < N; ++i) {
            const double weight = (i % 2 == 1) ? 4.0 : 2.0;
            integral += weight * phi[i] * phi[i];
        }
        integral *= step / 3.0;
    } else {
        // Regla del trapecio compuesta cuando N es impar
        integral = 0.5 * (phi[0] * phi[0] + phi[N] * phi[N]);
        for (std::size_t i = 1; i < N; ++i)
            integral += phi[i] * phi[i];
        integral *= step;
    }

    return integral;
}

static void normalizeWaveFunction(std::vector<double>& phi, double step)
{
    const double normSq = integrateProbability(phi, step);
    if (!std::isfinite(normSq) || normSq <= 0.0)
        throw std::runtime_error("normalizeWaveFunction: norma invalida.");

    const double invNorm = 1.0 / std::sqrt(normSq);
    for (double& val : phi)
        val *= invNorm;
}

// Residuo relativo en el contorno derecho: |phi(L)| / max|phi|
static double boundaryResidual(const std::vector<double>& phi)
{
    double maxAbs = 0.0;
    for (double val : phi)
        maxAbs = std::max(maxAbs, std::abs(val));
    return (maxAbs > 0.0) ? std::abs(phi.back()) / maxAbs : 0.0;
}

int main()
{
    const double alpha = 2.0;
    const std::vector<double> L = {1.0, 2.0, 3.0};
    const std::vector<double> steps = {0.1, 0.05, 0.025, 0.01, 0.005, 0.0025, 0.001};
    const int numStates = 3;
    constexpr double normTol = 1e-12;

    double maxNormErr = 0.0;

    std::cout << "L     h        N       n   E              res        I                  |I-1|\n";

    for (double length : L) {
        for (std::size_t i = 0; i < steps.size(); ++i) {
            const double h = steps[i];
            const std::size_t N = static_cast<std::size_t>(std::llround(2.0 * length / h));
            const double step = 2.0 * length / static_cast<double>(N);

            std::vector<double> energies(numStates, 0.0);
            std::vector<std::vector<double>> wavefunctions(numStates);

            for (int n = 0; n < numStates; ++n) {
                const double energy = findEigenvalue(n + 1, length, alpha, h);
                std::vector<double> phi = integrateWaveFunction(energy, length, alpha, h);
                normalizeWaveFunction(phi, step);

                const double res = boundaryResidual(phi);
                const double normCheck = integrateProbability(phi, step);
                const double normErr = std::abs(normCheck - 1.0);
                maxNormErr = std::max(maxNormErr, normErr);

                energies[n] = energy;
                wavefunctions[n] = std::move(phi);

                std::cout << std::fixed << std::setprecision(1) << std::setw(3) << length << "   "
                          << std::setprecision(4) << std::setw(6) << step << "   "
                          << std::setw(5) << N << "   "
                          << (n + 1) << "   "
                          << std::setprecision(8) << std::setw(12) << energy << "   "
                          << std::scientific << std::setprecision(2) << res << "   "
                          << std::fixed << std::setprecision(14) << normCheck << "   "
                          << std::scientific << std::setprecision(2) << normErr << '\n';
            }
        }
        std::cout << '\n';
    }

    std::cout << "Check global de normalizacion: max|I - 1| = "
              << std::scientific << std::setprecision(2) << maxNormErr
              << ((maxNormErr < normTol) ? " [OK]\n" : " [REVISAR]\n");

    return 0;
}
