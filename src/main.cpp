#include <iostream>
#include <fstream>
#include <vector>
#include <string>

static double potential(double x, double alpha) {
    return alpha * x * x;
}

static std::vector<double> integrateWaveFunction(double energy, double L, double alpha, double h)
{
    const double N = 2.0 * L / static_cast<double>(h);
    std::vector<double> phi(N+1, 0.0);
    phi[0] = 0.0;
    phi[1] = 1e-5;

    for(size_t i = 1; i < N; i++){
        const double x = -L + static_cast<double>(i) * h;
        phi[i+1] = ((potential(x, alpha) - energy) * 2 * h * h + 2) * phi[i] - phi[i-1];
    }

    return phi;
}

int main()
{
    const double alpha = 2.0;
    const std::vector<double> L = {1.0, 2.0, 3.0};
    const std::vector<double> steps = {0.1, 0.05, 0.025, 0.01, 0.005, 0.0025, 0.001};
    int numStates = 3;

    for(double length : L){
        for(size_t i = 0; i < steps.size(); i++){
            double h = steps[i];
            std::vector<double> energies(numStates, 0.0);
            std::vector<std::vector<double>> wavefunctions(numStates);

            for(int n = 0; n < numStates; n++){
                std::vector<double> phi = integrateWaveFunction(energies[0], length, alpha, h);
            }
        }
    }
    return 0;
}