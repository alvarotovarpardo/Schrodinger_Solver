#pragma once

#include <functional>

class SchrodingerSolver {
private:
    double alpha;
    double L;
    double h;
    std::size_t N;
    double tol;

    double potential(double x) const;
    int countEigenvaluesBelow(double energy) const;
    double findEigenvalue(int stateIndex) const;
    std::vector<double> integrateWaveFunction(double energy) const;
    double integrateProbability(const std::vector<double>& phi) const;
    void normalizeWaveFunction(std::vector<double>& phi) const;
    static double boundaryResidual(const std::vector<double>& phi);
public:
    SchrodingerSolver(double alpha, double L, double h, double tol = 1e-10);
    
    double solve(int numStates) const;
};