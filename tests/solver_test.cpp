#define main helmholtz_main
#include "main.cpp"
#undef main

int main() {
    for (int n : {20, 80}) {
        for (bool compact : {false, true}) {
            std::vector<double> rhs;
            const SparseMatrix matrix = assembleMatrix(n, 100.0, compact, rhs);
            for (double& value : rhs) {
                value *= 1e-20;
            }
            const SolveResult result = solveSystem(matrix, rhs, n, 100.0, compact, 20000, 1e-10);
            if (result.solver != "seno" || result.iterations != 0 ||
                trueRelativeResidual(matrix, rhs, result.values) > 1e-10) {
                return 1;
            }
        }
    }

    std::vector<double> rhs;
    const SparseMatrix matrix = assembleMatrix(4, 6.0, false, rhs);
    for (double& value : rhs) {
        value *= 1e-20;
    }
    try {
        solveSystem(matrix, rhs, 4, 6.0, false, 20000, 1e-10);
        return 2;
    } catch (const std::runtime_error& error) {
        if (std::string(error.what()).find("singular") == std::string::npos) {
            return 3;
        }
    }
    std::fill(rhs.begin(), rhs.end(), 0.0);
    const SolveResult zero = solveSystem(matrix, rhs, 4, 6.0, false, 20000, 1e-10);
    if (zero.iterations != 0 || zero.relativeResidual != 0.0 || zero.solver != "BiCGSTAB") {
        return 4;
    }
    return 0;
}
