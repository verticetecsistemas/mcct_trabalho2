#include <algorithm>
#include <charconv>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <system_error>
#include <vector>

namespace {

constexpr double PI = 3.1415926535897932384626433832795;

struct Entry {
    int column;
    double value;
};

struct SparseMatrix {
    int size;
    std::vector<std::vector<Entry>> rows;

    explicit SparseMatrix(int n) : size(n), rows(n) {}

    void add(int row, int column, double value) {
        for (Entry& entry : rows[row]) {
            if (entry.column == column) {
                entry.value += value;
                return;
            }
        }
        rows[row].push_back({column, value});
    }

    std::vector<double> diagonal() const {
        std::vector<double> result(size, 1.0);
        for (int row = 0; row < size; ++row) {
            for (const Entry& entry : rows[row]) {
                if (entry.column == row && std::abs(entry.value) > 1e-14) {
                    result[row] = entry.value;
                }
            }
        }
        return result;
    }

    std::vector<double> multiply(const std::vector<double>& x) const {
        std::vector<double> result(size, 0.0);
        for (int row = 0; row < size; ++row) {
            for (const Entry& entry : rows[row]) {
                result[row] += entry.value * x[entry.column];
            }
        }
        return result;
    }
};

struct Options {
    std::vector<int> grids{20, 40, 80};
    std::vector<double> waveNumbers{1.0, 20.0, 40.0, 100.0};
    std::string outputDirectory = "resultados";
    std::string method = "both";
    int maximumIterations = 20000;
    double tolerance = 1e-10;
};

struct Norms {
    double l2;
    double ell2;
    double l1;
    double h1;
    double h2Laplacian;
    double h1Semi;
    double h2Semi;
    double hInfinity;
};

struct SolveResult {
    std::vector<double> values;
    int iterations;
    double relativeResidual;
    std::string solver;
};

struct SolverBreakdown : std::runtime_error {
    int iterations;

    SolverBreakdown(const std::string& message, int count)
        : std::runtime_error(message), iterations(count) {}
};

std::string formatWaveNumber(double waveNumber) {
    if (!std::isfinite(waveNumber)) {
        throw std::invalid_argument("O numero de onda deve ser finito");
    }
    char buffer[64];
    const auto result = std::to_chars(buffer, buffer + sizeof(buffer), waveNumber,
                                      std::chars_format::general);
    if (result.ec != std::errc{}) {
        throw std::runtime_error("Nao foi possivel formatar o numero de onda");
    }
    return std::string(buffer, result.ptr);
}

std::vector<double> parseNumbers(const std::string& text) {
    std::vector<double> values;
    std::stringstream stream(text);
    std::string item;
    while (std::getline(stream, item, ',')) {
        values.push_back(std::stod(item));
    }
    return values;
}

std::vector<int> parseIntegers(const std::string& text) {
    std::vector<int> values;
    for (double value : parseNumbers(text)) {
        values.push_back(static_cast<int>(value));
    }
    return values;
}

void parseArguments(int argc, char** argv, Options& options) {
    for (int i = 1; i < argc; ++i) {
        const std::string argument(argv[i]);
        const auto equals = argument.find('=');
        const std::string name = argument.substr(0, equals);
        const std::string value =
            equals == std::string::npos ? std::string() : argument.substr(equals + 1);

        if (name == "--grids") {
            options.grids = parseIntegers(value);
        } else if (name == "--k") {
            options.waveNumbers = parseNumbers(value);
        } else if (name == "--method") {
            options.method = value;
            if (options.method != "p1" && options.method != "p2" &&
                options.method != "both") {
                throw std::invalid_argument("--method deve ser p1, p2 ou both");
            }
        } else if (name == "--output") {
            options.outputDirectory = value;
        } else if (name == "--max-it") {
            options.maximumIterations = std::stoi(value);
        } else if (name == "--tol") {
            options.tolerance = std::stod(value);
        } else if (name == "--help") {
            std::cout
                << "Uso: helmholtz [--grids=20,40,80] [--k=1,20,40,100]\n"
                << "                [--method=p1|p2|both] [--output=resultados]\n"
                << "                [--max-it=20000] [--tol=1e-10]\n";
            std::exit(0);
        } else {
            throw std::invalid_argument("Opcao desconhecida: " + name);
        }
    }
}

// Norma de contorno do Grupo 2: três ondas planas com amplitude unitária.
double exactSolution(double x, double y, double waveNumber) {
    constexpr double theta1 = PI / 16.0;
    constexpr double theta2 = PI / 8.0;
    constexpr double theta3 = 3.0 * PI / 16.0;
    return std::cos(waveNumber * (x * std::cos(theta1) + y * std::sin(theta1))) +
           std::cos(waveNumber * (x * std::cos(theta2) + y * std::sin(theta2))) +
           std::cos(waveNumber * (x * std::cos(theta3) + y * std::sin(theta3)));
}

int node(int i, int j, int n) {
    return j * n + i;
}

void addBoundaryRow(SparseMatrix& matrix, std::vector<double>& rhs, int row,
                    double x, double y, double waveNumber) {
    matrix.add(row, row, 1.0);
    rhs[row] = exactSolution(x, y, waveNumber);
}

struct StencilCoefficients {
    double center;
    double axial;
    double diagonal;
};

StencilCoefficients completeNinePointCoefficients(double h, double waveNumber) {
    const long double q = static_cast<long double>(waveNumber) * h;
    const long double q2 = q * q;
    const long double invH2 = 1.0L / (static_cast<long double>(h) * h);
    if (!std::isfinite(q2)) {
        throw std::invalid_argument("Numero de onda invalido para o metodo P2");
    }
    if (std::abs(q) < 1e-8L) {
        return {static_cast<double>((-10.0L / 3.0L + q2) * invH2),
                static_cast<double>(2.0L / 3.0L * invH2),
                static_cast<double>(1.0L / 6.0L * invH2)};
    }

    const long double pi = std::acos(-1.0L);
    const long double angles[] = {pi / 16.0L, 3.0L * pi / 16.0L};
    long double a[2], b[2];
    for (int i = 0; i < 2; ++i) {
        const long double sx = std::sin(q * std::cos(angles[i]) / 2.0L);
        const long double sy = std::sin(q * std::sin(angles[i]) / 2.0L);
        a[i] = sx * sx + sy * sy;
        b[i] = sx * sx * sy * sy;
    }

    long double difference = a[0] - a[1];
    if (std::abs(q) < 0.5L) {
        // The leading q² terms cancel; sum the remaining series directly.
        difference = 0.0L;
        long double term = -q2 * q2 / 48.0L;
        for (int m = 2; m <= 10; ++m) {
            long double directionalDifference = 0.0L;
            for (int i = 0; i < 2; ++i) {
                const long double c = std::cos(angles[i]);
                const long double s = std::sin(angles[i]);
                const long double value = std::pow(c, 2 * m) + std::pow(s, 2 * m);
                directionalDifference += i == 0 ? value : -value;
            }
            difference += term * directionalDifference;
            term *= -q2 / ((2 * m + 1) * (2 * m + 2));
        }
    }

    const long double denominator = a[1] * b[0] - a[0] * b[1];
    const long double scale = std::abs(a[1] * b[0]) + std::abs(a[0] * b[1]);
    if (a[0] == 0.0L ||
        std::abs(denominator) <= 64.0L * std::numeric_limits<long double>::epsilon() * scale) {
        throw std::runtime_error("Coeficientes P2 indeterminados para este valor de k*h");
    }

    const long double diagonal = q2 * difference / (16.0L * denominator);
    const long double axial = (q2 / 4.0L + 4.0L * b[0] * diagonal) / a[0] -
                              2.0L * diagonal;
    const long double center = q2 - 4.0L * axial - 4.0L * diagonal;
    if (!std::isfinite(center * invH2) || !std::isfinite(axial * invH2) ||
        !std::isfinite(diagonal * invH2)) {
        throw std::runtime_error("Coeficientes P2 nao finitos");
    }
    return {static_cast<double>(center * invH2), static_cast<double>(axial * invH2),
            static_cast<double>(diagonal * invH2)};
}

StencilCoefficients stencilCoefficients(double h, double waveNumber, bool compactNinePoint) {
    if (compactNinePoint) {
        return completeNinePointCoefficients(h, waveNumber);
    }
    const double invH2 = 1.0 / (h * h);
    return {-4.0 * invH2 + waveNumber * waveNumber, invH2, 0.0};
}

void addInteriorStencil(SparseMatrix& matrix, std::vector<double>& rhs, int row,
                        int i, int j, int n,
                        const std::vector<double>& boundaryValues,
                        bool compactNinePoint, const StencilCoefficients& coefficients) {
    matrix.add(row, node(i, j, n), coefficients.center);
    matrix.add(row, node(i - 1, j, n), coefficients.axial);
    matrix.add(row, node(i + 1, j, n), coefficients.axial);
    matrix.add(row, node(i, j - 1, n), coefficients.axial);
    matrix.add(row, node(i, j + 1, n), coefficients.axial);
    if (compactNinePoint) {
        matrix.add(row, node(i - 1, j - 1, n), coefficients.diagonal);
        matrix.add(row, node(i + 1, j - 1, n), coefficients.diagonal);
        matrix.add(row, node(i - 1, j + 1, n), coefficients.diagonal);
        matrix.add(row, node(i + 1, j + 1, n), coefficients.diagonal);
    }

    // Termos conhecidos dos pontos de contorno são transferidos para o RHS.
    std::vector<Entry> interiorEntries;
    for (const Entry& entry : matrix.rows[row]) {
        const int ni = entry.column % n;
        const int nj = entry.column / n;
        if ((ni == 0 || ni == n - 1 || nj == 0 || nj == n - 1) &&
            entry.column != row) {
            rhs[row] -= entry.value * boundaryValues[entry.column];
        } else {
            interiorEntries.push_back(entry);
        }
    }
    // Os graus de liberdade da fronteira já são conhecidos e não devem
    // continuar como incógnitas no sistema reduzido do interior.
    matrix.rows[row] = std::move(interiorEntries);
}

SparseMatrix assembleMatrix(int n, double waveNumber, bool compactNinePoint,
                            std::vector<double>& rhs) {
    const double h = 1.0 / static_cast<double>(n - 1);
    const int numberOfNodes = n * n;
    SparseMatrix matrix(numberOfNodes);
    rhs.assign(numberOfNodes, 0.0);
    std::vector<double> boundaryValues(numberOfNodes, 0.0);
    const StencilCoefficients coefficients = stencilCoefficients(h, waveNumber, compactNinePoint);

    for (int j = 0; j < n; ++j) {
        for (int i = 0; i < n; ++i) {
            boundaryValues[node(i, j, n)] =
                exactSolution(i * h, j * h, waveNumber);
        }
    }

    for (int j = 0; j < n; ++j) {
        for (int i = 0; i < n; ++i) {
            const int row = node(i, j, n);
            const bool boundary = i == 0 || i == n - 1 || j == 0 || j == n - 1;
            if (boundary) {
                addBoundaryRow(matrix, rhs, row, i * h, j * h, waveNumber);
            } else {
                addInteriorStencil(matrix, rhs, row, i, j, n,
                                   boundaryValues, compactNinePoint, coefficients);
            }
        }
    }
    return matrix;
}

double dot(const std::vector<double>& a, const std::vector<double>& b) {
    double result = 0.0;
    for (std::size_t i = 0; i < a.size(); ++i) {
        result += a[i] * b[i];
    }
    return result;
}

double norm(const std::vector<double>& values) {
    return std::sqrt(dot(values, values));
}

double trueRelativeResidual(const SparseMatrix& matrix, const std::vector<double>& rhs,
                            const std::vector<double>& values) {
    std::vector<double> residual = matrix.multiply(values);
    for (std::size_t i = 0; i < residual.size(); ++i) {
        residual[i] = rhs[i] - residual[i];
    }
    const double rhsNorm = norm(rhs);
    return rhsNorm == 0.0 ? norm(residual) : norm(residual) / rhsNorm;
}

SolveResult solveBiCGSTAB(const SparseMatrix& matrix, const std::vector<double>& rhs,
                          int maximumIterations, double tolerance) {
    const std::vector<double> diagonal = matrix.diagonal();
    const int n = matrix.size;
    std::vector<double> x(n, 0.0);
    std::vector<double> r = rhs;
    const std::vector<double> rHat = r;
    std::vector<double> p(n, 0.0), v(n, 0.0);
    double rhoPrevious = 1.0;
    double alpha = 1.0;
    double omega = 1.0;
    const double rhsNorm = norm(rhs);
    if (rhsNorm == 0.0) {
        return {x, 0, 0.0, "BiCGSTAB"};
    }

    for (int iteration = 1; iteration <= maximumIterations; ++iteration) {
        const double rho = dot(rHat, r);
        if (!std::isfinite(rho) || std::abs(rho) < 1e-30) {
            throw SolverBreakdown("breakdown em rho", iteration - 1);
        }
        const double beta = (rho / rhoPrevious) * (alpha / omega);
        for (int i = 0; i < n; ++i) {
            p[i] = r[i] + beta * (p[i] - omega * v[i]);
        }

        std::vector<double> preconditionedP(n);
        for (int i = 0; i < n; ++i) {
            preconditionedP[i] = p[i] / diagonal[i];
        }
        v = matrix.multiply(preconditionedP);
        const double denominator = dot(rHat, v);
        if (!std::isfinite(denominator) || std::abs(denominator) < 1e-30) {
            throw SolverBreakdown("breakdown no denominador", iteration - 1);
        }
        alpha = rho / denominator;

        std::vector<double> s(n);
        for (int i = 0; i < n; ++i) {
            s[i] = r[i] - alpha * v[i];
        }
        if (norm(s) / rhsNorm < tolerance) {
            for (int i = 0; i < n; ++i) {
                x[i] += alpha * preconditionedP[i];
            }
            const double residual = trueRelativeResidual(matrix, rhs, x);
            if (std::isfinite(residual) && residual <= tolerance) {
                return {x, iteration, residual, "BiCGSTAB"};
            }
            throw SolverBreakdown("residuo real acima da tolerancia", iteration);
        }

        std::vector<double> preconditionedS(n);
        for (int i = 0; i < n; ++i) {
            preconditionedS[i] = s[i] / diagonal[i];
        }
        const std::vector<double> t = matrix.multiply(preconditionedS);
        const double tt = dot(t, t);
        if (!std::isfinite(tt) || tt < 1e-30) {
            throw SolverBreakdown("breakdown em t", iteration - 1);
        }
        omega = dot(t, s) / tt;
        for (int i = 0; i < n; ++i) {
            x[i] += alpha * preconditionedP[i] + omega * preconditionedS[i];
            r[i] = s[i] - omega * t[i];
        }

        const double relativeResidual = norm(r) / rhsNorm;
        if (relativeResidual < tolerance) {
            const double residual = trueRelativeResidual(matrix, rhs, x);
            if (std::isfinite(residual) && residual <= tolerance) {
                return {x, iteration, residual, "BiCGSTAB"};
            }
            throw SolverBreakdown("residuo real acima da tolerancia", iteration);
        }
        if (!std::isfinite(omega) || std::abs(omega) < 1e-30) {
            throw SolverBreakdown("breakdown em omega", iteration);
        }
        rhoPrevious = rho;
    }
    throw std::runtime_error("BiCGSTAB nao convergiu dentro de --max-it");
}

SolveResult solveSineTransform(const SparseMatrix& matrix, const std::vector<double>& rhs,
                               int n, const StencilCoefficients& coefficients,
                               int iterations, double tolerance) {
    const int m = n - 2;
    const double normalization = std::sqrt(2.0 / (n - 1));
    std::vector<double> basis(m * m);
    for (int i = 0; i < m; ++i) {
        for (int p = 0; p < m; ++p) {
            basis[i * m + p] =
                normalization * std::sin(PI * (i + 1) * (p + 1) / (n - 1));
        }
    }

    std::vector<double> temp(m * m, 0.0), modes(m * m, 0.0);
    for (int j = 0; j < m; ++j) {
        for (int p = 0; p < m; ++p) {
            for (int i = 0; i < m; ++i) {
                temp[j * m + p] += basis[i * m + p] * rhs[node(i + 1, j + 1, n)];
            }
        }
    }
    const double eigenvalueScale = std::abs(coefficients.center) +
                                   4.0 * std::abs(coefficients.axial) +
                                   4.0 * std::abs(coefficients.diagonal);
    for (int q = 0; q < m; ++q) {
        const double cy = std::cos(PI * (q + 1) / (n - 1));
        for (int p = 0; p < m; ++p) {
            const double cx = std::cos(PI * (p + 1) / (n - 1));
            const double eigenvalue = coefficients.center +
                2.0 * coefficients.axial * (cx + cy) +
                4.0 * coefficients.diagonal * cx * cy;
            if (!std::isfinite(eigenvalue) ||
                std::abs(eigenvalue) <= 64.0 * std::numeric_limits<double>::epsilon() *
                                        eigenvalueScale) {
                throw std::runtime_error("Fallback por transformada seno: sistema singular ou quase singular");
            }
            for (int j = 0; j < m; ++j) {
                modes[q * m + p] += basis[j * m + q] * temp[j * m + p];
            }
            modes[q * m + p] /= eigenvalue;
        }
    }

    std::fill(temp.begin(), temp.end(), 0.0);
    for (int j = 0; j < m; ++j) {
        for (int p = 0; p < m; ++p) {
            for (int q = 0; q < m; ++q) {
                temp[j * m + p] += basis[j * m + q] * modes[q * m + p];
            }
        }
    }
    std::vector<double> values = rhs;
    for (int j = 0; j < m; ++j) {
        for (int i = 0; i < m; ++i) {
            double value = 0.0;
            for (int p = 0; p < m; ++p) {
                value += basis[i * m + p] * temp[j * m + p];
            }
            values[node(i + 1, j + 1, n)] = value;
        }
    }
    const double residual = trueRelativeResidual(matrix, rhs, values);
    if (!std::isfinite(residual) || residual > tolerance) {
        std::ostringstream message;
        message << "Fallback por transformada seno: residuo relativo " << residual
                << " excede tolerancia " << tolerance;
        throw std::runtime_error(message.str());
    }
    return {values, iterations, residual, "seno"};
}

SolveResult solveSystem(const SparseMatrix& matrix, const std::vector<double>& rhs,
                        int n, double waveNumber, bool compactNinePoint,
                        int maximumIterations, double tolerance) {
    if (maximumIterations < 1 || !std::isfinite(tolerance) || tolerance <= 0.0) {
        throw std::invalid_argument("--max-it e --tol devem ser positivos e finitos");
    }
    try {
        return solveBiCGSTAB(matrix, rhs, maximumIterations, tolerance);
    } catch (const SolverBreakdown& error) {
        std::cerr << "BiCGSTAB: " << error.what()
                  << "; usando fallback por transformada seno.\n";
        const double h = 1.0 / (n - 1);
        return solveSineTransform(matrix, rhs, n,
                                  stencilCoefficients(h, waveNumber, compactNinePoint),
                                  error.iterations, tolerance);
    }
}

template <typename Field>
Norms computeNorms(const Field& errorAt, int n) {
    const double h = 1.0 / static_cast<double>(n - 1);
    double l1 = 0.0;
    double l2Squared = 0.0;
    double h1SemiSquared = 0.0;
    double h2SemiSquared = 0.0;
    double laplacianSquared = 0.0;
    double hInfinity = 0.0;

    for (int j = 0; j < n; ++j) {
        for (int i = 0; i < n; ++i) {
            const double error = errorAt(i, j);
            l1 += std::abs(error);
            l2Squared += error * error;
            hInfinity = std::max(hInfinity, std::abs(error));
            if (i > 0 && i < n - 1 && j > 0 && j < n - 1) {
                const double dx = (errorAt(i + 1, j) - errorAt(i - 1, j)) / (2.0 * h);
                const double dy = (errorAt(i, j + 1) - errorAt(i, j - 1)) / (2.0 * h);
                const double dxx =
                    (errorAt(i - 1, j) - 2.0 * error + errorAt(i + 1, j)) / (h * h);
                const double dyy =
                    (errorAt(i, j - 1) - 2.0 * error + errorAt(i, j + 1)) / (h * h);
                const double dxy =
                    (errorAt(i + 1, j + 1) - errorAt(i + 1, j - 1) -
                     errorAt(i - 1, j + 1) + errorAt(i - 1, j - 1)) / (4.0 * h * h);
                h1SemiSquared += dx * dx + dy * dy;
                h2SemiSquared += dxx * dxx + 2.0 * dxy * dxy + dyy * dyy;
                laplacianSquared += (dxx + dyy) * (dxx + dyy);
            }
        }
    }
    const double cellMeasure = h * h;
    const double l2 = std::sqrt(cellMeasure * l2Squared);
    const double ell2 = std::sqrt(l2Squared);
    const double h1Semi = std::sqrt(cellMeasure * h1SemiSquared);
    const double h2Semi = std::sqrt(cellMeasure * h2SemiSquared);
    const double laplacianNorm = std::sqrt(cellMeasure * laplacianSquared);
    return {l2, ell2, cellMeasure * l1, std::sqrt(l2 * l2 + h1Semi * h1Semi),
            std::sqrt(l2 * l2 + h1Semi * h1Semi + laplacianNorm * laplacianNorm),
            h1Semi, h2Semi, hInfinity};
}

Norms divideNorms(const Norms& a, const Norms& b) {
    return {a.l2 / b.l2, a.ell2 / b.ell2, a.l1 / b.l1,
            a.h1 / b.h1, a.h2Laplacian / b.h2Laplacian,
            a.h1Semi / b.h1Semi, a.h2Semi / b.h2Semi,
            a.hInfinity / b.hInfinity};
}

struct NormResults {
    Norms absolute;
    Norms relative;
};

NormResults calculateNorms(const std::vector<double>& numerical, int n,
                           double waveNumber) {
    const double h = 1.0 / static_cast<double>(n - 1);
    const auto exactAt = [&](int i, int j) {
        return exactSolution(i * h, j * h, waveNumber);
    };
    const auto errorAt = [&](int i, int j) {
        return numerical[node(i, j, n)] - exactAt(i, j);
    };
    const Norms absolute = computeNorms(errorAt, n);
    return {absolute, divideNorms(absolute, computeNorms(exactAt, n))};
}

void writeSolution(const std::string& filename, const std::vector<double>& values,
                   int n, double waveNumber) {
    std::ofstream output(filename);
    if (!output) {
        throw std::runtime_error("Nao foi possivel criar " + filename);
    }
    output << "x,y,numerica,exata,erro\n" << std::setprecision(17);
    const double h = 1.0 / static_cast<double>(n - 1);
    for (int j = 0; j < n; ++j) {
        for (int i = 0; i < n; ++i) {
            const double x = i * h;
            const double y = j * h;
            const double exact = exactSolution(x, y, waveNumber);
            output << x << ',' << y << ',' << values[node(i, j, n)] << ','
                   << exact << ',' << values[node(i, j, n)] - exact << '\n';
        }
    }
}

void writeSlice(const std::string& filename, const std::vector<double>& values,
                int n, double waveNumber) {
    std::ofstream output(filename);
    if (!output) {
        throw std::runtime_error("Nao foi possivel criar " + filename);
    }
    output << "coordenada,secao_x_0.5_numerica,secao_x_0.5_exata,"
              "secao_y_0.5_numerica,secao_y_0.5_exata\n"
           << std::setprecision(17);
    const double h = 1.0 / static_cast<double>(n - 1);
    // 0.5 pode cair entre dois nos; interpola linearmente na direcao fixa.
    const double position = 0.5 / h;
    const int lower = std::clamp(static_cast<int>(std::floor(position)), 0, n - 2);
    const double weight = position - lower;
    for (int index = 0; index < n; ++index) {
        const double coordinate = index * h;
        const double xSectionExact = exactSolution(0.5, coordinate, waveNumber);
        const double ySectionExact = exactSolution(coordinate, 0.5, waveNumber);
        const double xSectionNumeric =
            (1.0 - weight) * values[node(lower, index, n)] +
            weight * values[node(lower + 1, index, n)];
        const double ySectionNumeric =
            (1.0 - weight) * values[node(index, lower, n)] +
            weight * values[node(index, lower + 1, n)];
        output << coordinate << ',' << xSectionNumeric << ','
               << xSectionExact << ',' << ySectionNumeric << ','
               << ySectionExact << '\n';
    }
}

void ensureOutputDirectory(const std::string& directory) {
    std::string command = "if not exist \"" + directory + "\" mkdir \"" + directory + "\"";
    if (std::system(command.c_str()) != 0) {
        throw std::runtime_error("Nao foi possivel criar o diretorio de resultados");
    }
}

} // namespace

int main(int argc, char** argv) {
    try {
        Options options;
        parseArguments(argc, argv, options);
        ensureOutputDirectory(options.outputDirectory);

        const std::string normsFilename = options.outputDirectory + "\\normas.csv";
        std::ofstream norms(normsFilename);
        if (!norms) {
            throw std::runtime_error("Nao foi possivel criar " + normsFilename);
        }
        norms << "metodo,n,k,iteracoes,residuo_relativo,L2,ell2,L1,H1,"
                 "H2_com_laplaciano,H1_semi,H2_semi,Hinf,solucionador,"
                 "L2_rel,ell2_rel,L1_rel,H1_rel,H2_com_laplaciano_rel,"
                 "H1_semi_rel,H2_semi_rel,Hinf_rel\n";
        norms << std::setprecision(17);

        for (const int n : options.grids) {
            if (n < 3) {
                throw std::invalid_argument("Cada malha deve ter pelo menos 3 pontos por lado");
            }
            for (const double waveNumber : options.waveNumbers) {
                const std::string waveNumberText = formatWaveNumber(waveNumber);
                for (const std::string& method :
                     std::vector<std::string>{"p1", "p2"}) {
                    if (options.method != "both" && options.method != method) {
                        continue;
                    }
                    const bool compactNinePoint = method == "p2";
                    std::vector<double> rhs;
                    const SparseMatrix matrix =
                        assembleMatrix(n, waveNumber, compactNinePoint, rhs);
                    const SolveResult solution = solveSystem(
                        matrix, rhs, n, waveNumber, compactNinePoint,
                        options.maximumIterations, options.tolerance);
                    const NormResults normResults =
                        calculateNorms(solution.values, n, waveNumber);
                    const Norms& errors = normResults.absolute;
                    const Norms& rel = normResults.relative;
                    const std::string prefix = options.outputDirectory + "\\" + method +
                                               "_n" + std::to_string(n) + "_k" +
                                               waveNumberText;
                    writeSolution(prefix + "_solucao.csv", solution.values, n, waveNumber);
                    writeSlice(prefix + "_secoes.csv", solution.values, n, waveNumber);
                    norms << method << ',' << n << ',' << waveNumber << ','
                          << solution.iterations << ',' << solution.relativeResidual << ','
                          << errors.l2 << ',' << errors.ell2 << ',' << errors.l1 << ','
                          << errors.h1 << ',' << errors.h2Laplacian << ','
                          << errors.h1Semi << ',' << errors.h2Semi << ','
                          << errors.hInfinity << ',' << solution.solver << ','
                          << rel.l2 << ',' << rel.ell2 << ',' << rel.l1 << ','
                          << rel.h1 << ',' << rel.h2Laplacian << ','
                          << rel.h1Semi << ',' << rel.h2Semi << ','
                          << rel.hInfinity << '\n';
                    std::cout << method << " n=" << n << " k=" << waveNumberText
                              << " iteracoes=" << solution.iterations
                              << " solucionador=" << solution.solver
                              << " Hinf=" << errors.hInfinity << '\n';
                }
            }
        }
        std::cout << "Resultados gravados em: " << options.outputDirectory << '\n';
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "Erro: " << error.what() << '\n';
        return 1;
    }
}
