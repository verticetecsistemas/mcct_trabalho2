#define main helmholtz_main
#include "main.cpp"
#undef main

int main() {
    const double adjacent = std::nextafter(1.0, 2.0);
    if (formatWaveNumber(1.0) != "1" || formatWaveNumber(1.1) == formatWaveNumber(1.9) ||
        formatWaveNumber(1.0) == formatWaveNumber(adjacent)) {
        return 1;
    }
    for (double value : {1.0, 1.1, 1.9, adjacent, -1.5, 1e-10}) {
        if (std::stod(formatWaveNumber(value)) != value) {
            return 2;
        }
    }
    try {
        formatWaveNumber(std::numeric_limits<double>::infinity());
        return 3;
    } catch (const std::invalid_argument&) {
    }
    return 0;
}
