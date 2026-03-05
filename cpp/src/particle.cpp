#include "particle.h"
#include <vector>
#include <cmath>
#include <numeric>
#include <stdexcept>

Particle::Particle(double mass) : x(0), y(0), vx(0), vy(0), mass(mass) {}

std::string Particle::repr() const {
    return "Particle(pos=(" + std::to_string(x) + ", " +
           std::to_string(y) + "), mass=" + std::to_string(mass) + ")";
};

double Particle::kinetic_energy() const {
    return 0.5 * mass * (vx * vx + vy * vy);
}

double dot_product(const std::vector<double>& a, const std::vector<double>& b){
    if (a.size() != b.size()) {
        throw std::runtime_error("Los vectores deben tener la misma longitud");
    }
    return std::inner_product(a.begin(), a.end(), b.begin(), 0.0);
}

// Distancia entre dos particulas en 2D (con condiciones duras de contorno)
double distance_pbc(const std::vector<double>& r1,
                    const std::vector<double>& r2) {
    double dist_sq = 0.0;
    for (int i = 0; i < 2; ++i) {
        double dr = r1[i] - r2[i];
        dist_sq += dr * dr;
    }
    return std::sqrt(dist_sq);
};

double total_kinetic_energy(const std::vector<Particle>& particles){
    double total = 0.0;
    for (const auto& p : particles) {
        total += p.kinetic_energy();
    }
    return total;
};
