#pragma once
#include <vector>
#include <string>

struct Particle{
    double x, y; // Posicion
    double vx, vy; // Velocidad
    double mass;

    Particle(double mass = 1.0);
    double kinetic_energy() const;
    std::string repr() const;
};

double total_kinetic_energy(const std::vector<Particle>& particles);
double distance_pbc(const std::vector<double>& r1, const std::vector<double>& r2);
double dot_product(const std::vector<double>& a, const std::vector<double>& b);