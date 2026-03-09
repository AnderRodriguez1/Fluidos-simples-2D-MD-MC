#pragma once
#include "system_1D.h"
#include <vector>

class Observables {
    private:
    System& system; // Referencia al sistema para acceder a sus datos

    double delta_x; // Anchura de la discretización del sistema
    double L; // Longitud del sistema, se obtiene del sistema
    int M; // Número de celdas en la discretización, se calcula a partir de L y delta_x
    std::vector<double> b_vector; // Vector b para el calculo de la densidad
    int num_mc_steps; // Contador de pasos de Monte Carlo para normalizar el vector b

    public:
    Observables(System& system, double delta_x);
    double get_delta_x() const { return delta_x; }
    int get_M() const { return M; }
    std::vector<double> get_b_vector() const { return b_vector; }

    void accumulate(const std::vector<double>& x_vector); // Va acumulando el vector b
    std::vector<double> get_density(); // Devuelve la densidad

};