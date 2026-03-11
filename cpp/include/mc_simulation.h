#pragma once
#include "system_1D.h"
#include "observables.h"
#include <random>

class MCSimulation {
    private:
    System& system; // Sistema, se referencia, no se copia
    double eta; // Amplitud del ruido
    int accepted_moves; // Contador de movimientos aceptados
    int total_moves; // Contador de movimientos totales
    std::mt19937 rng; // Generador de números aleatorios
    std::normal_distribution<double> gauss; // Distribución normal para el ruido
    std::uniform_int_distribution<int> particle_dist; // Distribución uniforme para elegir partícula

    public:
    MCSimulation(System& system, double eta, unsigned int seed=std::random_device{}());
    void mc_step(); // Realiza un paso de Monte Carlo, hace N intentos de movimiento
    void run(int steps, Observables* obs = nullptr); // Corre la simulación por un número dado de pasos

    void adjust_eta(double target_acceptance_rate=0.5);

    double get_eta() const { return eta; }
    double get_acceptance_rate() const;
    double get_total_moves() const { return total_moves; } // Por ahora es un poco absurdo, porque siempre va a ser N, pero 
                                                           // lo dejo por si acaso


};