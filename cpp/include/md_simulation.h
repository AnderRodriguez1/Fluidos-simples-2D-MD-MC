#pragma once

#include "system_2D.h"
#include "observables.h"
#include <vector>

class MDSimulation{
    private:
    System& system; // Sistema, se referencia, no se copia

    double dt; // Paso de tiempo
    double tau; // Tiempo de relajación para el termostato de Berendsen

    std::vector<double> ax; // Aceleraciones en x de las partículas
    std::vector<double> ay; // Aceleraciones en y de las partículas

    void compute_accelerations(); // Función para calcular las aceleraciones sobre las partículas

    public:
    MDSimulation(System& system, double dt, double tau); // Constructor, se le pasa el sistema y el paso de tiempo

    void md_step(); // Realiza un paso de dinámica molecular, actualizando las posiciones y velocidades de las partículas según las aceleraciones calculadas

    void run(int steps, Observables* obs = nullptr); // Corre la simulación por un número dado de pasos, y si se le pasa un puntero a Observables, se acumulan las observables después de cada paso

    double get_dt() const { return dt; } // Getter para el paso de tiempo
    double get_tau() const { return tau; } // Getter para el tiempo de relajación del termostato

};