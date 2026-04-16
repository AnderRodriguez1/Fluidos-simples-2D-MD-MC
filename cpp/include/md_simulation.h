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
    double r_cut; // Radio de corte para calcular las fuerzas entre partículas, se usa el mismo que el del sistema

    std::vector<std::pair<int, int>> neighbor_list; // Lista de vecinos para cada partícula, se actualiza cada cierto número de pasos para optimizar el cálculo de fuerzas
    std::vector<double> x_ref, y_ref; // Posiciones de referencia para actualizar la lista de vecinos, se actualizan cada vez que se actualiza la lista de vecinos

    double r_skin; // Radio de la piel para la lista de vecinos, se puede ajustar para optimizar el rendimiento, se suma a r_cut para definir el umbral de actualización de la lista de vecinos (r_cut + r_skin, r_skin = 0.3 deberia ser un buen valor)

    void build_neighbor_list(); // Función para construir la lista de vecinos, se llama cada vez que se actualizan las posiciones de referencia

    bool needs_rebuild(); // Función para determinar si es necesario reconstruir la lista de vecinos, se llama antes de cada paso de MD para decidir si se debe actualizar la lista de vecinos

    std::vector<double> old_ax; // Aceleraciones antiguas para no tener que calcularlas de nuevo
    std::vector<double> old_ay;

    int ncells_side; // Numero de celdas por lado, para las celdas de las listas de vecinos
    double cell_size; // Tamaño de las celdas
    std::vector<std::vector<int>> cells; // Lista de celdas, cada celda contiene un vector con los indices de las partículas que están en esa celda

    void rebuild_cells(); // Funcion para reconstruir las celdas de la lista de vecinos

    bool use_pbc; // Indica si se usan condiciones de frontera periódicas, se obtiene del sistema

    bool use_lj; // Indica si se usa el potencial de Lennard-Jones, se obtiene del sistema

    public:
    MDSimulation(System& system, double dt, double tau, double r_skin = 0.3); // Constructor, se le pasa el sistema y el paso de tiempo

    void md_step(); // Realiza un paso de dinámica molecular, actualizando las posiciones y velocidades de las partículas según las aceleraciones calculadas

    void run(int steps, Observables* obs = nullptr); // Corre la simulación por un número dado de pasos, y si se le pasa un puntero a Observables, se acumulan las observables después de cada paso

    double get_dt() const { return dt; } // Getter para el paso de tiempo
    double get_tau() const { return tau; } // Getter para el tiempo de relajación del termostato
    double get_r_skin() const { return r_skin; } // Getter para el radio de la piel de la lista de vecinos

};