// MCSimulation, clase encargada de realizar la simulación de Monte Carlo. Mueve las partículas aleatoriamente y decide si acepta
// o no según si se solapan o no. También se encarga de ajustar la amplitud del ruido para que la tasa de aceptación sea 
// aproximadamente del 50%.

#pragma once
#include "system_2D.h"
#include "observables.h"
#include <random>

class MCSimulation {
    // Las variables en sí se definen como private, pero se pueden acceder a ellas con los getters, y en caso de que fuera
    // necesario se podrian definir setters para cambiar sus valores. Esto es para asegurarse de que no se modifican por 
    // error los valores. Los getters, si son muy simples, se pueden definir dentro del propio header, como es el caso de
    // get_eta() o get_total_moves(), pero los que requieren cálculos, como get_acceptance_rate(), se definen en el cpp.
    private:
    System& system; // Sistema, se referencia, no se copia
    double eta; // Amplitud del ruido
    double side_length; // Longitud del lado del sistema, se obtiene del sistema
    int accepted_moves; // Contador de movimientos aceptados
    int total_moves; // Contador de movimientos totales
    std::mt19937 rng; // Generador de números aleatorios
    std::normal_distribution<double> gauss; // Distribución normal para el ruido
    std::uniform_real_distribution<double> uniform_dist; // Distribución uniforme para la aceptación de movimientos
    std::uniform_int_distribution<int> particle_dist; // Distribución uniforme para elegir partícula

    // Funcion para calcular la diferencia de energia
    double compute_energy_difference(int particle_index, double new_x, double new_y) const;

    bool use_pbc; // Indica si usar condiciones de frontera periódicas, se obtiene del sistema

    int ncells_side; // Numero de celdas por lado, para las celdas de las listas de vecinos
    double cell_size; // Tamaño de las celdas
    std::vector<std::vector<int>> cells; // Lista de celdas, cada celda contiene un vector con los indices de las partículas que están en esa celda

    double r_cut; // Radio de corte para la lista de vecinos, se obtiene del sistema

    void build_cells(); // Construye las celdas

    public:
    // Constructor, se le pasa el sistema, la amplitud del ruido, y una semilla para el generador de números aleatorios (opcional, por defecto se genera una semilla aleatoria con std::random_device())
    MCSimulation(System& system, double eta, unsigned int seed=std::random_device{}()); 
    void mc_step(); // Realiza un paso de Monte Carlo, hace N intentos de movimiento
    void run(int steps, Observables* obs = nullptr); // Corre la simulación por un número dado de pasos

    void adjust_eta(double target_acceptance_rate=0.5); // Cambia el valor de eta

    double get_eta() const { return eta; } // Getter para eta
    double get_acceptance_rate() const; // Devuelve la tasa de aceptación
    int get_total_moves() const { return total_moves; } // Getter para el número total de movimientos

};