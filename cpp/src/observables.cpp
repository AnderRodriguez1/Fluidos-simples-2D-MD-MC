#include "observables.h"
#include <vector>
#include <cmath>

Observables::Observables(System& system, double target_delta_x) :
    system(system),
    L(system.get_length()),
    num_mc_steps(0) {
        M = std::round(L / target_delta_x); // Calcular el número de celdas a partir de L y delta_x
        delta_x = L / M; // Recalcular delta_x para que encaje exactamente en L
        b_vector.assign(M, 0.0); // Inicializar el vector b con M ceros
    }

void Observables::accumulate(const std::vector<double>& x_vector) {
    for (int i = 1; i <= system.get_num_particles(); i++) { // Iterar sobre las partículas, excluyendo las paredes
        double x = x_vector[i];
        int cell_index = int(x / delta_x) + 1;
        if (cell_index >= 1 && cell_index <= M) {
            b_vector[cell_index - 1] += 1.0; // Incrementar el contador de la celda correspondiente
        }
    }
    num_mc_steps++;
}

std::vector<double> Observables::get_density() {
    std::vector<double> density(M, 0.0);
    for (int i = 0; i < M; i++){
        density[i] = b_vector[i] / (num_mc_steps * delta_x); // Normalizar por el total de partículas y el ancho de la celda
    }
    return density;
}