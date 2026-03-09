#include "observables.h"
#include <vector>

Observables::Observables(System& system, double delta_x) :
    system(system),
    delta_x(delta_x),
    L(system.get_length()),
    M(ceil(L / delta_x)),
    b_vector(),
    num_mc_steps(0) {
        b_vector.assign(M, 0.0); // Inicializar el vector b con M ceros
    }

void Observables::accumulate(const std::vector<double>& x_vector) {
    for (const auto &x : x_vector) {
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