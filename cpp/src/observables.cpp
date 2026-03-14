#include "observables.h"
#include <vector>
#include <cmath>

Observables::Observables(System& system, double target_delta_x, double target_delta_r) :
    system(system),
    delta_r(target_delta_r),
    L(system.get_length()),
    num_mc_steps(0) {
        M = std::round(L / target_delta_x); // Calcular el número de celdas a partir de L y delta_x
        delta_x = L / M; // Recalcular delta_x para que encaje exactamente en L
        b_vector.assign(M, 0.0); // Inicializar el vector b con M ceros
        M_g = static_cast<int>(L / delta_r);
        g_vector.assign(M_g, 0.0);
    }

void Observables::accumulate(const std::vector<double>& x_vector) {
    for (int i = 1; i <= system.get_num_particles(); i++) { // Iterar sobre las partículas, excluyendo las paredes
        double x = x_vector[i];
        int cell_index = int(x / delta_x) + 1;
        if (cell_index >= 1 && cell_index <= M) {
            b_vector[cell_index - 1] += 1.0; // Incrementar el contador de la celda correspondiente
        }
    }

    // Acumular histograma de distancias para todos los pares unicos de particulas.
    const int N = system.get_num_particles();
    for (int i = 1; i <= N; ++i) {
        for (int j = i + 1; j <= N; ++j) {
            const double r = std::abs(x_vector[i] - x_vector[j]);
            const int bin = static_cast<int>(r / delta_r);
            if (bin >= 0 && bin < M_g) {
                g_vector[bin] += 1.0; // Cada par unico se cuenta una sola vez.
            }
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

std::vector<double> Observables::get_g_r() {
    std::vector<double> g_normalized(M_g, 0.0);
    if (num_mc_steps == 0) {
        return g_normalized;
    }

    const double N = static_cast<double>(system.get_num_particles());
    for (int k = 0; k < M_g; ++k) {
        const double r_k = (static_cast<double>(k) + 0.5) * delta_r;
        const double ideal_pairs = (N * (N - 1.0) / (L * L)) * (L - r_k) * delta_r;
        if (ideal_pairs > 0.0) {
            g_normalized[k] = (g_vector[k] / static_cast<double>(num_mc_steps)) / ideal_pairs;
        }
    }

    return g_normalized;
}