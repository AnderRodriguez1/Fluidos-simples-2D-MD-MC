// Implementación de la clase Observables

#include "observables.h"
#include <vector>
#include <cmath>
#include <algorithm>
// Constructor de Observables
Observables::Observables(System& system, double target_delta_x, double target_delta_r) :
    system(system),
    delta_r(target_delta_r),
    L(system.get_side_length()),
    num_mc_steps(0),
    potential_energy_sum(0.0),
    kinetic_energy_sum(0.0),
    total_energy_sum(0.0),
    total_energy_sq_sum(0.0),
    potential_energy_sq_sum(0.0),
    num_energy_samples(0) {
        M_x = std::round(L / target_delta_x); // Calcular el número de celdas a partir de L y delta_x
        delta_x = L / M_x; // Recalcular delta_x para que encaje exactamente en L
        M_y = M_x; // Para un sistema cuadrado, el número de celdas en y es igual al de x
        b_vector.assign(M_x * M_y, 0.0); // Inicializar el vector b con M ceros
        M_g = std::max(1, static_cast<int>(0.5 * L / delta_r)); // Calcular los bins de g(r) hasta L/2
        g_vector.assign(M_g, 0.0); // Inicializar el vector g con M_g ceros

        use_pbc = system.get_use_pbc(); // Obtener la información de si se usan condiciones de frontera periódicas desde el sistema
    }
// Acumula el vector b y el vector g(r) a partir de las posiciones x_vector de las partículas en un paso Monte Carlo. 
// Se llama después de cada paso Monte Carlo para ir acumulando las observables.

void Observables::accumulate(const std::vector<double>& x_vector, const std::vector<double>& y_vector) {
    // Acumular b
    const int N = system.get_num_particles();
    for (int i = 0; i < N; i++) {
        double x = x_vector[i];
        double y = y_vector[i];
        int cell_index_x = static_cast<int>(x / delta_x);
        int cell_index_y = static_cast<int>(y / delta_x);
        if (cell_index_x >= 0 && cell_index_x < M_x && cell_index_y >= 0 && cell_index_y < M_y) {
            int cell_index = cell_index_y * M_x + cell_index_x; // Convertir coordenadas 2D a índice 1D
            b_vector[cell_index] += 1.0; // Incrementar el contador de la celda correspondiente
        }
    }

    // Acumular histograma de distancias para todos los pares unicos de particulas.
    double dx, dy;
    for (int i = 1; i <= N; ++i) {
        for (int j = i + 1; j <= N; ++j) {
            dx = x_vector[i - 1] - x_vector[j - 1];
            dy = y_vector[i - 1] - y_vector[j - 1];

            if (use_pbc){
                dx -= L * std::round(dx / L); // Corregir la distancia en x para condiciones de frontera periódicas
                dy -= L * std::round(dy / L); // Corregir la distancia en y para condiciones de frontera periódicas
            }

            const double r = std::sqrt(dx * dx + dy * dy);
            const int bin = static_cast<int>(r / delta_r);
            if (bin >= 0 && bin < M_g) {
                g_vector[bin] += 1.0; // Cada par unico se cuenta una sola vez.
            }
        }
    }

    const double potential_energy = system.total_potential_energy();
    const double kinetic_energy = system.total_kinetic_energy();
    const double total_energy = potential_energy + kinetic_energy;

    potential_energy_sum += potential_energy;
    potential_energy_sq_sum += potential_energy * potential_energy;
    kinetic_energy_sum += kinetic_energy;
    total_energy_sum += total_energy;
    total_energy_sq_sum += total_energy * total_energy;
    num_energy_samples++;

    num_mc_steps++;
}
// Devuelve la densidad a partir del vector b acumulado, normalizando por el número de pasos Monte Carlo y el ancho de la celda
std::vector<double> Observables::get_density() {
    std::vector<double> density(M_x * M_y, 0.0);
    for (int i = 0; i < M_x * M_y; i++){
        if (num_mc_steps == 0) {
            density[i] = 0.0;
        } else {
            density[i] = b_vector[i] / (num_mc_steps * delta_x * delta_x); // Normalizar por el total de partículas y el ancho de la celda
        }
    }
    return density;
}
// Calcula g(r) a partir del histograma acumulado, normalizando por el número de pasos Monte Carlo y el número de pares ideales en cada bin
std::vector<double> Observables::get_g_r() {
    std::vector<double> g_normalized(M_g, 0.0);
    if (num_mc_steps == 0) {
        return g_normalized;
    }

    const double N = static_cast<double>(system.get_num_particles());
    const double pi = std::acos(-1.0);
    double geometric_factor;
    for (int k = 0; k < M_g; ++k) {
        const double r_k = (static_cast<double>(k) + 0.5) * delta_r;
        const double shell_area = 2.0 * pi * r_k * delta_r;
        // Factor de correccion geometrica para cajas finitas 
        if (use_pbc){
            geometric_factor = 1.0; // Para condiciones de frontera periódicas, no se necesita corrección geométrica
        }else{
            geometric_factor = 1.0 - (4.0 * r_k) / (pi * L) + (r_k * r_k) / (pi * L * L);
        }
        const double ideal_pairs = 0.5 * (N * (N - 1.0) / (L * L)) * shell_area * geometric_factor;
        if (ideal_pairs > 0.0) {
            g_normalized[k] = (g_vector[k] / static_cast<double>(num_mc_steps)) / ideal_pairs;
        }
    }

    return g_normalized;
}

std::vector<double> Observables::get_x_values() {
    std::vector<double> x_values(M_x, 0.0);
    for (int i = 0; i < M_x; i++) {
        x_values[i] = (static_cast<double>(i) + 0.5) * delta_x;
    }
    return x_values;
}

std::vector<double> Observables::get_y_values() {
    std::vector<double> y_values(M_y, 0.0);
    for (int i = 0; i < M_y; i++) {
        y_values[i] = (static_cast<double>(i) + 0.5) * delta_x;
    }
    return y_values;
}

std::vector<double> Observables::get_r_values() {
    std::vector<double> r_values(M_g, 0.0);
    for (int i = 0; i < M_g; i++) {
        r_values[i] = (static_cast<double>(i) + 0.5) * delta_r;
    }
    return r_values;
}

double Observables::get_mean_potential_energy() {
    if (num_energy_samples == 0) return 0.0;
    return potential_energy_sum / static_cast<double>(num_energy_samples);
}

double Observables::get_potential_energy_dispersion(){
    if (num_energy_samples == 0) return 0.0;
    const double mean_potential_energy = get_mean_potential_energy();
    const double mean_potential_energy_sq = potential_energy_sq_sum / static_cast<double>(num_energy_samples);
    return std::sqrt(std::max(0.0, mean_potential_energy_sq - mean_potential_energy * mean_potential_energy));
}

double Observables::get_mean_kinetic_energy() {
    if (num_energy_samples == 0) return 0.0;
    return kinetic_energy_sum / static_cast<double>(num_energy_samples);
}

double Observables::get_mean_total_energy() {
    if (num_energy_samples == 0) return 0.0;
    return total_energy_sum / static_cast<double>(num_energy_samples);
}

double Observables::get_energy_dispersion() {
    if (num_energy_samples == 0) return 0.0;
    const double mean_energy = get_mean_total_energy();
    const double mean_energy_sq = total_energy_sq_sum / static_cast<double>(num_energy_samples);
    return std::sqrt(std::max(0.0, mean_energy_sq - mean_energy * mean_energy));
}