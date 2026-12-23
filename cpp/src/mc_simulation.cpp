// Implementación de la clase MCSimulation

#include "mc_simulation.h"
#include <algorithm>
#include <cmath>

// Funcion auxiliar para envolver las posiciones con condiciones de frontera periódicas

namespace {
double pbc_wrap(double coord, double side_length) {

    coord -= side_length * std::floor(coord / side_length); // Envolver la coordenada dentro de la caja usando el módulo

    if (coord >= side_length) {
        coord -= side_length; // Ajustar la coordenada si es igual o mayor que el lado del sistema
    } else if (coord < 0) {
        coord += side_length; // Ajustar la coordenada si es negativa
    }
    return coord;
}
} // namespace

// Constructor de MCSimulation
MCSimulation::MCSimulation(System &system, double eta, unsigned int seed) : system(system),
                                                                            eta(eta),
                                                                            rng(seed),
                                                                            gauss(0.0, 1.0),                                  // Distribucion normal que luego se multiplicara por eta
                                                                            uniform_dist(0.0, 1.0),                           // Distribucion uniforme para la aceptacion de movimientos
                                                                            particle_dist(0, system.get_num_particles() - 1), // Distribucion uniforme para elegir particula, excluyendo las paredes
                                                                            accepted_moves(0),
                                                                            total_moves(0) {
    use_pbc = system.get_use_pbc(); // Obtener si se usan condiciones de frontera periódicas del sistema
    side_length = system.get_side_length();
    r_cut = system.get_r_cut(); // Obtener el radio de corte para la lista de vecinos del sistema
    ncells_side = static_cast<int>(std::floor(side_length / r_cut));

    if (ncells_side < 1) {
        ncells_side = 1; // Asegurarse de que haya al menos una celda por lado
    }

    cell_size = side_length / ncells_side; // Calcular el tamaño de las celdas para la lista de vecinos

    cells.resize(ncells_side * ncells_side); // Redimensionar la lista de celdas para contener todas las celdas del sistema

    build_cells(); // Construir las celdas para la lista de vecinos
}

// Paso MC, se escogen N particulas al azar, se les propone un movimiento aleatorio, y se acepta o rechaza segun si se solapan o
// no con las particulas vecinas
void MCSimulation::mc_step() {
    int total_tries = system.get_num_particles(); // Se intentan N movimientos por paso Monte Carlo
    accepted_moves = 0;
    total_moves = total_tries;
    const double side_length = system.get_side_length(); // Para evitar llamadas repetidas a system.get_side_length() dentro del bucle

    const auto &x = system.get_x(); // Para evitar llamadas repetidas a system.get_x() dentro del bucle
    const auto &y = system.get_y(); // Para evitar llamadas repetidas a system.get_y() dentro del bucle
    double new_x, new_y;            // Variables para las nuevas posiciones propuestas
    double old_x, old_y;            // Variables para las posiciones antiguas, necesarias para actualizar las celdas de la lista de vecinos
    double dx, dy;                  // Variables para las diferencias de posición
    int particle_index;             // Variable para el índice de la partícula seleccionada al azar

    double energy_exponential;          // Variable para la aceptacion en funcion de la temperatura
    double u;                           // Variable para la aceptacion en funcion de la temperatura
    double energy_diff;                 // Variable para la diferencia de energia entre la configuracion actual y la propuesta
    int cx_old, cy_old, cx_new, cy_new; // Variables para las coordenadas de las celdas antiguas y nuevas, necesarias para actualizar las celdas de la lista de vecinos
    bool accepted;                      // Variable para indicar si el movimiento fue aceptado o no, necesaria para actualizar las celdas de la lista de vecinos

    int cell_index_old, cell_index_new; // Variables para los índices de las celdas antiguas y nuevas, necesarias para actualizar las celdas de la lista de vecinos

    for (int attempt = 0; attempt < total_tries; attempt++) {

        // Elegir una particula al azar
        particle_index = particle_dist(rng);

        accepted = false; // Inicializar accepted a false, se pondrá a true si se acepta el movimiento

        old_x = x[particle_index];
        old_y = y[particle_index];

        // Proponer un movimiento aleatorio
        dx = eta * gauss(rng); // Movimiento aleatorio con distribucion normal
        dy = eta * gauss(rng); // Movimiento aleatorio con distribucion normal
        new_x = x[particle_index] + dx;
        new_y = y[particle_index] + dy;

        // Verificar el movimiento
        if (use_pbc) {
            new_x = pbc_wrap(new_x, side_length);
            new_y = pbc_wrap(new_y, side_length);
        } else {
            if (new_x < 0 || new_x >= system.get_side_length() || new_y < 0 || new_y >= system.get_side_length()) {
                continue; // Rechazar el movimiento si sale de la caja
            }
        }
        energy_diff = compute_energy_difference(particle_index, new_x, new_y);
        if (energy_diff <= 0) {
            // Aceptar el movimiento si la energía disminuye o se mantiene igual
            system.set_x(particle_index, new_x);
            system.set_y(particle_index, new_y);
            accepted_moves++;
            accepted = true;
        } else {
            u = uniform_dist(rng);                                                  // Número aleatorio entre 0 y 1
            energy_exponential = std::exp(-energy_diff / system.get_temperature()); // Probabilidad de aceptación según la energía y la temperatura
            if (u < energy_exponential) {
                system.set_x(particle_index, new_x);
                system.set_y(particle_index, new_y);
                accepted_moves++;
                accepted = true;
            }
        }

        if (accepted) {
            cx_old = static_cast<int>(old_x / cell_size);
            cy_old = static_cast<int>(old_y / cell_size);
            cx_new = static_cast<int>(new_x / cell_size);
            cy_new = static_cast<int>(new_y / cell_size);

            if (cx_old < 0)
                cx_old = 0;
            if (cx_old >= ncells_side)
                cx_old = ncells_side - 1;
            if (cy_old < 0)
                cy_old = 0;
            if (cy_old >= ncells_side)
                cy_old = ncells_side - 1;
            if (cx_new < 0)
                cx_new = 0;
            if (cx_new >= ncells_side)
                cx_new = ncells_side - 1;
            if (cy_new < 0)
                cy_new = 0;
            if (cy_new >= ncells_side)
                cy_new = ncells_side - 1;

            cell_index_old = cy_old * ncells_side + cx_old;
            cell_index_new = cy_new * ncells_side + cx_new;

            if (cell_index_old != cell_index_new) {
                // Si las celdas no coinciden, mover la partícula de la celda antigua a la nueva en la lista de celdas
                auto &old_cell = cells[cell_index_old];
                auto &new_cell = cells[cell_index_new];

                // Eliminar la partícula de la celda antigua
                old_cell.erase(std::remove(old_cell.begin(), old_cell.end(), particle_index), old_cell.end());
                // Agregar la partícula a la celda nueva
                new_cell.push_back(particle_index);
            }
        }
    }
}
// Se hacen un número dado de pasos Monte Carlo, y si se le pasa un puntero a Observables, se acumulan las observables después de cada paso
// Esto permite usar la misma función para la fase de calentamiento y la fase de medida
void MCSimulation::run(int steps, Observables *obs) {
    for (int i = 0; i < steps; i++) {
        mc_step();
        if (obs) {
            obs->accumulate(system.get_x(), system.get_y()); // Registrar las observables después de cada paso
        }
    }
}
// Devuelve la tasa de aceptación del último paso Monte Carlo
double MCSimulation::get_acceptance_rate() const {
    if (total_moves == 0)
        return 0.0;
    return static_cast<double>(accepted_moves) / total_moves;
}
// Ajusta el valor de eta
void MCSimulation::adjust_eta(double target_acceptance_rate) {
    eta = eta * (get_acceptance_rate() / target_acceptance_rate);
}

double MCSimulation::compute_energy_difference(int particle_index, double new_x, double new_y) const {
    // Implementación de la diferencia de energía al mover una partícula
    const auto &x = system.get_x();
    const auto &y = system.get_y();
    double old_energy = 0.0;
    double new_energy = 0.0;
    double distance_squared;
    double new_distance_squared;
    double old_contribution, new_contribution;
    double r_cut2 = system.get_r_cut() * system.get_r_cut();
    double dx, dy, new_dx, new_dy;
    double side_length = system.get_side_length(); // Para evitar llamadas repetidas a system.get_side_length() dentro del bucle

    int cx_old = static_cast<int>(x[particle_index] / cell_size);
    int cy_old = static_cast<int>(y[particle_index] / cell_size);

    int cx_new = static_cast<int>(new_x / cell_size);
    int cy_new = static_cast<int>(new_y / cell_size);

    if (cx_old < 0)
        cx_old = 0;
    if (cx_old >= ncells_side)
        cx_old = ncells_side - 1;
    if (cy_old < 0)
        cy_old = 0;
    if (cy_old >= ncells_side)
        cy_old = ncells_side - 1;
    if (cx_new < 0)
        cx_new = 0;
    if (cx_new >= ncells_side)
        cx_new = ncells_side - 1;
    if (cy_new < 0)
        cy_new = 0;
    if (cy_new >= ncells_side)
        cy_new = ncells_side - 1;

    int neighbor_cx, neighbor_cy, neighbor_cell;

    // Bucle para old energy
    for (int dy_cell = -1; dy_cell <= 1; dy_cell++) {
        for (int dx_cell = -1; dx_cell <= 1; dx_cell++) {
            neighbor_cx = cx_old + dx_cell;
            neighbor_cy = cy_old + dy_cell;

            if (use_pbc) {
                neighbor_cx = (neighbor_cx + ncells_side) % ncells_side; // Corregir el índice de la celda en x para condiciones de frontera periódicas
                neighbor_cy = (neighbor_cy + ncells_side) % ncells_side; // Corregir el índice de la celda en y para condiciones de frontera periódicas
            } else {
                if (neighbor_cx < 0 || neighbor_cx >= ncells_side || neighbor_cy < 0 || neighbor_cy >= ncells_side) {
                    continue; // Saltar celdas que estén fuera de los límites si no se usan condiciones de frontera periódicas
                }
            }
            neighbor_cell = neighbor_cy * ncells_side + neighbor_cx;
            // Iterar sobre las particulas en la celda vecina
            for (int i : cells[neighbor_cell]) {
                if (i != particle_index) {
                    dx = x[particle_index] - x[i];
                    dy = y[particle_index] - y[i];
                    if (use_pbc) {
                        dx -= side_length * std::round(dx / side_length); // Corregir la distancia en x para condiciones de frontera periódicas
                        dy -= side_length * std::round(dy / side_length); // Corregir la distancia en y para condiciones de frontera periódicas
                    }
                    distance_squared = dx * dx + dy * dy;

                    if (distance_squared < r_cut2) {
                        old_energy += system.pair_potential_energy(distance_squared); // Contribución a la energía antes del movimiento
                    }
                }
            }
        }
    }

    // Bucle para new energy
    for (int dy_cell = -1; dy_cell <= 1; dy_cell++) {
        for (int dx_cell = -1; dx_cell <= 1; dx_cell++) {
            neighbor_cx = cx_new + dx_cell;
            neighbor_cy = cy_new + dy_cell;

            if (use_pbc) {
                neighbor_cx = (neighbor_cx + ncells_side) % ncells_side; // Corregir el índice de la celda en x para condiciones de frontera periódicas
                neighbor_cy = (neighbor_cy + ncells_side) % ncells_side; // Corregir el índice de la celda en y para condiciones de frontera periódicas
            } else {
                if (neighbor_cx < 0 || neighbor_cx >= ncells_side || neighbor_cy < 0 || neighbor_cy >= ncells_side) {
                    continue; // Saltar celdas que estén fuera de los límites si no se usan condiciones de frontera periódicas
                }
            }
            neighbor_cell = neighbor_cy * ncells_side + neighbor_cx;
            // Iterar sobre las particulas en la celda vecina
            for (int i : cells[neighbor_cell]) {
                if (i != particle_index) {
                    new_dx = new_x - x[i];
                    new_dy = new_y - y[i];
                    if (use_pbc) {
                        new_dx -= side_length * std::round(new_dx / side_length); // Corregir la distancia en x para condiciones de frontera periódicas
                        new_dy -= side_length * std::round(new_dy / side_length); // Corregir la distancia en y para condiciones de frontera periódicas
                    }
                    new_distance_squared = new_dx * new_dx + new_dy * new_dy;

                    if (new_distance_squared < r_cut2) {
                        new_energy += system.pair_potential_energy(new_distance_squared); // Contribución a la energía después del movimiento
                    }
                }
            }
        }
    }

    return new_energy - old_energy; // Diferencia de energía
}

void MCSimulation::build_cells() {
    // Construye las celdas para la lista de vecinos

    int num_particles = system.get_num_particles();
    const auto &x = system.get_x();
    const auto &y = system.get_y();

    int cell_index_x, cell_index_y, cell_index;

    for (int i = 0; i < cells.size(); i++) {
        cells[i].clear(); // Limpiar las celdas antes de construirlas
    }

    for (int i = 0; i < num_particles; i++) {
        cell_index_x = static_cast<int>(x[i] / cell_size);
        cell_index_y = static_cast<int>(y[i] / cell_size);

        // Asegurarse de que los índices de las celdas estén dentro de los límites
        if (cell_index_x >= ncells_side)
            cell_index_x = ncells_side - 1;
        else if (cell_index_x < 0)
            cell_index_x = 0;
        if (cell_index_y >= ncells_side)
            cell_index_y = ncells_side - 1;
        else if (cell_index_y < 0)
            cell_index_y = 0;

        cell_index = cell_index_y * ncells_side + cell_index_x; // Calcular el índice de la celda en la lista de celdas
        cells[cell_index].push_back(i);                         // Agregar el índice de la partícula a la celda correspondiente
    }
}
