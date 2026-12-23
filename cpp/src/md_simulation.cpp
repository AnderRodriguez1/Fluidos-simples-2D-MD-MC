#include "md_simulation.h"

static constexpr std::pair<int, int> neighbor_cells[4] = {{1, 0}, {0, 1}, {1, 1}, {-1, 1}}; // Celdas vecinas a considerar
#ifndef M_PI
const float M_PI = 3.14159265358979323846; // Definición de pi para cálculos relacionados con la densidad y el número de vecinos
#endif

MDSimulation::MDSimulation(System &system, double dt, double tau, double r_skin) : system(system), dt(dt), tau(tau),
                                                                                   r_cut(system.get_r_cut()), r_skin(r_skin) {

    int num_particles = system.get_num_particles();
    ax.assign(num_particles, 0.0);                                                     // Inicializar aceleraciones en x a cero
    ay.assign(num_particles, 0.0);                                                     // Inicializar aceleraciones en y a cero
    old_ax.assign(num_particles, 0.0);                                                 // Inicializar aceleraciones antiguas en x a cero
    old_ay.assign(num_particles, 0.0);                                                 // Inicializar aceleraciones antiguas en y a cero
    cell_size = r_cut + r_skin;                                                        // Definir el tamaño de las celdas para la lista de vecinos
    ncells_side = std::max(1, static_cast<int>(system.get_side_length() / cell_size)); // Numero de celdas por lado, minimo 1
    cells.resize(ncells_side * ncells_side);                                           // Redimensionar la lista de celdas para contener todas las celdas del sistema

    use_pbc = system.get_use_pbc(); // Obtener si se usan condiciones de frontera periódicas del sistema

    use_lj = system.get_use_lj(); // Obtener si se usa el potencial de Lennard-Jones del sistema

    build_neighbor_list();   // Construir la lista de vecinos inicial para la configuración inicial del sistema
    compute_accelerations(); // Calcular las aceleraciones iniciales para la configuración inicial del sistema
}

void MDSimulation::compute_accelerations() {

    std::fill(ax.begin(), ax.end(), 0.0); // Reiniciar aceleraciones en x a cero
    std::fill(ay.begin(), ay.end(), 0.0); // Reiniciar aceleraciones en y a cero
    double acceleration_magnitude;
    const auto &x = system.get_x();
    const auto &y = system.get_y();
    double dx, dy, distance_squared, r_inv, r_inv3; // r_inv3 es 1/r^6
    double r_cut_squared = r_cut * r_cut;           // Precalcular r_cut^2 para optimizar el rendimiento
    const double side_length = system.get_side_length();

    for (const auto &[i, j] : neighbor_list) {
        dx = x[i] - x[j];
        dy = y[i] - y[j];

        if (use_pbc) {
            dx -= side_length * std::round(dx / side_length); // Corregir la distancia en x para condiciones de frontera periódicas
            dy -= side_length * std::round(dy / side_length); // Corregir la distancia en y para condiciones de frontera periódicas
        }

        distance_squared = dx * dx + dy * dy;

        if (distance_squared > r_cut_squared)
            continue; // Ignorar interacciones más allá del radio de corte

        r_inv = 1.0 / distance_squared; // 1/r^2
        r_inv3 = r_inv * r_inv * r_inv; // 1/r^6

        if (use_lj) {
            acceleration_magnitude = 6.0 * r_inv * r_inv3 * (2 * r_inv3 - 1); // Derivada del potencial de Lennard-Jones completo
        } else {
            acceleration_magnitude = 6.0 * r_inv * r_inv3; // 6/r^8, derivada del potencial de Lennard-Jones simplificado
        }

        ax[i] += acceleration_magnitude * dx; // Componente x de la aceleración
        ay[i] += acceleration_magnitude * dy; // Componente y de la aceleración
        ax[j] -= acceleration_magnitude * dx; // Acción y reacción, componente x de la aceleración
        ay[j] -= acceleration_magnitude * dy; // Acción y reacción, componente y de la aceleración
    }
}

void MDSimulation::md_step() {

    if (needs_rebuild()) {
        build_neighbor_list(); // Reconstruir la lista de vecinos si es necesario antes de cada paso de MD
    }

    auto &x = system.get_x_ref();
    auto &y = system.get_y_ref();
    auto &vx = system.get_vx_ref();
    auto &vy = system.get_vy_ref();

    double new_x, new_y;
    double new_vx, new_vy;

    // Esto era para el termostato, pero no se usa, porque estamos en colectividad microcanónica, asi que se quita el termostato y se
    // repiten las simulaciones :(
    double theta;
    double lambda;
    int delta; // 1 si pbc, 0 si no

    int num_particles = system.get_num_particles();

    double side_length = system.get_side_length();

    for (int i = 0; i < num_particles; i++) {
        new_x = x[i] + vx[i] * dt + 0.5 * ax[i] * dt * dt; // Actualizar posición x de la partícula i
        new_y = y[i] + vy[i] * dt + 0.5 * ay[i] * dt * dt; // Actualizar posición y de la partícula i
        if (!use_pbc) {
            if (new_x < 0.0) {
                new_x = -new_x; // Condición de frontera reflectante en x
                vx[i] = -vx[i]; // Invertir la velocidad x de la partícula i al reflejarse
            }
            if (new_x > side_length) {
                new_x = 2.0 * side_length - new_x; // Condición de frontera reflectante en x
                vx[i] = -vx[i];                    // Invertir la velocidad x de la partícula i al reflejarse
            }
            if (new_y < 0.0) {
                new_y = -new_y; // Condición de frontera reflectante en y
                vy[i] = -vy[i]; // Invertir la velocidad y de la partícula i al reflejarse
            }
            if (new_y > side_length) {
                new_y = 2.0 * side_length - new_y; // Condición de frontera reflectante en y
                vy[i] = -vy[i];                    // Invertir la velocidad y de la partícula i al reflejarse
            }
        } else {
            // IMPORTANTE: Como dt se asume pequeño, se pueden usar if y ya, pero para un dt grande (o para mayor seguridad)
            // habría que usar un fmod, por si acaso la particula se sale de la caja más de una vez en un solo paso,
            // aunque con los parámetros que se van a usar no debería pasar
            if (new_x <= 0.0) {
                new_x += side_length; // Condición de frontera periódica en x
            }
            if (new_x >= side_length) {
                new_x -= side_length; // Condición de frontera periódica en x
            }
            if (new_y <= 0.0) {
                new_y += side_length; // Condición de frontera periódica en y
            }
            if (new_y >= side_length) {
                new_y -= side_length; // Condición de frontera periódica en y
            }
        }
        x[i] = new_x; // Actualizar la posición x de la partícula
        y[i] = new_y; // Actualizar la posición y de la partícula
    }

    swap(old_ax, ax); // Intercambiar las aceleraciones antiguas con las nuevas para el cálculo de la velocidad
    swap(old_ay, ay);
    compute_accelerations(); // Calcular las nuevas aceleraciones después de actualizar las posiciones

    for (int i = 0; i < num_particles; i++) {
        new_vx = vx[i] + 0.5 * (old_ax[i] + ax[i]) * dt; // Actualizar velocidad x de la partícula i
        new_vy = vy[i] + 0.5 * (old_ay[i] + ay[i]) * dt; // Actualizar velocidad y de la partícula i

        vx[i] = new_vx; // Actualizar la velocidad x de la partícula i
        vy[i] = new_vy; // Actualizar la velocidad y de la partícula i
    }

    delta = use_pbc ? 1 : 0;
    theta = system.total_kinetic_energy() / (num_particles - delta);
    lambda = sqrt(1 + dt * (system.get_temperature() / theta - 1) / tau);

    for (int i = 0; i < num_particles; i++) {
        vx[i] *= lambda; // Escalar la velocidad x de la partícula i
        vy[i] *= lambda; // Escalar la velocidad y de la partícula i
    }
}

void MDSimulation::run(int steps, Observables *obs) {
    for (int step = 0; step < steps; step++) {
        md_step(); // Realizar un paso de dinámica molecular
        if (obs != nullptr) {
            obs->accumulate(system.get_x(), system.get_y()); // Acumular las observables después de cada paso
        }
    }
}

void MDSimulation::build_neighbor_list() {
    // Implementación de la construcción de la lista de vecinos usando un enfoque de celdas para optimizar el rendimiento

    int num_particles = system.get_num_particles();

    neighbor_list.clear(); // Limpiar la lista de vecinos antes de construirla

    int estimated_pairs = static_cast<int>(num_particles * M_PI * (r_cut + r_skin) * (r_cut + r_skin) * system.get_density() / 2.0); // Estimación del número de pares de vecinos para reservar memoria
    neighbor_list.reserve(estimated_pairs);

    const auto &x = system.get_x();
    const auto &y = system.get_y();
    double dx, dy, distance_squared;
    double r_list_cut_squared = (r_cut + r_skin) * (r_cut + r_skin); // Precalcular el radio de corte más la piel al cuadrado para optimizar el rendimiento
    const double side_length = system.get_side_length();

    int cell_x, cell_y;
    int nx, ny;
    int neighbor_cell_index;

    rebuild_cells(); // Reconstruir las celdas para organizar las partículas y facilitar la búsqueda de vecinos

    for (int cell_idx = 0; cell_idx < (int)cells.size(); cell_idx++) {
        const auto &cell_particles = cells[cell_idx]; // Obtener las partículas que pertenecen a la celda actual
        int cell_particles_size = cell_particles.size();
        // Pares dentro de la misma celda
        for (int a = 0; a < cell_particles_size; a++) {
            for (int b = a + 1; b < cell_particles_size; b++) {
                int i = cell_particles[a];
                int j = cell_particles[b];

                dx = x[i] - x[j];
                dy = y[i] - y[j];

                if (use_pbc) {
                    dx -= side_length * std::round(dx / side_length); // Corregir la distancia en x para condiciones de frontera periódicas
                    dy -= side_length * std::round(dy / side_length); // Corregir la distancia en y para condiciones de frontera periódicas
                }

                distance_squared = dx * dx + dy * dy;
                if (distance_squared <= r_list_cut_squared) {
                    neighbor_list.emplace_back(i, j); // Añadir la pareja de partículas a la lista de vecinos
                }
            }
        }

        // Pares con celdas vecinas
        cell_x = cell_idx % ncells_side;
        cell_y = cell_idx / ncells_side;

        for (const auto &[ox, oy] : neighbor_cells) {
            nx = cell_x + ox;
            ny = cell_y + oy;

            if (use_pbc) {
                nx = (nx + ncells_side) % ncells_side; // Corregir el índice de la celda en x para condiciones de frontera periódicas
                ny = (ny + ncells_side) % ncells_side; // Corregir el índice de la celda en y para condiciones de frontera periódicas
            } else {

                if (nx < 0 || nx >= ncells_side || ny < 0 || ny >= ncells_side)
                    continue; // Ignorar celdas fuera de los límites del sistema
            }

            neighbor_cell_index = ny * ncells_side + nx;

            for (int i : cell_particles) {
                for (int j : cells[neighbor_cell_index]) {
                    dx = x[i] - x[j];
                    dy = y[i] - y[j];

                    if (use_pbc) {
                        dx -= side_length * std::round(dx / side_length); // Corregir la distancia en x para condiciones de frontera periódicas
                        dy -= side_length * std::round(dy / side_length); // Corregir la distancia en y para condiciones de frontera periódicas
                    }

                    distance_squared = dx * dx + dy * dy;
                    if (distance_squared <= r_list_cut_squared) {
                        neighbor_list.emplace_back(i, j); // Añadir la pareja de partículas a la lista de vecinos
                    }
                }
            }
        }
    }

    x_ref = x; // Actualizar las posiciones de referencia para la lista de vecinos
    y_ref = y;
}

bool MDSimulation::needs_rebuild() {

    if (neighbor_list.empty())
        return true; // Si la lista de vecinos está vacía, es necesario construirla

    const auto &x = system.get_x();
    const auto &y = system.get_y();
    double dx, dy, distance_squared;
    int num_particles = system.get_num_particles();
    double r_skin_squared_half = (r_skin * r_skin) / 4.0; // Precalcular r_skin^2 / 4 para optimizar el rendimiento
    const double side_length = system.get_side_length();

    for (int i = 0; i < num_particles; i++) {
        dx = x[i] - x_ref[i];
        dy = y[i] - y_ref[i];

        if (use_pbc) {
            dx -= side_length * std::round(dx / side_length); // Corregir la distancia en x para condiciones de frontera periódicas
            dy -= side_length * std::round(dy / side_length); // Corregir la distancia en y para condiciones de frontera periódicas
        }

        distance_squared = dx * dx + dy * dy;

        if (distance_squared > r_skin_squared_half) {
            return true; // Si alguna partícula se ha movido más allá del radio de la piel, es necesario reconstruir la lista de vecinos
        }
    }
    return false; // No es necesario reconstruir la lista de vecinos
}

void MDSimulation::rebuild_cells() {
    // Reconstruye las celdas para las listas de vecinos

    int num_particles = system.get_num_particles();

    const auto &x = system.get_x();
    const auto &y = system.get_y();
    int cell_index_x, cell_index_y, cell_index;

    for (int i = 0; i < cells.size(); i++) {
        cells[i].clear(); // Limpiar las celdas antes de reconstruirlas
    }

    for (int i = 0; i < num_particles; i++) {
        cell_index_x = static_cast<int>(x[i] / cell_size);
        cell_index_y = static_cast<int>(y[i] / cell_size);
        cell_index_x = std::min(cell_index_x, ncells_side - 1);
        cell_index_y = std::min(cell_index_y, ncells_side - 1);

        cell_index = cell_index_y * ncells_side + cell_index_x; // Calcular el índice de la celda correspondiente a la partícula i
        cells[cell_index].push_back(i);                         // Agregar la partícula i a la celda correspondiente
    }
}
