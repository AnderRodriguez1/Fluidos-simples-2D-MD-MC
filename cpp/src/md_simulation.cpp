#include "md_simulation.h"

constexpr double M_PI = 3.14159265358979323846; // Pi

MDSimulation::MDSimulation(System& system, double dt, double tau, double r_skin) : system(system), dt(dt), tau(tau), 
                           r_cut(system.get_r_cut()), r_skin(r_skin) {

    int num_particles = system.get_num_particles();
    ax.assign(num_particles, 0.0); // Inicializar aceleraciones en x a cero
    ay.assign(num_particles, 0.0); // Inicializar aceleraciones en y a cero
    old_ax.assign(num_particles, 0.0); // Inicializar aceleraciones antiguas en x a cero
    old_ay.assign(num_particles, 0.0); // Inicializar aceleraciones antiguas en y a cero

    build_neighbor_list(); // Construir la lista de vecinos inicial para la configuración inicial del sistema
    compute_accelerations(); // Calcular las aceleraciones iniciales para la configuración inicial del sistema
}

void MDSimulation::compute_accelerations(){

    std::fill(ax.begin(), ax.end(), 0.0); // Reiniciar aceleraciones en x a cero
    std::fill(ay.begin(), ay.end(), 0.0); // Reiniciar aceleraciones en y a cero
    double acceleration_magnitude;
    const auto& x = system.get_x();
    const auto& y = system.get_y();
    double dx, dy, distance_squared, r_inv;
    double r_cut_squared = r_cut * r_cut; // Precalcular r_cut^2 para optimizar el rendimiento

    for (const auto& [i, j] : neighbor_list){
        dx = x[i] - x[j];
        dy = y[i] - y[j];
        distance_squared = dx * dx + dy * dy;

        if (distance_squared > r_cut_squared) continue; // Ignorar interacciones más allá del radio de corte

        r_inv = 1.0 / distance_squared; // 1/r^2
        acceleration_magnitude = 6.0 * r_inv * r_inv * r_inv * r_inv; // 6/r^8, derivada del potencial de Lennard-Jones simplificado
        ax[i] += acceleration_magnitude * dx; // Componente x de la aceleración
        ay[i] += acceleration_magnitude * dy; // Componente y de la aceleración
        ax[j] -= acceleration_magnitude * dx; // Acción y reacción, componente x de la aceleración
        ay[j] -= acceleration_magnitude * dy; // Acción y reacción, componente y de la aceleración
    
    }
}

void MDSimulation::md_step(){

    if (needs_rebuild()){
        build_neighbor_list(); // Reconstruir la lista de vecinos si es necesario antes de cada paso de MD
    }

    auto& x = system.get_x_ref();
    auto& y = system.get_y_ref();
    auto& vx = system.get_vx_ref();
    auto& vy = system.get_vy_ref();

    double new_x, new_y;
    double new_vx, new_vy;
    
    double theta;
    double lambda;

    int num_particles = system.get_num_particles();

    double side_length = system.get_side_length();

    for (int i = 0; i < num_particles; i++){
        new_x = x[i] + vx[i] * dt + 0.5 * ax[i] * dt * dt; // Actualizar posición x de la partícula i
        new_y = y[i] + vy[i] * dt + 0.5 * ay[i] * dt * dt; // Actualizar posición y de la partícula i
        if (new_x < 0.0){
            new_x = -new_x; // Condición de frontera reflectante en x
            vx[i] = -vx[i]; // Invertir la velocidad x de la partícula i al reflejarse
        }
        if (new_x > side_length) {
            new_x = 2.0 * side_length - new_x; // Condición de frontera reflectante en x
            vx[i] = -vx[i]; // Invertir la velocidad x de la partícula i al reflejarse
        }
        if (new_y < 0.0){
            new_y = -new_y; // Condición de frontera reflectante en y
            vy[i] = -vy[i]; // Invertir la velocidad y de la partícula i al reflejarse
        }
        if (new_y > side_length) {
            new_y = 2.0 * side_length - new_y; // Condición de frontera reflectante en y
            vy[i] = -vy[i]; // Invertir la velocidad y de la partícula i al reflejarse
        }
        x[i] = new_x; // Actualizar la posición x de la partícula
        y[i] = new_y; // Actualizar la posición y de la partícula
    }

    swap(old_ax, ax); // Intercambiar las aceleraciones antiguas con las nuevas para el cálculo de la velocidad
    swap(old_ay, ay);
    compute_accelerations(); // Calcular las nuevas aceleraciones después de actualizar las posiciones

    for (int i = 0; i < num_particles; i++){
        new_vx = vx[i] + 0.5 * (old_ax[i] + ax[i]) * dt; // Actualizar velocidad x de la partícula i
        new_vy = vy[i] + 0.5 * (old_ay[i] + ay[i]) * dt; // Actualizar velocidad y de la partícula i

        vx[i] = new_vx; // Actualizar la velocidad x de la partícula i
        vy[i] = new_vy; // Actualizar la velocidad y de la partícula i
    }

    theta = system.total_kinetic_energy() / num_particles;
    lambda = sqrt(1 + dt * (system.get_temperature() / theta - 1) / tau);

    for (int i = 0; i < num_particles; i++){
        vx[i] *= lambda; // Escalar la velocidad x de la partícula i
        vy[i] *= lambda; // Escalar la velocidad y de la partícula i
    }

}

void MDSimulation::run(int steps, Observables* obs){
    for (int step = 0; step < steps; step++){
        md_step(); // Realizar un paso de dinámica molecular
        if (obs != nullptr){
            obs->accumulate(system.get_x()); // Acumular las observables después de cada paso
        }
    }
}

void MDSimulation::build_neighbor_list(){
    // Implementación de la construcción de la lista de vecinos usando un enfoque de celdas para optimizar el rendimiento

    int num_particles = system.get_num_particles();

    neighbor_list.clear(); // Limpiar la lista de vecinos antes de construirla

    int estimated_pairs = static_cast<int>(num_particles * M_PI * (r_cut + r_skin) * (r_cut + r_skin) * system.get_density() / 2.0); // Estimación del número de pares de vecinos para reservar memoria
    neighbor_list.reserve(estimated_pairs);

    const auto& x = system.get_x();
    const auto& y = system.get_y();
    double dx, dy, distance_squared;
    
    for (int i = 0; i < num_particles; i++){
        for (int j = 0; j < i; j++){
            dx = x[i] - x[j];
            dy = y[i] - y[j];
            distance_squared = dx * dx + dy * dy;

            if (distance_squared <= (r_cut + r_skin) * (r_cut + r_skin)){
                neighbor_list.emplace_back(i, j); // Agregar la pareja de partículas a la lista de vecinos
            }
        }
    }
    x_ref = x; // Actualizar las posiciones de referencia para la lista de vecinos
    y_ref = y;
}

bool MDSimulation::needs_rebuild(){

    if (neighbor_list.empty()) return true; // Si la lista de vecinos está vacía, es necesario construirla

    const auto& x = system.get_x();
    const auto& y = system.get_y();
    double dx, dy, distance_squared;
    int num_particles = system.get_num_particles();
    double r_skin_squared_half = (r_skin * r_skin) / 4.0; // Precalcular r_skin^2 / 4 para optimizar el rendimiento

    for (int i = 0; i < num_particles; i++){
        dx = x[i] - x_ref[i];
        dy = y[i] - y_ref[i];
        distance_squared = dx * dx + dy * dy;

        if (distance_squared > r_skin_squared_half){
            return true; // Si alguna partícula se ha movido más allá del radio de la piel, es necesario reconstruir la lista de vecinos
        }
    }
    return false; // No es necesario reconstruir la lista de vecinos
}