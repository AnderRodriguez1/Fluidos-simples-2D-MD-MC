#include "md_simulation.h"

MDSimulation::MDSimulation(System& system, double dt, double tau) : system(system), dt(dt), tau(tau) {
    int num_particles = system.get_num_particles();
    ax.assign(num_particles, 0.0); // Inicializar aceleraciones en x a cero
    ay.assign(num_particles, 0.0); // Inicializar aceleraciones en y a cero
}

void MDSimulation::compute_accelerations(){
    ax.assign(system.get_num_particles(), 0.0); // Reiniciar aceleraciones en x a cero
    ay.assign(system.get_num_particles(), 0.0); // Reiniciar aceleraciones en
    double acceleration_magnitude;
    const auto& x = system.get_x();
    const auto& y = system.get_y();
    double dx, dy, distance_squared, r_inv;

    for (int i = 0; i < system.get_num_particles(); i++){
        for (int j = 0; j < i; j++){
            dx = x[i] - x[j];
            dy = y[i] - y[j];
            distance_squared = dx * dx + dy * dy;
            r_inv = 1.0 / distance_squared; // 1/r^2
            acceleration_magnitude = 6.0 * r_inv * r_inv * r_inv * r_inv; // 6/r^8, derivada del potencial de Lennard-Jones simplificado
            ax[i] += acceleration_magnitude * dx; // Componente x de la aceleración
            ay[i] += acceleration_magnitude * dy; // Componente y de la aceleración
            ax[j] -= acceleration_magnitude * dx; // Acción y reacción, componente x de la aceleración
            ay[j] -= acceleration_magnitude * dy; // Acción y reacción, componente y de
        }
    }
}

void MDSimulation::md_step(){
    compute_accelerations(); // Aceleraciones

    auto& x = system.get_x_ref();
    auto& y = system.get_y_ref();
    auto& vx = system.get_vx_ref();
    auto& vy = system.get_vy_ref();

    double new_x, new_y;
    double new_vx, new_vy;
    std::vector<double> old_ax = ax;
    std::vector<double> old_ay = ay;
    
    double theta;
    double lambda;

    for (int i = 0; i < system.get_num_particles(); i++){
        new_x = x[i] + vx[i] * dt + 0.5 * ax[i] * dt * dt; // Actualizar posición x de la partícula i
        new_y = y[i] + vy[i] * dt + 0.5 * ay[i] * dt * dt; // Actualizar posición y de la partícula i
        if (new_x < 0.0){
            new_x = -new_x; // Condición de frontera reflectante en x
            vx[i] = -vx[i]; // Invertir la velocidad x de la partícula i al reflejarse
        }
        if (new_x > system.get_side_length()) {
            new_x = 2.0 * system.get_side_length() - new_x; // Condición de frontera reflectante en x
            vx[i] = -vx[i]; // Invertir la velocidad x de la partícula i al reflejarse
        }
        if (new_y < 0.0){
            new_y = -new_y; // Condición de frontera reflectante en y
            vy[i] = -vy[i]; // Invertir la velocidad y de la partícula i al reflejarse
        }
        if (new_y > system.get_side_length()) {
            new_y = 2.0 * system.get_side_length() - new_y; // Condición de frontera reflectante en y
            vy[i] = -vy[i]; // Invertir la velocidad y de la partícula i al reflejarse
        }
        x[i] = new_x; // Actualizar la posición x de la partícula
        y[i] = new_y; // Actualizar la posición y de la partícula
    }

    compute_accelerations(); // Recalcular aceleraciones con las nuevas posiciones
    for (int i = 0; i < system.get_num_particles(); i++){
        new_vx = vx[i] + 0.5 * (old_ax[i] + ax[i]) * dt; // Actualizar velocidad x de la partícula i
        new_vy = vy[i] + 0.5 * (old_ay[i] + ay[i]) * dt; // Actualizar velocidad y de la partícula i

        vx[i] = new_vx; // Actualizar la velocidad x de la partícula i
        vy[i] = new_vy; // Actualizar la velocidad y de la partícula i
    }

    theta = system.total_kinetic_energy() / system.get_num_particles();
    lambda = sqrt(1 + dt * (system.get_temperature() / theta - 1) / tau);

    for (int i = 0; i < system.get_num_particles(); i++){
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