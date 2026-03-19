#include "md_simulation.h"

MDSimulation::MDSimulation(System& system, double dt) : system(system), dt(dt) {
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