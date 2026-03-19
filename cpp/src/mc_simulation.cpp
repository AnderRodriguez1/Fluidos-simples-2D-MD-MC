// Implementación de la clase MCSimulation

#include "mc_simulation.h"

// Constructor de MCSimulation
MCSimulation::MCSimulation(System& system, double eta, unsigned int seed):
    system(system), 
    eta(eta),
    rng(seed),
    gauss(0.0, 1.0), // Distribucion normal que luego se multiplicara por eta
    uniform_dist(0.0, 1.0), // Distribucion uniforme para la aceptacion de movimientos
    particle_dist(0, system.get_num_particles() - 1), // Distribucion uniforme para elegir particula, excluyendo las paredes
    accepted_moves(0), 
    total_moves(0) 
    {}

// Paso MC, se escogen N particulas al azar, se les propone un movimiento aleatorio, y se acepta o rechaza segun si se solapan o 
// no con las particulas vecinas
void MCSimulation::mc_step() {
    int total_tries = system.get_num_particles(); // Se intentan N movimientos por paso Monte Carlo
    accepted_moves = 0;
    total_moves = total_tries;

    const auto& x = system.get_x(); // Para evitar llamadas repetidas a system.get_x() dentro del bucle
    const auto& y = system.get_y(); // Para evitar llamadas repetidas a system.get_y() dentro del bucle

    double energy_exponential; // Variable para la aceptacion en funcion de la temperatura
    double u; // Variable para la aceptacion en funcion de la temperatura

    for (int attempt = 0; attempt < total_tries; attempt++){

        // Elegir una particula al azar
        int particle_index = particle_dist(rng);

        // Proponer un movimiento aleatorio
        double dx = eta * gauss(rng); // Movimiento aleatorio con distribucion normal
        double dy = eta * gauss(rng); // Movimiento aleatorio con distribucion normal
        double new_x = x[particle_index] + dx;
        double new_y = y[particle_index] + dy;

        // Verificar el movimiento
        if (new_x < 0 || new_x > system.get_side_length() || new_y < 0 || new_y > system.get_side_length()) {
            continue; // Rechazar el movimiento si sale de la caja
        }
        double energy_diff = compute_energy_difference(particle_index, new_x, new_y);
        if (energy_diff <= 0){
            // Aceptar el movimiento si la energía disminuye o se mantiene igual
            system.set_x(particle_index, new_x);
            system.set_y(particle_index, new_y);
            accepted_moves++;

        }else{
            u = uniform_dist(rng); // Número aleatorio entre 0 y 1
            energy_exponential = std::exp(-energy_diff / system.get_temperature()); // Probabilidad de aceptación según la energía y la temperatura
            if (u < energy_exponential) {
                system.set_x(particle_index, new_x);
                system.set_y(particle_index, new_y);
                accepted_moves++;
            }
        }
    }
}
// Se hacen un número dado de pasos Monte Carlo, y si se le pasa un puntero a Observables, se acumulan las observables después de cada paso
// Esto permite usar la misma función para la fase de calentamiento y la fase de medida
void MCSimulation::run(int steps, Observables* obs) {
    for (int i = 0; i < steps; i++){
        mc_step();
        if (obs) {
            obs->accumulate(system.get_x()); // Registrar las observables después de cada paso
        }
    }
}
// Devuelve la tasa de aceptación del último paso Monte Carlo
double MCSimulation::get_acceptance_rate() const {
    if (total_moves == 0) return 0.0;
    return static_cast<double>(accepted_moves) / total_moves;
}
// Ajusta el valor de eta
void MCSimulation::adjust_eta(double target_acceptance_rate) {
    eta = eta * (get_acceptance_rate() / target_acceptance_rate);
}

double MCSimulation::compute_energy_difference(int particle_index, double new_x, double new_y) const{
    // Implementación de la diferencia de energía al mover una partícula
    const auto& x = system.get_x();
    const auto& y = system.get_y();
    double old_energy = 0.0;
    double new_energy = 0.0;

    // Calcular la energía de interacción con las partículas vecinas antes del movimiento
    for (int i = 0; i < system.get_num_particles(); i++) {
        if (i != particle_index) {
            old_energy += pair_potential_energy(x[particle_index], y[particle_index], x[i], y[i]);
            new_energy += pair_potential_energy(new_x, new_y, x[i], y[i]);
        }
    }

    return new_energy - old_energy; // Diferencia de energía
}

double MCSimulation::pair_potential_energy(double x1, double y1, double x2, double y2) const{
    // Implementación de la energía de interacción entre dos partículas
    double distance_squared = (x1 - x2) * (x1 - x2) + (y1 - y2) * (y1 - y2);
    // Potencial de Lennard-Jones simplificado, solo la parte repulsiva
    double r_inv = 1.0 / distance_squared; // 1/r^2
    return r_inv * r_inv * r_inv; 
}
