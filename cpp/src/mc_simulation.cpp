// Implementación de la clase MCSimulation

#include "mc_simulation.h"

// Constructor de MCSimulation
MCSimulation::MCSimulation(System& system, double eta, unsigned int seed):
    system(system), 
    eta(eta),
    rng(seed),
    gauss(0.0, 1.0), // Distribucion normal que luego se multiplicara por eta
    particle_dist(1, system.get_num_particles()), // Distribucion uniforme para elegir particula, excluyendo las paredes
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
    for (int attempt = 0; attempt < total_tries; attempt++){
        // Elegir una particula al azar
        int particle_index = particle_dist(rng);
        // Proponer un movimiento aleatorio
        double dx = eta * gauss(rng); // Movimiento aleatorio con distribucion normal
        double new_x = x[particle_index] + dx;
        // Verificar el movimiento
        if (new_x - x[particle_index-1] > 1 && x[particle_index+1] - new_x > 1){
            // Aceptar el movimiento
            system.set_x(particle_index, new_x);
            accepted_moves ++;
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