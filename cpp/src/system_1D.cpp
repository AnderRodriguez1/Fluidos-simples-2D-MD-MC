#include "system_1D.h"
#include <cmath>
#include <stdexcept>

System::System(int num_particles, double density, double temperature)
    : num_particles(num_particles), num_particles_w_walls(num_particles + 2), density(density), temperature(temperature){

        if (density <= 0.0 || num_particles <= 0 || temperature <= 0.0) {
            throw std::invalid_argument("Density, number of particles and temperature must be positive.");
        }
        // En este caso, he puesto el lado como variable (conociendo N y la densidad deseada, se calcula L)
        // Se podría cambiar para que lo que se calcule sea otra cosa fácilmente
        length = static_cast<double>(num_particles) / density;

        // Esto me lo ha dicho gemini, es reservar memoria de antemano para los vectores, al parecer mejora el rendimiento
        // Para las posiciones se usa reserve ya que asi permite inicializar el vector manualmente, para las velocidades se usa
        // assign porque se inicializan a 0.0, entonces asi se asigna el tamaño y el valor a la vez
        x.reserve(num_particles_w_walls);
        vx.assign(num_particles_w_walls, 0.0);

        initialize_particles();
    };

void System::initialize_particles() {
    // Limpiar posiciones previas para que se pueda llamar varias veces sin duplicar
    x.clear();

    // Inicializar las posiciones de las partículas 
    double spacing = length / num_particles; // Espaciado entre partículas

    for (int i = 0; i < num_particles_w_walls; i++){
        if (i == 0){
            // Colocar la primera y última partícula en los extremos de la caja
            x.push_back(-1); // Posición x en el extremo
        }else if (i == num_particles_w_walls - 1){
            x.push_back(length + 1); // Posición x en el extremo opuesto
        }else{
            // La posicion es L/N * (k - 3/2) con k = 2, ..., N + 1, asi que k = i + 1, ademas se puede condensar en i - 0.5
            x.push_back(spacing * (i - 0.5)); // Posición x centrada en la celda
        }
    }
}