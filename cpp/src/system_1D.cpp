// Implementación de la clase System

#include "system_1D.h"
#include <cmath>
#include <stdexcept>
// Constructor de System, se le pasa el número de partículas, la densidad, y la temperatura. A partir de esto se calcula la longitud
System::System(int num_particles, double density, double temperature)
    : num_particles(num_particles), num_particles_w_walls(num_particles + 2), density(density), temperature(temperature){

        if (density <= 0.0 || num_particles <= 0 || temperature <= 0.0) {
            throw std::invalid_argument("Density, number of particles and temperature must be positive.");
        }
        // Calcular la longitud del sistema a partir del número de partículas y la densidad
        length = static_cast<double>(num_particles) / density;

        // Se reserva espacio para las posiciones de las partículas, incluyendo las paredes, para evitar reallocations durante la simulación
        x.reserve(num_particles_w_walls);

        initialize_particles(); // Inicializar las posiciones de las partículas equispaciadas
    };

// Inicializa las posiciones de las particulas equispaciadas, con la primera y última partícula en los extremos de la caja (paredes)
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
// Setter para la densidad, también actualiza la longitud del sistema al cambiar la densidad
void System::set_density(double new_density) { 
    if (new_density <= 0.0) {
        throw std::invalid_argument("Density must be positive.");
    }
    density = new_density; 
    length = static_cast<double>(num_particles) / density; // Actualizar el tamaño de la caja al cambiar la densidad
}
// Setter para la posición x de la partícula i
void System::set_x(int i, double new_x) { 
    if (i < 0 || i >= num_particles_w_walls) {
        throw std::out_of_range("Particle index out of range.");
    }
    x[i] = new_x; 
}