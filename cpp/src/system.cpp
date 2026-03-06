#include "system.h"
#include <cmath>
#include <stdexcept>

System::System(int num_particles, double density, double temperature)
    : num_particles(num_particles), density(density), temperature(temperature){

        if (density <= 0.0 || num_particles <= 0 || temperature <= 0.0) {
            throw std::invalid_argument("Density, number of particles and temperature must be positive.");
        }
        // En este caso, he puesto el lado como variable (conociendo N y la densidad deseada, se calcula L)
        // Se podría cambiar para que lo que se calcule sea otra cosa fácilmente
        side_length = std::sqrt(num_particles / density);

        // Esto me lo ha dicho gemini, es reservar memoria de antemano para los vectores, al parecer mejora el rendimiento
        // Para las posiciones se usa reserve ya que asi permite inicializar el vector manualmente, para las velocidades se usa
        // assign porque se inicializan a 0.0, entonces asi se asigna el tamaño y el valor a la vez
        x.reserve(num_particles);
        y.reserve(num_particles);
        vx.assign(num_particles, 0.0);
        vy.assign(num_particles, 0.0);

        initialize_particles();
    };

void System::initialize_particles() {
    // Limpiar posiciones previas para que se pueda llamar varias veces sin duplicar
    x.clear();
    y.clear();

    // Inicializar las posiciones de las partículas 
    int n_side = std::ceil(std::sqrt(num_particles)); // Número de partículas por lado
    double spacing = side_length / n_side; // Espaciado entre partículas

    int placed_particles = 0;

    for (int i = 0; i < n_side; i++){
        for (int j = 0; j < n_side; j++){
            if (placed_particles < num_particles){
                x.push_back((i + 0.5) * spacing); // Posición x centrada en la celda
                y.push_back((j + 0.5) * spacing); // Posición y centrada en la celda
                placed_particles++;
            };
        }
    };
};