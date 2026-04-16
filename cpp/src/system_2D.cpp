// Implementación de la clase System

#include "system_2D.h"
#include <cmath>
#include <stdexcept>
#include <algorithm>
#include <numeric>

// Constructor de System, se le pasa el número de partículas, la densidad, y la temperatura. A partir de esto se calcula la longitud
System::System(int num_particles, double density, double temperature, unsigned int seed, double r_int, double r_cut, bool use_pbc, bool use_lj)
    : num_particles(num_particles), density(density), temperature(temperature), rng(seed), uniform_dist(0.0, 1.0), r_int(r_int), r_cut(r_cut), use_pbc(use_pbc), use_lj(use_lj) {

        if (density <= 0.0 || num_particles <= 0 || temperature <= 0.0) {
            throw std::invalid_argument("Density, number of particles and temperature must be positive.");
        }
        // Calcular la longitud del sistema a partir del número de partículas y la densidad
        side_length = sqrt(static_cast<double>(num_particles) / density);

        // Se reserva espacio para las posiciones de las partículas, incluyendo las paredes, para evitar reallocations durante la simulación
        x.reserve(num_particles);
        y.reserve(num_particles);
        vx.assign(num_particles, 0.0); // Inicializar velocidades a cero
        vy.assign(num_particles, 0.0);

        initialize_particles(); // Inicializar las posiciones de las partículas equispaciadas
    };

// Inicializa las posiciones de las particulas equispaciadas, con la primera y última partícula en los extremos de la caja (paredes)
void System::initialize_particles() {
    // Limpiar posiciones previas para que se pueda llamar varias veces sin duplicar
    x.clear();
    y.clear();

    // Inicializar las posiciones de las partículas 
    int n_side = ceil(sqrt(num_particles)); // Número de partículas por lado, redondeado hacia arriba
    double spacing = side_length / n_side; // Espaciado entre partículas
    for (int i = 0; i < (n_side) && (int)x.size() < num_particles; i++){
        for (int j = 0; j < (n_side); j++){
            x.push_back(i * spacing + spacing / 2.0); // Posición x de la partícula, centrada en su celda
            y.push_back(j * spacing + spacing / 2.0); // Posición y de la partícula, centrada en su celda
            if (x.size() >= num_particles) {
                break; // Detener si ya se han inicializado todas las partículas
            }
        }
    }
}

void System::initialize_particles_random(){

    initialize_particles(); // Primero inicializamos las partículas equispaciadas para asegurar que no haya solapamientos, luego se les añade una perturbacion
    double new_x, new_y;
    bool overlap;
    double spacing = side_length / ceil(sqrt(num_particles)); // Espaciado entre partículas, basado en la configuración equispaciada inicial
    for (int i = 0; i < num_particles; i++) {
        overlap = true;
        while (overlap) {
            new_x = x[i] + (uniform_dist(rng) - 0.5) * spacing / 4.0; // Perturbación aleatoria en x, con un rango de [-r_int/2, r_int/2]
            new_y = y[i] + (uniform_dist(rng) - 0.5) * spacing / 4.0; // Perturbación aleatoria en y, con un rango de [-r_int/2, r_int/2]
            new_x = std::clamp(new_x, r_int / 2.0, side_length - r_int / 2.0); // Asegurar que la nueva posición x esté dentro de los límites del sistema
            new_y = std::clamp(new_y, r_int / 2.0, side_length - r_int / 2.0); // Asegurar que la nueva posición y esté dentro de los límites del sistema
            // Asegurar que las nuevas posiciones no se solapen con otras partículas
            overlap = false;
            for (int j = 0; j < i; j++) { // Solo verificar con partículas ya posicionadas
                double dx = new_x - x[j];
                double dy = new_y - y[j];
                double distance_squared = dx * dx + dy * dy;
                if (distance_squared < r_int * r_int) { // Si hay solapamiento, marcarlo
                    overlap = true;
                    break;
                }
            }
        }
        set_x(i, new_x); // Actualizar la posición x de la partícula i
        set_y(i, new_y); // Actualizar la posición y de la partícula i
    }
}

// Setter para la densidad, también actualiza la longitud del sistema al cambiar la densidad
void System::set_density(double new_density) { 
    if (new_density <= 0.0) {
        throw std::invalid_argument("Density must be positive.");
    }
    density = new_density; 
    side_length = sqrt(static_cast<double>(num_particles) / density); // Actualizar el tamaño de la caja al cambiar la densidad
}
// Setter para la posición x de la partícula i
void System::set_x(int i, double new_x) { 
    if (i < 0 || i >= num_particles) {
        throw std::out_of_range("Particle index out of range.");
    }
    x[i] = new_x; 
}

void System::set_y(int i, double new_y) { 
    if (i < 0 || i >= num_particles) {
        throw std::out_of_range("Particle index out of range.");
    }
    y[i] = new_y; 
}

void System::set_vx(int i, double new_vx) { 
    if (i < 0 || i >= num_particles) {
        throw std::out_of_range("Particle index out of range.");
    }
    vx[i] = new_vx; 
}

void System::set_vy(int i, double new_vy) { 
    if (i < 0 || i >= num_particles) {
        throw std::out_of_range("Particle index out of range.");
    }
    vy[i] = new_vy; 
}

double System::pair_potential_energy(double distance_squared) const{
    // Implementación de la energía de interacción entre dos partículas
    // Potencial de Lennard-Jones simplificado, solo la parte repulsiva
    double r_inv = 1.0 / distance_squared; // 1/r^2
    double r_inv3 = r_inv * r_inv * r_inv; // 1/r^6
    if (use_lj){
        return (r_inv3 * r_inv3) - (r_inv3); // Potencial de Lennard-Jones completo
    }else{
        return r_inv3; 
    }
    
}

double System::total_potential_energy() const{
    // Calcular la energia total del sistema sumando las energias de interaccion entre todas las parejas de particulas
    double total_energy = 0.0;
    const auto& x = get_x();
    const auto& y = get_y();
    double distance_squared;
    double dx, dy;

    for (int i = 0; i < num_particles; i++){
        for (int j = i + 1; j < num_particles; j++){
            dx = x[i] - x[j];
            dy = y[i] - y[j];

            if (use_pbc){
                dx -= side_length * std::round(dx / side_length); // Corregir la distancia en x para condiciones de frontera periódicas
                dy -= side_length * std::round(dy / side_length); // Corregir la distancia en y para condiciones de frontera periódicas
            }

            distance_squared = dx * dx + dy * dy;
            if (distance_squared > r_cut * r_cut) continue; // Ignorar interacciones más allá del radio de corte
            total_energy += pair_potential_energy(distance_squared);
        }
    }
    return total_energy;
}

void System::initialize_velocities(){
    std::normal_distribution<double> normal_dist(0.0, sqrt(temperature)); // Distribución normal para velocidades según la MB
    for (int i = 0; i < num_particles; i++){
        vx[i] = normal_dist(rng); // Velocidad x de la partícula i
        vy[i] = normal_dist(rng); // Velocidad y de la partícula i
    }

    double center_mass_velocity_x = std::accumulate(vx.begin(), vx.end(), 0.0) / num_particles; // Velocidad x del centro de masa
    double center_mass_velocity_y = std::accumulate(vy.begin(), vy.end(), 0.0) / num_particles; // Velocidad y del centro de masa
    for (int i = 0; i < num_particles; i++){
        vx[i] -= center_mass_velocity_x; // Restar la velocidad del centro de masa a la velocidad x de la partícula i
        vy[i] -= center_mass_velocity_y; // Restar la velocidad del centro de masa a la velocidad y de la partícula i
    }
    double kinetic_energy = total_kinetic_energy();
    double lambda = sqrt((num_particles * temperature) / kinetic_energy); // Factor de escala para ajustar la energía cinética a la temperatura deseada
    for (int i = 0; i < num_particles; i++){
        vx[i] *= lambda; // Escalar la velocidad x de la partícula i
        vy[i] *= lambda; // Escalar la velocidad y de la partícula i
    }
}

double System::total_kinetic_energy() const{
    double kinetic_energy = 0.0;
    for (int i = 0; i < num_particles; i++){
        kinetic_energy += 0.5 * (vx[i] * vx[i] + vy[i] * vy[i]); // Energía cinética de la partícula i
    }
    return kinetic_energy;
}

double System::compute_kinetic_energy(int i) const{
    if (i < 0 || i >= num_particles) {
        throw std::out_of_range("Particle index out of range.");
    }
    return 0.5 * (vx[i] * vx[i] + vy[i] * vy[i]);
}