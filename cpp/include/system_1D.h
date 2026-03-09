#pragma once
#include <vector>
#include <stdexcept>

class System{
    private:
    int num_particles;
    int num_particles_w_walls; // Para incluir las paredes, es decir, el numero de particulas + 2
    double length; // Tamaño de la caja, se supone que es cuadrada asi que solo L
    double density; // Densidad del sistema, density = num_particles / length
    double temperature; // Temperatura del sistema, para la entrega será 1 asi que da igual

   

    public:

     // Esto son las posiciones de las particulas y sus velocidades. Son vectores de tamaño num_particles, donde cada indice corresponde a una
    // particula, entonces x[i] es la posicion x de la particula i, y[i] es la posicion y de la particula i, vx[i] es la velocidad x de la
    // particula i, y vy[i] es la velocidad y de la particula i. Al principio pensaba que sería mejor hacer una clase "Particle" y tener un 
    // vectore de Particles, pero habiendolo comentado con gemini, me dice que es mejor tener un Structure of Arrays (SoA) en vez de un Array of 
    // of Structures (AoS). Al parecer esto permite un mejor acceso a la memoria, ya que asi, si cargas x[i], tambien cargas el resto de 
    // posiciones, que es lo que vas a usar para calcular las cosas, en cambio, al revés, cuando cargases x[i], cargarias tambien sus  
    // velocidades, que no vas a usar, entoces estarías metiendo basura. También se supone que las CPU estan optimizadas para calculos 
    // repetitivos o algo asi, pero vaya, que se ponen como 4 vectores y ya.

    std::vector<double> x; // Posiciones x de las partículas
    std::vector<double> vx; // Velocidades x de las partículas

    int get_num_particles() const { return num_particles; }
    int get_num_particles_w_walls() const { return num_particles_w_walls; }
    double get_length() const { return length; }
    double get_density() const { return density; }
    double get_temperature() const { return temperature; }
    const std::vector<double>& get_x() const { return x; }
    const std::vector<double>& get_vx() const { return vx; }
    void set_density(double new_density) { 
        if (new_density <= 0.0) {
            throw std::invalid_argument("Density must be positive.");
        }
        density = new_density; 
        length = static_cast<double>(num_particles) / density; // Actualizar el tamaño de la caja al cambiar la densidad
    }
    void set_x(int i, double new_x) { 
        if (i < 0 || i >= num_particles_w_walls) {
            throw std::out_of_range("Particle index out of range.");
        }
        x[i] = new_x; 
    }

    System(int num_particles, double density, double temperature);
    void initialize_particles();


};