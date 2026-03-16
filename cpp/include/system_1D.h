// System, clase encargada de guardar la información del sistema, como el número de partículas, la longitud de la caja, 
// la densidad, la temperatura, y las posiciones y velocidades de las partículas. También se encarga de inicializar 
// las posiciones y velocidades de las partículas.

#pragma once
#include <vector>
#include <stdexcept>

class System{
    // Misma descripción para private/public que en MCSimulation
    private:
    int num_particles; // Numero de partículas
    int num_particles_w_walls; // Para incluir las paredes, es decir, el numero de particulas + 2
    double length; // Longitud del sistema, length = num_particles / density, se calcula a partir del número de partículas y la densidad
    double density; // Densidad inicial del sistema
    double temperature; // Temperatura del sistema, para la entrega será 1 asi que da igual

    // Esto son las posiciones de las particulas. Es un vector de tamaño num_particles, donde cada indice corresponde a una
    // particula, entonces x[i] es la posicion x de la particula i.

    std::vector<double> x; // Posiciones x de las partículas
   

    public:
    // Constructor, se le pasa el número de partículas, la densidad, y la temperatura. A partir de esto se calcula la longitud 
    // del sistema, y se inicializan las posiciones y velocidades de las partículas.
    System(int num_particles, double density, double temperature); 

    int get_num_particles() const { return num_particles; } // Getter para el número de partículas
    int get_num_particles_w_walls() const { return num_particles_w_walls; } // Getter para el número de partículas incluyendo las paredes
    double get_length() const { return length; } // Getter para la longitud del sistema
    double get_density() const { return density; } // Getter para la densidad
    double get_temperature() const { return temperature; } // Getter para la temperatura
    const std::vector<double>& get_x() const { return x; } // Getter para las posiciones x de las partículas
    void set_density(double new_density); // Setter para la densidad, también actualiza la longitud del sistema al cambiar la densidad
    void set_x(int i, double new_x); // Setter para la posición x de la partícula i

    // Incializa las posiciones de las particulas equispaciadas, con la primera y última partícula en los extremos de la caja (paredes)
    void initialize_particles(); 

};