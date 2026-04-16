// System, clase encargada de guardar la información del sistema, como el número de partículas, la longitud de la caja, 
// la densidad, la temperatura, y las posiciones y velocidades de las partículas. También se encarga de inicializar 
// las posiciones y velocidades de las partículas.

#pragma once
#include <vector>
#include <stdexcept>
#include <random>

class System{
    // Misma descripción para private/public que en MCSimulation
    private:
    int num_particles; // Numero de partículas
    double side_length; // Longitud del sistema, length = num_particles / density, se calcula a partir del número de partículas y la densidad
    double density; // Densidad inicial del sistema
    double temperature; // Temperatura del sistema, para la entrega será 1 asi que da igual
    unsigned int seed; // Semilla para generar numeros aleatorios

    // Esto son las posiciones de las particulas. Es un vector de tamaño num_particles, donde cada indice corresponde a una
    // particula, entonces x[i] es la posicion x de la particula i.

    std::vector<double> x; // Posiciones x de las partículas
    std::vector<double> y;
    std::vector<double> vx;
    std::vector<double> vy;

    std::mt19937 rng; // Generador de números aleatorios
    std::uniform_real_distribution<double> uniform_dist; // Distribución uniforme para inicializar posiciones aleatorias

    double r_int; // Radio de interaccion
    double r_cut; // Radio de corte para calcular las fuerzas entre partículas

    bool use_pbc; // Indica si usar condiciones de frontera periódicas, si False, paredes

    bool use_lj; // Indica el uso del potencial de Lennard-Jones, si False, potencial solo repulsivo 1/r^6
   

    public:
    // Constructor, se le pasa el número de partículas, la densidad, y la temperatura. A partir de esto se calcula la longitud 
    // del sistema, y se inicializan las posiciones y velocidades de las partículas.
    System(int num_particles, double density, double temperature, unsigned int seed = std::random_device{}(),
           double r_int = 1.0, double r_cut = 2.5, bool use_pbc = false, bool use_lj = false); 

    int get_num_particles() const { return num_particles; } // Getter para el número de partículas
    double get_side_length() const { return side_length; } // Getter para la longitud del sistema
    double get_density() const { return density; } // Getter para la densidad
    double get_temperature() const { return temperature; } // Getter para la temperatura
    const std::vector<double>& get_x() const { return x; } // Getter para las posiciones x de las partículas
    const std::vector<double>& get_y() const { return y; } // Getter para las posiciones y de las partículas
    const std::vector<double>& get_vx() const { return vx; } // Getter para las velocidades x de las partículas
    const std::vector<double>& get_vy() const { return vy; } // Getter para las velocidades y de las partículas
    const double get_r_int() const { return r_int; } // Getter para el radio de interacción, que se puede usar para definir el umbral de solapamiento en la inicialización aleatoria de partículas
    const double get_r_cut() const { return r_cut; } // Getter para el radio de corte 

    void set_density(double new_density); // Setter para la densidad, también actualiza la longitud del sistema al cambiar la densidad
    void set_x(int i, double new_x); // Setter para la posición x de la partícula i
    void set_y(int i, double new_y); // Setter para la posición y de la partícula i
    void set_vx(int i, double new_vx); // Setter para la velocidad x de la partícula i
    void set_vy(int i, double new_vy); // Setter para la velocidad y de la partícula i

    // Incializa las posiciones de las particulas equispaciadas, con la primera y última partícula en los extremos de la caja (paredes)
    void initialize_particles();

    // Inicializa las particulas aleatoriamente para dinamica molecular (asegurando no solapar)
    void initialize_particles_random();

    void initialize_velocities(); // Inicializa las velocidades de las partículas con una MB

    // Potencial entre dos particulas
    double pair_potential_energy(double distance_squared) const; 

    // Energia cinetica de la particula i
    double compute_kinetic_energy(int i) const;

    // Energia potencial total del sistema
    double total_potential_energy() const;
    
    // Energia cinetica total del sistema
    double total_kinetic_energy() const;

    // Extras para MD
    std::vector<double>& get_x_ref() { return x; }
    std::vector<double>& get_y_ref() { return y; }
    std::vector<double>& get_vx_ref() { return vx; }
    std::vector<double>& get_vy_ref() { return vy; }

    bool get_use_pbc() const { return use_pbc; } // Getter para saber si se usan condiciones de frontera periódicas

    bool get_use_lj() const { return use_lj; } // Getter para saber si se usa el potencial de Lennard-Jones

};