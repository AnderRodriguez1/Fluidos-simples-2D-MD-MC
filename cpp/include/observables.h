// Observables, clase encargada de calcular los observables del sistema, como la densidad y la función de correlación de par g(|x|).

#pragma once
#include "system_2D.h"
#include <vector>
#include <cmath>
// Hay que añadir el calculo de la energia media, la clase system ya tiene system.total_energy(), asi que se puede llamar a eso y luego normalizar
class Observables {
    // Misma explicacón para private/public que en MCSimulation, aunque en este caso, como no hay ningún valor que se pueda 
    // modificar, no hay ningún setter, solo getters.
    private:
    System& system; // Referencia al sistema para acceder a sus datos

    double delta_x; // Anchura de la discretización del sistema
    double delta_r; // Anchura de bin para la correlacion de pares g(r)
    double L; // Longitud del sistema, se obtiene de los parametros del sistema
    int M_x, M_y; // Número de celdas en la discretización, se calcula a partir de L y delta_x
    int M_g; // Numero de bins para g(r)
    std::vector<double> b_vector; // Vector b para el calculo de la densidad
    std::vector<double> g_vector; // Histograma acumulado para g(r)
    int num_mc_steps; // Contador de pasos de Monte Carlo para normalizar el vector b
    double potential_energy_sum; // Suma acumulada de la energia potencial
    double kinetic_energy_sum; // Suma acumulada de la energia cinetica
    double total_energy_sum; // Suma acumulada de la energia total
    double total_energy_sq_sum; // Suma acumulada de E^2 para la dispersion
    int num_energy_samples; // Numero de muestras de energia acumuladas
    double potential_energy_sq_sum; // Suma acumulada de la energia potencial al cuadrado, para calcular la dispersion de la energia potencial

    bool use_pbc; // Indica si usar condiciones de frontera periódicas, se obtiene del sistema

    int tracked_particle_index; // Indice de la partícula a rastrear para ver la distribucion de velocidad

    std::vector<double> tracked_vx_history; // Historial de velocidades x de la partícula rastreada
    std::vector<double> tracked_vy_history; // Historial de velocidades y de la partícula rastreada
    std::vector<double> tracked_speed_history; // Historial de velocidades de la partícula rastreada

    bool all_velocities_measured_once; // Indica si se han medido las velocidades de todas las partículas al menos una vez, para poder calcular la distribución de velocidades
    std::vector<double> all_vx_once;
    std::vector<double> all_vy_once;
    std::vector<double> all_speed_once;

    std::vector<double> trajectory_x_history; // Historial de posiciones x de la partícula rastreada para ver la trayectoria
    std::vector<double> trajectory_y_history;

    public:
    // Constructor, se le pasa el sistema, la anchura de la discretización para la densidad, y la anchura del bin para g(r) 
    // (opcional, por defecto 0.1)
    Observables(System& system, double delta_x, double delta_r = 0.1); 
    double get_delta_x() const { return delta_x; } // Getter para delta_x
    double get_delta_r() const { return delta_r; } // Getter para delta_r
    int get_M_x() const { return M_x; } // Getter para M_x
    int get_M_y() const { return M_y; } // Getter para M_y

    int get_M_g() const { return M_g; } // Getter para M_g
    std::vector<double> get_b_vector() const { return b_vector; } // Getter para b_vector
    int get_num_energy_samples() const { return num_energy_samples; } // Getter del numero de muestras de energia

    void accumulate(const std::vector<double>& x_vector, const std::vector<double>& y_vector, int trajectory_particle_index = -1); // Acumula usando posiciones 2D
    std::vector<double> get_density(); // Devuelve la densidad
    std::vector<double> get_g_r(); // Devuelve la funcion de correlacion de pares g(r)
    std::vector<double> get_x_values(); // Centros de celda para n(x)
    std::vector<double> get_y_values(); // Centros de celda para n(y), aunque para un sistema cuadrado, son iguales a los de x
    std::vector<double> get_r_values(); // Centros de bin para g(r)

    int get_tracked_particle_index() const { return tracked_particle_index; }
    std::vector<double> get_tracked_vx_history() const { return tracked_vx_history; }
    std::vector<double> get_tracked_vy_history() const { return tracked_vy_history; }
    std::vector<double> get_tracked_speed_history() const { return tracked_speed_history; }

    void measure_all_velocities_once();
    bool get_all_velocities_measured_once() const { return all_velocities_measured_once; }
    std::vector<double> get_all_vx_once() const { return all_vx_once; }
    std::vector<double> get_all_vy_once() const { return all_vy_once; }
    std::vector<double> get_all_speed_once() const { return all_speed_once; }

    std::vector<double> get_trajectory_x_history() const { return trajectory_x_history; }
    std::vector<double> get_trajectory_y_history() const { return trajectory_y_history; }

    double get_mean_potential_energy(); // Energia potencial media
    double get_potential_energy_dispersion(); // Desviacion tipica de la energia potencial
    double get_mean_kinetic_energy(); // Energia cinetica media
    double get_mean_total_energy(); // Energia total media
    double get_energy_dispersion(); // Desviacion tipica de la energia total

};