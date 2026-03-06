#pragma once
#include <vector>

class System{
    public:
    int num_particles;
    double side_length; // Tamaño de la caja, se supone que es cuadrada asi que solo L
    double density; // Densidad del sistema, density = num_particles / (side_length^2)
    double temperature; // Temperatura del sistema

    // Esto son las posiciones de las particulas y sus velocidades. Son vectores de tamaño num_particles, donde cada indice corresponde a una
    // particula, entonces x[i] es la posicion x de la particula i, y[i] es la posicion y de la particula i, vx[i] es la velocidad x de la
    // particula i, y vy[i] es la velocidad y de la particula i. Al principio pensaba que sería mejor hacer una clase "Particle" y tener un 
    // vectore de Particles, pero habiendolo comentado con gemini, me dice que es mejor tener un Structure of Arrays (SoA) en vez de un Array of 
    // of Structures (AoS). Al parecer esto permite un mejor acceso a la memoria, ya que asi, si cargas x[i], tambien cargas el resto de 
    // posiciones, que es lo que vas a usar para calcular las cosas, en cambio, al revés, cuando cargases x[i], cargarias tambien sus  
    // velocidades, que no vas a usar, entoces estarías metiendo basura. También se supone que las CPU estan optimizadas para calculos 
    // repetitivos o algo asi, pero vaya, que se ponen como 4 vectores y ya.

    std::vector<double> x; // Posiciones x de las partículas
    std::vector<double> y; // Posiciones y de las partículas
    std::vector<double> vx; // Velocidades x de las partículas
    std::vector<double> vy; // Velocidades y de las partículas

    System(int num_particles, double side_length, double temperature);
    void initialize_particles();


};