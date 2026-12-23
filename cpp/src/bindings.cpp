// bindings.cpp
// Este archivo se encarga de definir las funciones y clases que se van a exponer a python usando pybind11. Por ejemplo, la clase system (y
// las demas) se define en system.h y se implementa en system.cpp, pero aqui se "define" su version de python, es decir, se le dice a
// pybind11 que queremos que la clase sea accesible desde python, y que sus atributos y funciones miembro sean accesibles tambien.
// Es como un puente entre el codigo C++ y el codigo Python.

// Para definir una clase o una funcion que se va a exponer a python, se utiliza la sintaxis de pybind11, que es bastante sencilla.
// Por ejemplo, para definir la clase System, se hace lo siguiente:
// Con py::class_<System>(m, "System") se le dice a pybind11 que queremos definir una clase llamada System en el modulo m
// (que es el modulo que estamos definiendo, en este caso mdmc_core). Luego, con .def(py::init<int, double, double>())
// se le dice a pybind11 que queremos que la clase tenga un constructor que reciba un int y dos doubles (que son los
// parametros del constructor de la clase System). Luego, con .def_readonly("num_particles", &System::num_particles)
// se le dice a pybind11 que queremos que el atributo num_particles de la clase System sea accesible desde python como
// un atributo de solo lectura. Y asi sucesivamente para el resto de atributos y funciones miembro de la clase System.
// Para definir una funcion externa a una clase, se usa m.def("nombre_funcion", &funcion, "docstring de la funcion")
// en vez de la tabulacion y .def() que se usa para las clases.

// Se usa def_readonly para las variables de la clase porque lo que interesa es que python solo observe los valores,
// pero no los modifique, eso se hace en el codigo C++.

#include "mc_simulation.h"
#include "md_simulation.h"
#include "observables.h"
#include "system_2D.h"
#include <cmath>
#include <numeric>
#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h> // Convierte automaticamente vector<> <-> list de Python
#include <vector>

namespace py = pybind11;

PYBIND11_MODULE(mdmc_core, m) {
    m.doc() = "MDMC: Modulo C++ para simulaciones de Mecanica Estadistica";

    // Registro de la clase System
    py::class_<System>(m, "System", "Clase que representa el sistema de partículas")
        .def(py::init<int, double, double, unsigned int, double, double, bool, bool>(), "Constructor de System",
             py::arg("num_particles"), py::arg("density"), py::arg("temperature"), py::arg("seed") = std::random_device{}(), py::arg("r_int") = 1.0, py::arg("r_cut") = 2.5, py::arg("use_pbc") = false, py::arg("use_lj") = false)
        .def_property_readonly("num_particles", &System::get_num_particles, "Número de partículas en el sistema")
        .def_property_readonly("side_length", &System::get_side_length, "Longitud del lado del sistema")
        .def_property_readonly("density", &System::get_density, "Densidad del sistema")
        .def_property_readonly("temperature", &System::get_temperature, "Temperatura del sistema")
        .def_property_readonly("use_pbc", &System::get_use_pbc, "Indica si se usan condiciones de frontera periódicas")
        .def_property_readonly("use_lj", &System::get_use_lj, "Indica si se usa el potencial de Lennard-Jones")
        .def_property_readonly("x", &System::get_x, "Posiciones x de las partículas")
        .def_property_readonly("y", &System::get_y, "Posiciones y de las partículas")
        .def_property_readonly("vx", &System::get_vx, "Velocidades x de las partículas")
        .def_property_readonly("vy", &System::get_vy, "Velocidades y de las partículas")
        .def_property_readonly("x_np", [](System &s) {
          auto& x = s.get_x_ref();
          return py::array_t<double>(
              { static_cast<py::ssize_t>(x.size()) },
              { static_cast<py::ssize_t>(sizeof(double)) },
              x.data(),
              py::cast(&s)
          ); }, "Vista NumPy sin copia de x")
        .def_property_readonly("y_np", [](System &s) {
          auto& y = s.get_y_ref();
          return py::array_t<double>(
              { static_cast<py::ssize_t>(y.size()) },
              { static_cast<py::ssize_t>(sizeof(double)) },
              y.data(),
              py::cast(&s)
          ); }, "Vista NumPy sin copia de y")
        .def_property_readonly("vx_np", [](System &s) {
          auto& vx = s.get_vx_ref();
          return py::array_t<double>(
              { static_cast<py::ssize_t>(vx.size()) },
              { static_cast<py::ssize_t>(sizeof(double)) },
              vx.data(),
              py::cast(&s)
          ); }, "Vista NumPy sin copia de vx")
        .def_property_readonly("vy_np", [](System &s) {
          auto& vy = s.get_vy_ref();
          return py::array_t<double>(
              { static_cast<py::ssize_t>(vy.size()) },
              { static_cast<py::ssize_t>(sizeof(double)) },
              vy.data(),
              py::cast(&s)
          ); }, "Vista NumPy sin copia de vy")
        .def_property_readonly("r_int", &System::get_r_int, "Radio de interacción, que se puede usar para definir el umbral de solapamiento en la inicialización aleatoria de partículas")
        .def_property_readonly("r_cut", &System::get_r_cut, "Radio de corte para calcular las fuerzas entre partículas")
        .def("initialize_particles", &System::initialize_particles, "Inicializa las posiciones de las partículas")
        .def("initialize_particles_random", &System::initialize_particles_random, "Inicializa las posiciones de las partículas aleatoriamente, asegurando que no se solapen")
        .def("initialize_velocities", &System::initialize_velocities, "Inicializa las velocidades de las partículas con una distribución de Maxwell-Boltzmann")
        .def("set_x", &System::set_x, "Establece la posición x de la partícula i", py::arg("i"), py::arg("new_x"))
        .def("set_y", &System::set_y, "Establece la posición y de la partícula i", py::arg("i"), py::arg("new_y"))
        .def("set_vx", &System::set_vx, "Establece la velocidad x de la partícula i", py::arg("i"), py::arg("new_vx"))
        .def("set_vy", &System::set_vy, "Establece la velocidad y de la partícula i", py::arg("i"), py::arg("new_vy"))
        .def("set_density", &System::set_density, "Establece la densidad del sistema", py::arg("new_density"))
        .def("pair_potential_energy", &System::pair_potential_energy, "Calcula la energía de interacción entre dos partículas", py::arg("distance_squared"))
        .def("compute_kinetic_energy", &System::compute_kinetic_energy, "Calcula la energía cinética de la partícula i", py::arg("i"))
        .def("total_potential_energy", &System::total_potential_energy, "Calcula la energía total del sistema")
        .def("total_kinetic_energy", &System::total_kinetic_energy, "Calcula la energía cinética total del sistema");

    py::class_<MCSimulation>(m, "MCSimulation", "Clase encargada de la simulacion de Monte Carlo")
        .def(py::init<System &, double, unsigned int>(), "Constructor de MCSimulation",
             py::arg("system"), py::arg("eta"), py::arg("seed") = std::random_device{}())
        .def("mc_step", &MCSimulation::mc_step, "Realiza un paso de Monte Carlo")
        .def("adjust_eta", &MCSimulation::adjust_eta, "Ajusta el valor de eta",
             py::arg("target_acceptance_rate") = 0.5)
        .def("run", &MCSimulation::run, "Corre la simulación por un número dado de pasos",
             py::arg("steps"), py::arg("obs") = nullptr)
        .def_property_readonly("eta", &MCSimulation::get_eta, "Valor de eta")
        .def_property_readonly("acceptance_rate", &MCSimulation::get_acceptance_rate, "Tasa de aceptación del último paso Monte Carlo")
        .def_property_readonly("total_moves", &MCSimulation::get_total_moves, "Movimientos totales realizados");

    py::class_<MDSimulation>(m, "MDSimulation", "Clase encargada de la simulacion de Dinamica Molecular")
        .def(py::init<System &, double, double, double>(), "Constructor de MDSimulation",
             py::arg("system"), py::arg("dt"), py::arg("tau"), py::arg("r_skin") = 0.3)
        .def("md_step", &MDSimulation::md_step, "Realiza un paso de dinámica molecular")
        .def("run", &MDSimulation::run, "Corre la simulación por un número dado de pasos",
             py::arg("steps"), py::arg("obs") = nullptr)
        .def_property_readonly("dt", &MDSimulation::get_dt, "Valor del paso de tiempo dt")
        .def_property_readonly("tau", &MDSimulation::get_tau, "Valor del tiempo de relajación tau del termostato de Berendsen")
        .def_property_readonly("r_skin", &MDSimulation::get_r_skin, "Valor del radio de la piel r_skin para la lista de vecinos");

    py::class_<Observables>(m, "Observables", "Clase encargada de los observables a medir")
        .def(py::init<System &, double, double>(), "Constructor de Observables",
             py::arg("system"), py::arg("delta_x"), py::arg("delta_r") = 0.1)
        .def("accumulate", &Observables::accumulate, "Acumula los observables a partir de las posiciones x_vector e y_vector de las partículas en un paso Monte Carlo",
             py::arg("x_vector"), py::arg("y_vector"), py::arg("trajectory_particle_index") = -1)
        .def("get_density", &Observables::get_density, "Calcula la densidad por celda M_i -> n(x)")
        .def("get_g_r", &Observables::get_g_r, "Calcula la funcion de correlacion de pares g(r)")
        .def("get_x_values", &Observables::get_x_values, "Centros de celda para la densidad n(x)")
        .def("get_y_values", &Observables::get_y_values, "Centros de celda para la densidad n(y)")
        .def("get_r_values", &Observables::get_r_values, "Centros de bin para g(r)")
        .def("get_mean_potential_energy", &Observables::get_mean_potential_energy, "Energia potencial media")
        .def("get_potential_energy_dispersion", &Observables::get_potential_energy_dispersion, "Dispersion de la energia potencial")
        .def("get_mean_kinetic_energy", &Observables::get_mean_kinetic_energy, "Energia cinetica media")
        .def("get_mean_total_energy", &Observables::get_mean_total_energy, "Energia total media")
        .def("get_energy_dispersion", &Observables::get_energy_dispersion, "Dispersion de la energia total")
        .def_property_readonly("delta_x", &Observables::get_delta_x, "Valor de delta_x")
        .def_property_readonly("delta_r", &Observables::get_delta_r, "Valor de delta_r")
        .def_property_readonly("M_x", &Observables::get_M_x, "Valor de M_x")
        .def_property_readonly("M_y", &Observables::get_M_y, "Valor de M_y")
        .def_property_readonly("M_g", &Observables::get_M_g, "Valor de M_g")
        .def_property_readonly("num_energy_samples", &Observables::get_num_energy_samples, "Numero de muestras de energia acumuladas")
        .def_property_readonly("b_vector", &Observables::get_b_vector, "Valor del vector b")
        .def("measure_all_velocities_once", &Observables::measure_all_velocities_once,
             "Mide una sola vez velocidades de todas las partículas")
        .def("get_tracked_vx_history", &Observables::get_tracked_vx_history)
        .def("get_tracked_vy_history", &Observables::get_tracked_vy_history)
        .def("get_tracked_speed_history", &Observables::get_tracked_speed_history)
        .def("get_all_vx_once", &Observables::get_all_vx_once)
        .def("get_all_vy_once", &Observables::get_all_vy_once)
        .def("get_all_speed_once", &Observables::get_all_speed_once)
        .def("get_trajectory_x_history", &Observables::get_trajectory_x_history)
        .def("get_trajectory_y_history", &Observables::get_trajectory_y_history)
        .def_property_readonly("tracked_particle_index", &Observables::get_tracked_particle_index)
        .def_property_readonly("all_velocities_measured_once", &Observables::get_all_velocities_measured_once);
}
