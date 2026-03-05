#include <pybind11/pybind11.h>
#include <pybind11/stl.h>       // Convierte automaticamente vector<> <-> list de Python
#include "particle.h"
#include <vector>
#include <cmath>
#include <numeric>

namespace py = pybind11;

// --- Registro del modulo pybind11 ---

PYBIND11_MODULE(mdmc_core, m) {
    m.doc() = "MDMC: Modulo C++ para simulaciones de Mecanica Estadistica";

    // Funciones
    m.def("dot_product", &dot_product, "Producto escalar de dos vectores",
          py::arg("a"), py::arg("b"));

    m.def("distance_pbc", &distance_pbc,
          "Distancia entre dos puntos 2D con condiciones duras de contorno",
          py::arg("r1"), py::arg("r2"));

    // Clase Particle
    py::class_<Particle>(m, "Particle")
        .def(py::init<double>(), py::arg("mass") = 1.0)
        .def_readwrite("x", &Particle::x)
        .def_readwrite("y", &Particle::y)
        .def_readwrite("vx", &Particle::vx)
        .def_readwrite("vy", &Particle::vy)
        .def_readwrite("mass", &Particle::mass)
        .def("kinetic_energy", &Particle::kinetic_energy,
             "Calcula la energia cinetica: 0.5 * m * v^2")
        .def("__repr__", &Particle::repr);

    m.def("total_kinetic_energy", &total_kinetic_energy,
          "Energia cinetica total de una lista de particulas",
          py::arg("particles"));
}
