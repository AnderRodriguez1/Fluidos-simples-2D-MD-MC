# Proyecto Mecánica Estadística

Simulación de fluidos en 2D en los colectivos Canónico (Monte Carlo) y Microcanónico (Dinámica Molecular), con condiciones de contorno de paredes duras reflectantes. 
Se estiman observables estructurales, termodinámicos y se estudian las fluctuaciones del sistema para la verificación de condiciones de equilibrio y la función de distribución radial finita.

## Cómo Reproducir los Resultados (Para tu compañero)

Se ha creado un script automatizado que lanza todas las simulaciones a múltiples densidades ($\rho \in \{0.3, 0.5, 0.7\}$) y tamaños de sistema ($N \in \{36, 100, 196, 256\}$) para obtener gráficos sólidos y reproducibles de $g(r)$, tiempos de correlación, fluctuaciones y energías promedio.

### Pasos:

1. **Asegúrate de tener el entorno activado** donde están instalados Numpy, Matplotlib (y Pybind11 si debes recompilar `C++`).
   ```bash
   conda activate ME_env
   ```

2. **(Opcional) Compilar el motor C++ si es necesario:**
   ```bash
   cd cpp/build
   cmake .. -DCMAKE_BUILD_TYPE=Release
   make -j
   cd ../..
   ```

3. **Lanzar la batería de ensayos definitiva:**
   Desde la raíz del proyecto, simplemente ejecuta:
   ```bash
   bash run_experiments.sh
   ```
   > Este script llamará a `simulation.py` para correr todos los casos y automáticamente a `analysis_plots.py` para dibujar los resultados.
   
4. **Ver las gráficas finales:**
   Entra en la carpeta `results/`. 
   Tendrás un resumen global en `RESUMEN_DEFINITIVO.txt` y múltiples subcarpetas (por ejemplo: `DEFINITIVA_rho0.3/plots/`), donde verás reflejadas la dependencia de N para las colas de las g(r) y la convergencia de la energía y sus dispersores.

¡Y ya está! El código iterará por todo el sistema y generará exactamente los mismos archivos para ambos.
