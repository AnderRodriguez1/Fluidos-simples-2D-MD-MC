#!/bin/bash
# Script definitivo para reproducir todos los resultados y gráficas del proyecto.
# Diseñado para que cualquier miembro del equipo pueda obtener exactamente
# los mismos resultados simplemente ejecutando este archivo.

# Si estás en conda, asegúrate de tener el entorno activado antes de correr esto.
# Ejemplo: conda activate ME_env

mkdir -p results
OUT="results/RESUMEN_DEFINITIVO.txt"
echo "=== RESUMEN TENDENCIAS TERMODINAMICAS ===" > $OUT
echo "" >> $OUT

# Seleccionamos unos 10 valores de N (cuadrados perfectos preferiblemente para la inicialización en 2D)
# para visualizar mejor la tendencia térmica sin unir los puntos mediante líneas.
N_LIST="16,25,36,49,64,81,100,144,196,256"

# Iteramos sobre las distintas densidades del diagrama de fases
for rho in 0.3 0.5 0.7; do
  echo "========== DENSIDAD: $rho ==========" | tee -a $OUT
  tag="DEFINITIVA_rho${rho}"
  outdir="results/rho_${rho}"
  mkdir -p $outdir/npz
  mkdir -p $outdir/plots/g_r
  
  echo "Corriendo simulaciones MC y MD para rho=$rho, N=$N_LIST ..."
  # Usamos 'python' asumiendo que el entorno de Conda o pip está activo
  python python/simulation.py \
    --methods mc,md \
    --N-list $N_LIST \
    --density $rho \
    --equil-steps-mc 3000 --measure-steps-mc 15000 \
    --equil-steps-md 1000 --measure-steps-md 10000 \
    --sample-stride 10 \
    --eta 0.1 --dt 0.001 --tau 0.1 --r-skin 0.5 \
    --tag $tag \
    --output-dir $outdir/npz
  
  echo "Analizando y exportando graficas para rho=$rho..."
  python python/analysis_plots.py \
    --summary $outdir/npz/${tag}_summary.npz \
    --plots-dir $outdir/plots \
    --tag $tag >> $OUT
    
  echo "" >> $OUT
done

echo "=================================================================="
echo "¡Todas las simulaciones y graficos han sido generados con exito!"
echo "Revisa el archivo $OUT y las carpetas dentro de 'results/'"
echo "=================================================================="
