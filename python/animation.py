from mdmc import mdmc_core as mdmc
import tqdm
import numpy as np
import os
import matplotlib.pyplot as plt
from matplotlib import animation

def _setup_system():
    """Función auxiliar para no repetir la inicialización del sistema en ambas funciones."""
    system = mdmc.System(
        num_particles=1000,
        density=0.1,
        temperature=8.0,
        r_int=1.0,
        r_cut=3.0,
        use_pbc=False,  # Ponlo en True si implementaste las PBC
        use_lj=True
    )
    system.initialize_particles_random()
    system.initialize_velocities()
    
    md_simulation = mdmc.MDSimulation(system, dt=0.001, tau=0.1, r_skin=0.5)
    # Termalizar
    md_simulation.run(100_000)

    return system, md_simulation

def simulate_and_show_realtime(fps=30, steps_per_frame=50, chunks=1000):
    """
    Ejecuta la simulación y la muestra en tiempo real en una ventana interactiva.
    No guarda ningún archivo.
    """
    system, md_simulation = _setup_system()

    # Configuración de la figura
    fig, ax = plt.subplots(figsize=(6, 6))
    scatter = ax.scatter(system.x, system.y, s=15, edgecolor="black", facecolor="tab:blue", alpha=0.8)
    ax.set_xlim(0, system.side_length)
    ax.set_ylim(0, system.side_length)
    ax.set_aspect("equal", adjustable="box")
    
    # Texto dinámico en el título
    title = ax.set_title("Iniciando simulación...")

    pbar = tqdm.tqdm(total=chunks * steps_per_frame, desc="Simulando en tiempo real")

    # Función que se ejecuta en cada frame
    def update(frame):
        md_simulation.run(steps_per_frame)
        pbar.update(steps_per_frame)

        # Actualizar posiciones
        scatter.set_offsets(np.column_stack((system.x, system.y)))
        
        # Calcular energías y actualizar el título
        ep = system.total_potential_energy() / system.num_particles
        ek = system.total_kinetic_energy() / system.num_particles
        title.set_text(f"Paso: {(frame + 1) * steps_per_frame} | E_pot: {ep:.3f} | E_kin: {ek:.3f}")
        
        # Devolver los objetos gráficos modificados (necesario para blit=True)
        return scatter, title

    # FuncAnimation gestiona el bucle temporal automáticamente
    interval = 1000 // fps  # milisegundos entre frames
    ani = animation.FuncAnimation(fig, update, frames=chunks, interval=interval, blit=True, repeat=False)

    plt.tight_layout()
    plt.show()  # Muestra la ventana y detiene el código hasta que se cierre
    pbar.close()

def simulate_and_save_gif(gif_path="results/md_simulation.gif", fps=25, steps_per_frame=50, chunks=1000):
    """
    Ejecuta la simulación en segundo plano y la guarda como GIF.
    No abre ninguna ventana molestando al usuario.
    """
    system, md_simulation = _setup_system()

    # Configuración de la figura
    fig, ax = plt.subplots(figsize=(6, 6))
    scatter = ax.scatter(system.x, system.y, s=15, edgecolor="black", facecolor="tab:blue", alpha=0.8)
    ax.set_xlim(0, system.side_length)
    ax.set_ylim(0, system.side_length)
    ax.set_aspect("equal", adjustable="box")
    title = ax.set_title("Iniciando simulación...")

    # Crear directorios si no existen
    project_root = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
    if not os.path.isabs(gif_path):
        gif_path = os.path.join(project_root, gif_path)
    os.makedirs(os.path.dirname(gif_path), exist_ok=True)

    pbar = tqdm.tqdm(total=chunks * steps_per_frame, desc=f"Renderizando GIF")

    def update(frame):
        md_simulation.run(steps_per_frame)
        pbar.update(steps_per_frame)

        scatter.set_offsets(np.column_stack((system.x, system.y)))
        
        ep = system.total_potential_energy() / system.num_particles
        ek = system.total_kinetic_energy() / system.num_particles
        title.set_text(f"Paso: {(frame + 1) * steps_per_frame} | E_pot: {ep:.3f} | E_kin: {ek:.3f}")
        
        return scatter, title

    # Creamos la animación
    ani = animation.FuncAnimation(fig, update, frames=chunks, blit=True, repeat=False)

    # Guardamos el GIF usando Pillow (mucho más eficiente gestionado desde aquí)
    writer = animation.PillowWriter(fps=fps)
    ani.save(gif_path, writer=writer, dpi=100)

    pbar.close()
    plt.close(fig) # Cierra la figura de fondo para liberar memoria
    print(f"GIF guardado exitosamente en: {os.path.abspath(gif_path)}")


if __name__ == "__main__":
    # ¡Elige la función que quieras probar comentando la otra!
    
    # 1. Ver en pantalla en tiempo real:
    #simulate_and_show_realtime(fps=30, steps_per_frame=50, chunks=1000)
    
    # 2. Guardar archivo sin mostrar nada:
    simulate_and_save_gif(gif_path="results/md_simulation_high_temp_gravity_0.05.gif", fps=30, steps_per_frame=50, chunks=1000)