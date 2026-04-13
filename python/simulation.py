from pathlib import Path
import argparse
import numpy as np

from mdmc import mdmc_core as mdmc


def _run_mc_case(
    num_particles,
    density,
    temperature,
    seed,
    eta,
    equil_steps,
    measure_steps,
    sample_stride,
    delta_x,
    delta_r,
):
    system = mdmc.System(
        num_particles=num_particles,
        density=density,
        temperature=temperature,
        seed=seed,
    )
    system.initialize_particles_random()

    simulation = mdmc.MCSimulation(system, eta=eta, seed=seed + 1)

    for _ in range(equil_steps):
        simulation.mc_step()
        simulation.adjust_eta()

    obs = mdmc.Observables(system, delta_x=delta_x, delta_r=delta_r)

    num_blocks = max(1, measure_steps // sample_stride)
    for _ in range(num_blocks):
        for _ in range(sample_stride):
            simulation.mc_step()
        obs.accumulate(system.x, system.y)

    return {
        "method": "mc",
        "N": num_particles,
        "side_length": system.side_length,
        "rho": density,
        "temperature": temperature,
        "x": np.array(obs.get_x_values(), dtype=float),
        "density_profile": np.array(obs.get_density(), dtype=float),
        "r": np.array(obs.get_r_values(), dtype=float),
        "g_r": np.array(obs.get_g_r(), dtype=float),
        "mean_potential_energy": float(obs.get_mean_potential_energy()),
        "mean_kinetic_energy": float(obs.get_mean_kinetic_energy()),
        "mean_total_energy": float(obs.get_mean_total_energy()),
        "energy_dispersion": float(obs.get_energy_dispersion()),
        "acceptance_rate": float(simulation.acceptance_rate),
        "eta_final": float(simulation.eta),
    }


def _run_md_case(
    num_particles,
    density,
    temperature,
    seed,
    dt,
    tau,
    r_skin,
    equil_steps,
    measure_steps,
    sample_stride,
    delta_x,
    delta_r,
):
    system = mdmc.System(
        num_particles=num_particles,
        density=density,
        temperature=temperature,
        seed=seed,
    )
    system.initialize_particles_random()
    system.initialize_velocities()

    simulation = mdmc.MDSimulation(system, dt=dt, tau=tau, r_skin=r_skin)
    simulation.run(equil_steps)

    obs = mdmc.Observables(system, delta_x=delta_x, delta_r=delta_r)

    num_blocks = max(1, measure_steps // sample_stride)
    for _ in range(num_blocks):
        simulation.run(sample_stride)
        obs.accumulate(system.x, system.y)

    return {
        "method": "md",
        "N": num_particles,
        "side_length": system.side_length,
        "rho": density,
        "temperature": temperature,
        "x": np.array(obs.get_x_values(), dtype=float),
        "density_profile": np.array(obs.get_density(), dtype=float),
        "r": np.array(obs.get_r_values(), dtype=float),
        "g_r": np.array(obs.get_g_r(), dtype=float),
        "mean_potential_energy": float(obs.get_mean_potential_energy()),
        "mean_kinetic_energy": float(obs.get_mean_kinetic_energy()),
        "mean_total_energy": float(obs.get_mean_total_energy()),
        "energy_dispersion": float(obs.get_energy_dispersion()),
        "acceptance_rate": np.nan,
        "eta_final": np.nan,
    }


def _save_case(case_result, output_dir, tag):
    output_dir.mkdir(parents=True, exist_ok=True)
    method = case_result["method"]
    n_particles = case_result["N"]
    out_file = output_dir / f"{tag}_{method}_N{n_particles}.npz"

    np.savez(
        out_file,
        method=method,
        N=case_result["N"],
        side_length=case_result["side_length"],
        rho=case_result["rho"],
        temperature=case_result["temperature"],
        x=case_result["x"],
        density_profile=case_result["density_profile"],
        r=case_result["r"],
        g_r=case_result["g_r"],
        mean_potential_energy=case_result["mean_potential_energy"],
        mean_kinetic_energy=case_result["mean_kinetic_energy"],
        mean_total_energy=case_result["mean_total_energy"],
        energy_dispersion=case_result["energy_dispersion"],
        acceptance_rate=case_result["acceptance_rate"],
        eta_final=case_result["eta_final"],
    )
    return out_file


def _parse_n_list(raw_n):
    return [int(token.strip()) for token in raw_n.split(",") if token.strip()]


def _build_parser():
    parser = argparse.ArgumentParser(
        description="Campana MC/MD con guardado de observables extendidos."
    )

    parser.add_argument("--methods", type=str, default="mc,md", help="Metodos: mc, md o ambos separados por coma.")
    parser.add_argument("--N-list", type=str, default="64,100,144", help="Lista de N separada por comas.")
    parser.add_argument("--density", type=float, default=0.7)
    parser.add_argument("--temperature", type=float, default=1.0)
    parser.add_argument("--seed", type=int, default=12345)

    parser.add_argument("--equil-steps-mc", type=int, default=5000)
    parser.add_argument("--measure-steps-mc", type=int, default=20000)
    parser.add_argument("--eta", type=float, default=0.1)

    parser.add_argument("--equil-steps-md", type=int, default=2000)
    parser.add_argument("--measure-steps-md", type=int, default=20000)
    parser.add_argument("--dt", type=float, default=0.001)
    parser.add_argument("--tau", type=float, default=0.1)
    parser.add_argument("--r-skin", type=float, default=0.5)

    parser.add_argument("--sample-stride", type=int, default=10)
    parser.add_argument("--delta-x", type=float, default=0.1)
    parser.add_argument("--delta-r", type=float, default=0.05)

    parser.add_argument("--tag", type=str, default="campaign")
    parser.add_argument("--output-dir", type=str, default="results")

    return parser


def main():
    parser = _build_parser()
    args = parser.parse_args()

    methods = {m.strip().lower() for m in args.methods.split(",") if m.strip()}
    n_values = _parse_n_list(args.N_list)

    output_dir = Path(args.output_dir)

    summary_rows = []

    for idx_n, n_particles in enumerate(n_values):
        if "mc" in methods:
            mc_result = _run_mc_case(
                num_particles=n_particles,
                density=args.density,
                temperature=args.temperature,
                seed=args.seed + 1000 * idx_n + 10,
                eta=args.eta,
                equil_steps=args.equil_steps_mc,
                measure_steps=args.measure_steps_mc,
                sample_stride=args.sample_stride,
                delta_x=args.delta_x,
                delta_r=args.delta_r,
            )
            mc_file = _save_case(mc_result, output_dir=output_dir, tag=args.tag)
            summary_rows.append(("mc", n_particles, mc_result["mean_total_energy"], mc_result["energy_dispersion"], str(mc_file)))
            print(f"[MC] N={n_particles} -> {mc_file}")

        if "md" in methods:
            md_result = _run_md_case(
                num_particles=n_particles,
                density=args.density,
                temperature=args.temperature,
                seed=args.seed + 1000 * idx_n + 20,
                dt=args.dt,
                tau=args.tau,
                r_skin=args.r_skin,
                equil_steps=args.equil_steps_md,
                measure_steps=args.measure_steps_md,
                sample_stride=args.sample_stride,
                delta_x=args.delta_x,
                delta_r=args.delta_r,
            )
            md_file = _save_case(md_result, output_dir=output_dir, tag=args.tag)
            summary_rows.append(("md", n_particles, md_result["mean_total_energy"], md_result["energy_dispersion"], str(md_file)))
            print(f"[MD] N={n_particles} -> {md_file}")

    summary_file = output_dir / f"{args.tag}_summary.npz"
    np.savez(
        summary_file,
        methods=np.array([row[0] for row in summary_rows], dtype=object),
        N=np.array([row[1] for row in summary_rows], dtype=int),
        mean_total_energy=np.array([row[2] for row in summary_rows], dtype=float),
        energy_dispersion=np.array([row[3] for row in summary_rows], dtype=float),
        files=np.array([row[4] for row in summary_rows], dtype=object),
        density=np.array([args.density], dtype=float),
        temperature=np.array([args.temperature], dtype=float),
    )
    print(f"Resumen guardado en: {summary_file}")


if __name__ == "__main__":
    main()
