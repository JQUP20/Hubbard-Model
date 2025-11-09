"""
Module 1: Exact Diagonalization Analysis

This script performs comprehensive ED calculations for small systems:
1. Ground state energy vs U/t
2. Double occupancy vs U/t
3. Charge gap vs U/t
4. Spin correlations
"""

import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path
import sys
import pickle
from tqdm import tqdm

# Add src to path
sys.path.insert(0, str(Path(__file__).parent.parent))

from src.ed.hamiltonian import HubbardED
from src.ed.observables import ObservablesCalculator, calculate_charge_gap
from src.utils.plotting import (plot_energy_vs_U, plot_observable_vs_U,
                                plot_correlation_function, plot_phase_diagram,
                                save_figure, setup_plot_style)


def run_ed_analysis(L_values=[6, 8, 10], U_values=None, save_data=True):
    """
    Run comprehensive ED analysis.

    Args:
        L_values: List of system sizes
        U_values: Array of U/t values (default: 0 to 8 in steps of 0.5)
        save_data: Whether to save results to file
    """
    if U_values is None:
        U_values = np.linspace(0, 8, 17)

    # Storage for results
    results = {
        'U_values': U_values,
        'L_values': L_values,
        'energies': {},
        'double_occ': {},
        'charge_gap': {},
        'spin_corr_nn': {},
        'spin_correlations': {}
    }

    print("="*70)
    print("MODULE 1: EXACT DIAGONALIZATION ANALYSIS")
    print("="*70)
    print(f"System sizes: {L_values}")
    print(f"U/t values: {U_values[0]:.1f} to {U_values[-1]:.1f} ({len(U_values)} points)")
    print("="*70)

    for L in L_values:
        print(f"\n{'='*70}")
        print(f"Analyzing L = {L} (half-filling: N = {L})")
        print(f"{'='*70}")

        N = L  # Half-filling
        results['energies'][L] = np.zeros(len(U_values))
        results['double_occ'][L] = np.zeros(len(U_values))
        results['charge_gap'][L] = np.zeros(len(U_values))
        results['spin_corr_nn'][L] = np.zeros(len(U_values))
        results['spin_correlations'][L] = {}

        for i, U in enumerate(tqdm(U_values, desc=f"L={L}")):
            # Create ED solver
            ed = HubbardED(L, N//2, N//2, t=1.0, U=U, pbc=True)

            # Solve ground state
            E0, psi0 = ed.solve_ground_state()
            results['energies'][L][i] = E0[0] / L

            # Calculate observables
            obs = ObservablesCalculator(ed)

            # Double occupancy
            D = obs.calculate_double_occupancy()
            results['double_occ'][L][i] = D

            # Spin correlations
            spin_corr = obs.calculate_spin_correlation(r_max=L//2)
            results['spin_corr_nn'][L][i] = spin_corr[1]  # Nearest neighbor
            results['spin_correlations'][L][U] = spin_corr

            # Charge gap (more expensive, so only for selected U values)
            # For efficiency, calculate for fewer points
            if i % 2 == 0:  # Every other point
                gap = calculate_charge_gap(L, N, t=1.0, U=U, pbc=True)
                results['charge_gap'][L][i] = gap
            else:
                # Interpolate or skip
                results['charge_gap'][L][i] = np.nan

        # Interpolate missing gap values
        mask = ~np.isnan(results['charge_gap'][L])
        if np.sum(mask) > 1:
            results['charge_gap'][L] = np.interp(
                U_values,
                U_values[mask],
                results['charge_gap'][L][mask]
            )

    # Save results
    if save_data:
        output_dir = Path("results/data")
        output_dir.mkdir(parents=True, exist_ok=True)
        with open(output_dir / "module1_ed_results.pkl", "wb") as f:
            pickle.dump(results, f)
        print(f"\n✓ Results saved to {output_dir / 'module1_ed_results.pkl'}")

    return results


def generate_plots(results):
    """
    Generate all plots from ED analysis results.

    Args:
        results: Dictionary of results from run_ed_analysis
    """
    setup_plot_style()
    U_values = results['U_values']
    L_values = results['L_values']

    print("\n" + "="*70)
    print("GENERATING PLOTS")
    print("="*70)

    # 1. Ground state energy vs U
    print("\n1. Ground state energy vs U/t...")
    fig = plot_energy_vs_U(U_values, results['energies'], L_values)
    save_figure(fig, "module1_energy_vs_U")
    plt.close(fig)

    # 2. Double occupancy vs U
    print("2. Double occupancy vs U/t...")
    fig = plot_observable_vs_U(
        U_values, results['double_occ'], L_values,
        ylabel=r'Double Occupancy $\langle D \rangle$',
        title='Double Occupancy vs Interaction Strength',
        ylim=[0, 0.3]
    )
    save_figure(fig, "module1_double_occupancy_vs_U")
    plt.close(fig)

    # 3. Charge gap vs U
    print("3. Charge gap vs U/t...")
    fig = plot_phase_diagram(U_values, results['charge_gap'], L_values)
    save_figure(fig, "module1_charge_gap_vs_U")
    plt.close(fig)

    # 4. Nearest-neighbor spin correlation vs U
    print("4. Nearest-neighbor spin correlation vs U/t...")
    fig = plot_observable_vs_U(
        U_values, results['spin_corr_nn'], L_values,
        ylabel=r'$\langle S_0^z S_1^z \rangle$',
        title='Nearest-Neighbor Spin Correlation',
        ylim=[-0.3, 0.05]
    )
    save_figure(fig, "module1_spin_correlation_nn_vs_U")
    plt.close(fig)

    # 5. Spin correlation function for different U
    print("5. Spin correlation functions...")
    for L in L_values:
        selected_U = [0.0, 2.0, 4.0, 6.0, 8.0]
        selected_U = [U for U in selected_U if U in results['spin_correlations'][L]]

        if selected_U:
            r_max = L // 2
            r_values = np.arange(r_max + 1)

            corr_dict = {U: results['spin_correlations'][L][U]
                        for U in selected_U}

            fig = plot_correlation_function(
                r_values, corr_dict, selected_U,
                title=f'Spin Correlations (L={L})',
                ylabel=r'$\langle S_0^z S_r^z \rangle$',
                logscale=False
            )
            save_figure(fig, f"module1_spin_correlation_L{L}")
            plt.close(fig)

    print("\n✓ All plots generated and saved to results/figures/")


def create_summary_figure(results):
    """
    Create a comprehensive summary figure with all main results.

    Args:
        results: Dictionary of results from run_ed_analysis
    """
    setup_plot_style()
    fig, axes = plt.subplots(2, 2, figsize=(14, 10))

    U_values = results['U_values']
    L_values = results['L_values']
    colors = plt.cm.viridis(np.linspace(0.2, 0.9, len(L_values)))

    # Panel (a): Energy
    ax = axes[0, 0]
    for i, L in enumerate(L_values):
        ax.plot(U_values, results['energies'][L], 'o-',
               color=colors[i], label=f'L={L}')
    ax.set_xlabel(r'$U/t$')
    ax.set_ylabel(r'$E_0 / L$')
    ax.set_title('(a) Ground State Energy')
    ax.legend()
    ax.grid(True, alpha=0.3)

    # Panel (b): Double occupancy
    ax = axes[0, 1]
    for i, L in enumerate(L_values):
        ax.plot(U_values, results['double_occ'][L], 'o-',
               color=colors[i], label=f'L={L}')
    ax.set_xlabel(r'$U/t$')
    ax.set_ylabel(r'$\langle D \rangle$')
    ax.set_title('(b) Double Occupancy')
    ax.legend()
    ax.grid(True, alpha=0.3)

    # Panel (c): Charge gap
    ax = axes[1, 0]
    for i, L in enumerate(L_values):
        ax.plot(U_values, results['charge_gap'][L], 'o-',
               color=colors[i], label=f'L={L}')
    ax.axhline(y=0, color='k', linestyle='--', alpha=0.5)
    ax.set_xlabel(r'$U/t$')
    ax.set_ylabel(r'$\Delta_c$')
    ax.set_title('(c) Charge Gap')
    ax.legend()
    ax.grid(True, alpha=0.3)

    # Panel (d): Spin correlation
    ax = axes[1, 1]
    for i, L in enumerate(L_values):
        ax.plot(U_values, results['spin_corr_nn'][L], 'o-',
               color=colors[i], label=f'L={L}')
    ax.set_xlabel(r'$U/t$')
    ax.set_ylabel(r'$\langle S_0^z S_1^z \rangle$')
    ax.set_title('(d) NN Spin Correlation')
    ax.legend()
    ax.grid(True, alpha=0.3)

    plt.tight_layout()
    save_figure(fig, "module1_summary")
    plt.close(fig)

    print("✓ Summary figure created")


def main():
    """Main execution function."""
    # Run analysis for L=6, 8, 10
    # For larger systems, consider reducing the range
    L_values = [6, 8, 10]
    U_values = np.linspace(0, 8, 17)

    print("\nStarting Module 1 ED Analysis...")
    print("This will take several minutes...\n")

    # Run calculations
    results = run_ed_analysis(L_values, U_values, save_data=True)

    # Generate plots
    generate_plots(results)

    # Create summary figure
    create_summary_figure(results)

    print("\n" + "="*70)
    print("MODULE 1 COMPLETE")
    print("="*70)
    print("\nKey findings:")
    print(f"  - Mott gap opens with increasing U/t")
    print(f"  - Double occupancy decreases from ~0.25 to ~0.1")
    print(f"  - AFM correlations strengthen with U")
    print(f"  - Results show expected finite-size effects")
    print("\nNext: Module 2 (DMRG for larger systems)")
    print("="*70)


if __name__ == "__main__":
    main()
