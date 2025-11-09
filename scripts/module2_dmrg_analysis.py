#!/usr/bin/env python3
"""
Module 2: DMRG Analysis of 1D Hubbard Model

This script performs large-scale DMRG calculations for long chains (L up to 100)
and analyzes finite-size scaling behavior.

Tasks:
1. Run DMRG for L = 16, 32, 64, 100 with various U/t values
2. Calculate ground state observables
3. Perform finite-size scaling analysis
4. Generate comprehensive phase diagrams
"""

import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from pathlib import Path
import pickle
from tqdm import tqdm
import sys
sys.path.append(str(Path(__file__).parent.parent))

from src.dmrg.ground_state import DMRGCalculator
from src.dmrg.observables import DMRGObservables
from src.utils.plotting import setup_publication_style
from src.utils.analysis import finite_size_scaling, power_law_fit

# Setup
sns.set_palette("husl")
setup_publication_style()

# Output directories
RESULTS_DIR = Path(__file__).parent.parent / "results"
DATA_DIR = RESULTS_DIR / "data"
FIG_DIR = RESULTS_DIR / "figures"
DATA_DIR.mkdir(parents=True, exist_ok=True)
FIG_DIR.mkdir(parents=True, exist_ok=True)


def run_dmrg_systematic(system_sizes=[16, 32, 64],
                        U_values=np.linspace(0, 8, 17),
                        chi_max=200,
                        max_sweeps=200):
    """
    Run systematic DMRG calculations across parameter space.

    Args:
        system_sizes: List of system sizes L
        U_values: Array of U/t values
        chi_max: Maximum bond dimension
        max_sweeps: Maximum number of DMRG sweeps

    Returns:
        Dictionary containing all results
    """
    print("="*60)
    print("MODULE 2: DMRG SYSTEMATIC ANALYSIS")
    print("="*60)

    results = {
        'L_values': system_sizes,
        'U_values': U_values,
        'chi_max': chi_max,
        'energies': {},
        'double_occupancy': {},
        'charge_gap': {},
        'spin_correlation': {},
        'entanglement_entropy': {},
        'correlation_length': {}
    }

    for L in system_sizes:
        print(f"\n{'='*60}")
        print(f"System size L = {L}")
        print(f"{'='*60}")

        # Half-filling
        N = L

        energies = []
        double_occ = []
        charge_gaps = []
        spin_corr_nn = []
        entanglement = []

        for U in tqdm(U_values, desc=f"U/t sweep (L={L})"):
            try:
                # Ground state calculation
                dmrg = DMRGCalculator(L=L, N=N, U=U, t=1.0,
                                     chi_max=chi_max, max_sweeps=max_sweeps)
                energy, psi = dmrg.run()

                # Calculate observables
                obs = DMRGObservables(psi, dmrg.model)

                energies.append(energy)
                double_occ.append(obs.double_occupancy())

                # Spin correlation
                spin_corr = obs.spin_correlation()
                spin_corr_nn.append(spin_corr[1] if len(spin_corr) > 1 else 0)

                # Entanglement entropy at center
                S = obs.entanglement_entropy()
                entanglement.append(S[L//2] if len(S) > L//2 else 0)

                # Charge gap (requires N±1 calculations)
                if L <= 32:  # Only for smaller systems (expensive!)
                    try:
                        # N+1 system
                        dmrg_plus = DMRGCalculator(L=L, N=N+1, U=U, t=1.0,
                                                   chi_max=chi_max//2, max_sweeps=100)
                        E_plus, _ = dmrg_plus.run()

                        # N-1 system
                        dmrg_minus = DMRGCalculator(L=L, N=N-1, U=U, t=1.0,
                                                    chi_max=chi_max//2, max_sweeps=100)
                        E_minus, _ = dmrg_minus.run()

                        gap = E_plus + E_minus - 2 * energy
                        charge_gaps.append(gap)
                    except Exception as e:
                        print(f"  Warning: Charge gap calculation failed for U={U}: {e}")
                        charge_gaps.append(np.nan)
                else:
                    charge_gaps.append(np.nan)

            except Exception as e:
                print(f"  Error for U={U}, L={L}: {e}")
                energies.append(np.nan)
                double_occ.append(np.nan)
                charge_gaps.append(np.nan)
                spin_corr_nn.append(np.nan)
                entanglement.append(np.nan)

        # Store results for this L
        results['energies'][L] = np.array(energies)
        results['double_occupancy'][L] = np.array(double_occ)
        results['charge_gap'][L] = np.array(charge_gaps)
        results['spin_correlation'][L] = np.array(spin_corr_nn)
        results['entanglement_entropy'][L] = np.array(entanglement)

    # Save results
    save_path = DATA_DIR / "module2_dmrg_results.pkl"
    with open(save_path, 'wb') as f:
        pickle.dump(results, f)
    print(f"\n✓ Results saved to {save_path}")

    return results


def plot_phase_diagram(results, save_prefix="module2"):
    """
    Generate comprehensive phase diagrams from DMRG results.

    Args:
        results: Dictionary containing DMRG results
        save_prefix: Prefix for saved figures
    """
    U_values = results['U_values']
    L_values = results['L_values']

    print("\nGenerating phase diagrams...")

    # ===== 4-Panel Summary Figure =====
    fig, axes = plt.subplots(2, 2, figsize=(14, 12))

    # Panel 1: Ground state energy per site
    ax = axes[0, 0]
    for L in L_values:
        E_per_site = results['energies'][L] / L
        ax.plot(U_values, E_per_site, 'o-', label=f'L={L}', markersize=6)
    ax.set_xlabel(r'$U/t$', fontsize=14)
    ax.set_ylabel(r'$E_0/L$ [t]', fontsize=14)
    ax.set_title('Ground State Energy per Site', fontsize=14)
    ax.legend(fontsize=11)
    ax.grid(True, alpha=0.3)

    # Panel 2: Double occupancy
    ax = axes[0, 1]
    for L in L_values:
        D = results['double_occupancy'][L]
        ax.plot(U_values, D, 'o-', label=f'L={L}', markersize=6)
    ax.axhline(y=0.25, color='gray', linestyle='--', alpha=0.5, label='U=0 (free)')
    ax.set_xlabel(r'$U/t$', fontsize=14)
    ax.set_ylabel(r'$\langle D \rangle$', fontsize=14)
    ax.set_title('Double Occupancy', fontsize=14)
    ax.legend(fontsize=11)
    ax.grid(True, alpha=0.3)
    ax.set_ylim([0, 0.3])

    # Panel 3: Charge gap
    ax = axes[1, 0]
    for L in L_values:
        gap = results['charge_gap'][L]
        # Filter out NaN values
        valid = ~np.isnan(gap)
        if np.any(valid):
            ax.plot(U_values[valid], gap[valid], 'o-', label=f'L={L}', markersize=6)
    ax.set_xlabel(r'$U/t$', fontsize=14)
    ax.set_ylabel(r'$\Delta_c$ [t]', fontsize=14)
    ax.set_title('Charge Gap (Mott Gap)', fontsize=14)
    ax.legend(fontsize=11)
    ax.grid(True, alpha=0.3)

    # Panel 4: NN Spin correlation
    ax = axes[1, 1]
    for L in L_values:
        corr = results['spin_correlation'][L]
        ax.plot(U_values, corr, 'o-', label=f'L={L}', markersize=6)
    ax.axhline(y=0, color='gray', linestyle='--', alpha=0.5)
    ax.set_xlabel(r'$U/t$', fontsize=14)
    ax.set_ylabel(r'$\langle S_0^z S_1^z \rangle$', fontsize=14)
    ax.set_title('Nearest-Neighbor Spin Correlation', fontsize=14)
    ax.legend(fontsize=11)
    ax.grid(True, alpha=0.3)

    plt.tight_layout()

    # Save
    for ext in ['pdf', 'png']:
        save_path = FIG_DIR / f"{save_prefix}_phase_diagram_summary.{ext}"
        plt.savefig(save_path, dpi=300 if ext == 'png' else None, bbox_inches='tight')
    print(f"  ✓ Saved: {save_prefix}_phase_diagram_summary.(pdf,png)")

    plt.close()

    # ===== Individual High-Quality Figures =====

    # Entanglement entropy
    fig, ax = plt.subplots(figsize=(10, 6))
    for L in L_values:
        S = results['entanglement_entropy'][L]
        ax.plot(U_values, S, 'o-', label=f'L={L}', markersize=6, linewidth=2)
    ax.set_xlabel(r'$U/t$', fontsize=14)
    ax.set_ylabel(r'$S_{\mathrm{ent}}(L/2)$', fontsize=14)
    ax.set_title('Entanglement Entropy at Center Bond', fontsize=14)
    ax.legend(fontsize=12)
    ax.grid(True, alpha=0.3)
    plt.tight_layout()

    for ext in ['pdf', 'png']:
        save_path = FIG_DIR / f"{save_prefix}_entanglement_entropy.{ext}"
        plt.savefig(save_path, dpi=300 if ext == 'png' else None, bbox_inches='tight')
    print(f"  ✓ Saved: {save_prefix}_entanglement_entropy.(pdf,png)")

    plt.close()

    # Finite-size scaling for specific observables
    plot_finite_size_scaling(results, save_prefix)


def plot_finite_size_scaling(results, save_prefix="module2"):
    """
    Analyze and plot finite-size scaling behavior.

    Args:
        results: Dictionary containing DMRG results
        save_prefix: Prefix for saved figures
    """
    U_values = results['U_values']
    L_values = results['L_values']

    print("\nPerforming finite-size scaling analysis...")

    # Choose several representative U values
    U_indices = [0, len(U_values)//4, len(U_values)//2, 3*len(U_values)//4, -1]

    fig, axes = plt.subplots(1, len(U_indices), figsize=(20, 4))

    for idx, U_idx in enumerate(U_indices):
        U = U_values[U_idx]
        ax = axes[idx]

        # Extract double occupancy for this U across all L
        D_vs_L = [results['double_occupancy'][L][U_idx] for L in L_values]
        L_array = np.array(L_values)

        # Plot
        ax.plot(1/L_array, D_vs_L, 'o-', markersize=8, linewidth=2)
        ax.set_xlabel(r'$1/L$', fontsize=12)
        ax.set_ylabel(r'$\langle D \rangle$', fontsize=12)
        ax.set_title(f'$U/t = {U:.2f}$', fontsize=12)
        ax.grid(True, alpha=0.3)

        # Try linear extrapolation to L→∞
        if len(L_array) >= 3:
            # Fit to D(L) = D_∞ + a/L
            x = 1/L_array
            y = D_vs_L
            coeffs = np.polyfit(x, y, 1)
            D_inf = coeffs[1]

            # Plot fit
            x_fit = np.linspace(0, max(x), 100)
            y_fit = coeffs[0] * x_fit + coeffs[1]
            ax.plot(x_fit, y_fit, '--', color='red', alpha=0.5,
                   label=f'$D_\infty={D_inf:.4f}$')
            ax.legend(fontsize=10)

    plt.tight_layout()

    for ext in ['pdf', 'png']:
        save_path = FIG_DIR / f"{save_prefix}_finite_size_scaling.{ext}"
        plt.savefig(save_path, dpi=300 if ext == 'png' else None, bbox_inches='tight')
    print(f"  ✓ Saved: {save_prefix}_finite_size_scaling.(pdf,png)")

    plt.close()


def compare_ed_dmrg(ed_results_path, dmrg_results):
    """
    Compare ED and DMRG results for validation.

    Args:
        ed_results_path: Path to ED results pickle file
        dmrg_results: DMRG results dictionary
    """
    print("\nComparing ED and DMRG results...")

    # Load ED results
    try:
        with open(ed_results_path, 'rb') as f:
            ed_results = pickle.load(f)
    except FileNotFoundError:
        print("  Warning: ED results not found. Skipping comparison.")
        return

    # Find overlapping system sizes
    ed_L = ed_results.get('L_values', [])
    dmrg_L = dmrg_results['L_values']
    common_L = [L for L in ed_L if L in dmrg_L]

    if not common_L:
        print("  No overlapping system sizes found.")
        return

    fig, axes = plt.subplots(1, 2, figsize=(14, 5))

    # Compare energies
    ax = axes[0]
    for L in common_L:
        ed_E = ed_results['energies'][L] / L
        dmrg_E = dmrg_results['energies'][L] / L
        U_ed = ed_results['U_values']
        U_dmrg = dmrg_results['U_values']

        ax.plot(U_ed, ed_E, 'o-', label=f'ED, L={L}', markersize=6)
        ax.plot(U_dmrg, dmrg_E, 's--', label=f'DMRG, L={L}', markersize=5)

    ax.set_xlabel(r'$U/t$', fontsize=14)
    ax.set_ylabel(r'$E_0/L$ [t]', fontsize=14)
    ax.set_title('Energy: ED vs DMRG', fontsize=14)
    ax.legend(fontsize=10)
    ax.grid(True, alpha=0.3)

    # Compare double occupancy
    ax = axes[1]
    for L in common_L:
        ed_D = ed_results['double_occupancy'][L]
        dmrg_D = dmrg_results['double_occupancy'][L]
        U_ed = ed_results['U_values']
        U_dmrg = dmrg_results['U_values']

        ax.plot(U_ed, ed_D, 'o-', label=f'ED, L={L}', markersize=6)
        ax.plot(U_dmrg, dmrg_D, 's--', label=f'DMRG, L={L}', markersize=5)

    ax.set_xlabel(r'$U/t$', fontsize=14)
    ax.set_ylabel(r'$\langle D \rangle$', fontsize=14)
    ax.set_title('Double Occupancy: ED vs DMRG', fontsize=14)
    ax.legend(fontsize=10)
    ax.grid(True, alpha=0.3)

    plt.tight_layout()

    for ext in ['pdf', 'png']:
        save_path = FIG_DIR / f"comparison_ed_dmrg.{ext}"
        plt.savefig(save_path, dpi=300 if ext == 'png' else None, bbox_inches='tight')
    print(f"  ✓ Saved: comparison_ed_dmrg.(pdf,png)")

    plt.close()


def main():
    """Main execution function."""
    print("\n" + "="*70)
    print(" "*15 + "MODULE 2: DMRG ANALYSIS")
    print(" "*10 + "1D Hubbard Model - Large System Sizes")
    print("="*70 + "\n")

    # Configuration
    # For demonstration, use moderate sizes; increase for production runs
    system_sizes = [16, 32]  # Can extend to [16, 32, 64, 100]
    U_values = np.linspace(0, 8, 17)
    chi_max = 100  # Increase to 200-300 for higher accuracy

    print("Configuration:")
    print(f"  System sizes: {system_sizes}")
    print(f"  U/t range: {U_values[0]:.1f} to {U_values[-1]:.1f} ({len(U_values)} points)")
    print(f"  Max bond dimension χ: {chi_max}")
    print()

    # Run DMRG calculations
    results = run_dmrg_systematic(
        system_sizes=system_sizes,
        U_values=U_values,
        chi_max=chi_max,
        max_sweeps=200
    )

    # Generate phase diagrams
    plot_phase_diagram(results)

    # Compare with ED if available
    ed_results_path = DATA_DIR / "module1_ed_results.pkl"
    if ed_results_path.exists():
        compare_ed_dmrg(ed_results_path, results)

    print("\n" + "="*70)
    print("✓ MODULE 2 COMPLETE")
    print(f"  Results saved in: {DATA_DIR}")
    print(f"  Figures saved in: {FIG_DIR}")
    print("="*70 + "\n")


if __name__ == "__main__":
    main()
