#!/usr/bin/env python3
"""
Module 3: Spectral Function Analysis of 1D Hubbard Model

This script calculates single-particle Green's functions and spectral functions
using exact diagonalization.

Tasks:
1. Calculate spectral function A(k,ω) for various U/t
2. Visualize Hubbard band splitting
3. Analyze spectral weight distribution
4. Study Mott-Hubbard transition in spectral properties
"""

import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from pathlib import Path
import pickle
from tqdm import tqdm
import sys
sys.path.append(str(Path(__file__).parent.parent))

from src.ed.hamiltonian import HubbardED
from src.ed.greens_function import GreensFunction, plot_spectral_function
from src.utils.plotting import setup_publication_style

# Setup
sns.set_palette("husl")
setup_publication_style()

# Output directories
RESULTS_DIR = Path(__file__).parent.parent / "results"
DATA_DIR = RESULTS_DIR / "data"
FIG_DIR = RESULTS_DIR / "figures"
DATA_DIR.mkdir(parents=True, exist_ok=True)
FIG_DIR.mkdir(parents=True, exist_ok=True)


def calculate_spectral_functions(L=8, U_values=[0, 2, 4, 8],
                                 eta=0.1, n_k=20, n_omega=200):
    """
    Calculate spectral functions for various U values.

    Args:
        L: System size
        U_values: List of U/t values
        eta: Broadening parameter
        n_k: Number of k-points
        n_omega: Number of ω-points

    Returns:
        Dictionary containing spectral function data
    """
    print("="*60)
    print("MODULE 3: SPECTRAL FUNCTION ANALYSIS")
    print("="*60)
    print(f"\nSystem size: L = {L}")
    print(f"U/t values: {U_values}")
    print(f"Broadening η = {eta}")
    print()

    # Half-filling
    N_up = L // 2
    N_down = L // 2

    # Momentum points (first Brillouin zone)
    k_points = np.linspace(-np.pi, np.pi, n_k)

    # Frequency range (adaptive based on U)
    omega_max = 10.0
    omega_points = np.linspace(-omega_max, omega_max, n_omega)

    results = {
        'L': L,
        'U_values': U_values,
        'k_points': k_points,
        'omega_points': omega_points,
        'eta': eta,
        'spectral_functions': {},
        'energies': {},
        'double_occupancy': {}
    }

    for U in U_values:
        print(f"\n{'='*60}")
        print(f"Calculating for U/t = {U}")
        print(f"{'='*60}")

        try:
            # Solve ground state
            print("  1. Solving ground state...")
            ed = HubbardED(L=L, N_up=N_up, N_down=N_down, t=1.0, U=U)
            E0, psi0 = ed.solve_ground_state()

            print(f"     Ground state energy: E0 = {E0:.6f}")

            # Calculate spectral function
            print("  2. Calculating spectral function A(k,ω)...")
            gf = GreensFunction(ed, eta=eta)

            # Calculate for up spin (down is symmetric at half-filling)
            A_kw = gf.calculate_spectral_function(
                k_points=k_points,
                omega_points=omega_points,
                spin='up',
                n_excited=min(20, ed.basis.dim // 2)
            )

            # Store results
            results['spectral_functions'][U] = A_kw
            results['energies'][U] = E0

            # Calculate momentum distribution
            print("  3. Calculating momentum distribution n(k)...")
            k_mom, n_k = gf.calculate_momentum_distribution(spin='up')

            results['momentum_distribution'] = {
                'k': k_mom,
                'n_k': n_k
            }

            print(f"  ✓ Complete for U/t = {U}")

        except Exception as e:
            print(f"  ✗ Error for U/t = {U}: {e}")
            import traceback
            traceback.print_exc()
            results['spectral_functions'][U] = None

    # Save results
    save_path = DATA_DIR / f"module3_spectral_L{L}.pkl"
    with open(save_path, 'wb') as f:
        pickle.dump(results, f)
    print(f"\n✓ Results saved to {save_path}")

    return results


def plot_spectral_functions_comparison(results, save_prefix="module3"):
    """
    Create comparison plots of spectral functions.

    Args:
        results: Dictionary containing spectral function data
        save_prefix: Prefix for saved figures
    """
    L = results['L']
    U_values = results['U_values']
    k_points = results['k_points']
    omega_points = results['omega_points']

    print("\nGenerating spectral function plots...")

    # Create multi-panel figure
    n_U = len(U_values)
    fig, axes = plt.subplots(2, (n_U + 1) // 2, figsize=(16, 10))
    axes = axes.flatten()

    for idx, U in enumerate(U_values):
        ax = axes[idx]
        A_kw = results['spectral_functions'][U]

        if A_kw is None:
            ax.text(0.5, 0.5, 'No data', ha='center', va='center',
                   transform=ax.transAxes)
            ax.set_title(f'$U/t = {U}$')
            continue

        # Plot spectral function
        from matplotlib.colors import LogNorm

        # Use log scale for better visibility
        vmax = np.max(A_kw[A_kw > 0]) if np.any(A_kw > 0) else 1.0
        vmin = max(1e-3, vmax * 1e-5)

        im = ax.pcolormesh(k_points / np.pi, omega_points, A_kw.T,
                          shading='auto', cmap='hot',
                          norm=LogNorm(vmin=vmin, vmax=vmax))

        # Chemical potential line
        ax.axhline(y=0, color='cyan', linestyle='--', alpha=0.7, linewidth=1)

        ax.set_xlabel(r'$k/\pi$', fontsize=12)
        ax.set_ylabel(r'$\omega/t$', fontsize=12)
        ax.set_title(f'$U/t = {U}$', fontsize=13)

        # Colorbar
        cbar = plt.colorbar(im, ax=ax)
        cbar.ax.tick_params(labelsize=9)

    # Remove extra subplots
    for idx in range(n_U, len(axes)):
        fig.delaxes(axes[idx])

    plt.suptitle(f'Spectral Function $A(k,\omega)$ - 1D Hubbard Model (L={L})',
                fontsize=16, y=0.995)
    plt.tight_layout(rect=[0, 0, 1, 0.99])

    # Save
    for ext in ['pdf', 'png']:
        save_path = FIG_DIR / f"{save_prefix}_spectral_comparison_L{L}.{ext}"
        plt.savefig(save_path, dpi=300 if ext == 'png' else None, bbox_inches='tight')
    print(f"  ✓ Saved: {save_prefix}_spectral_comparison_L{L}.(pdf,png)")

    plt.close()


def plot_hubbard_bands(results, save_prefix="module3"):
    """
    Plot the evolution of Hubbard bands with U.

    Extracts peak positions to show upper and lower Hubbard bands.

    Args:
        results: Dictionary containing spectral function data
        save_prefix: Prefix for saved figures
    """
    L = results['L']
    U_values = results['U_values']
    omega_points = results['omega_points']

    print("\nAnalyzing Hubbard band structure...")

    fig, axes = plt.subplots(1, 2, figsize=(14, 6))

    # Panel 1: Energy Distribution of Spectral Weight (EDC at k=π/2)
    ax = axes[0]

    # Find k ≈ π/2
    k_idx = len(results['k_points']) // 2

    for U in U_values:
        A_kw = results['spectral_functions'][U]
        if A_kw is not None:
            # Energy distribution curve at k ≈ π/2
            edc = A_kw[k_idx, :]
            ax.plot(omega_points, edc, label=f'$U/t={U}$', linewidth=2)

    ax.axvline(x=0, color='gray', linestyle='--', alpha=0.5)
    ax.set_xlabel(r'Energy $\omega/t$', fontsize=14)
    ax.set_ylabel(r'$A(k=\pi/2, \omega)$', fontsize=14)
    ax.set_title('Energy Distribution at $k=\pi/2$', fontsize=14)
    ax.legend(fontsize=11)
    ax.grid(True, alpha=0.3)

    # Panel 2: Hubbard Band Gap Evolution
    ax = axes[1]

    band_gaps = []
    U_plot = []

    for U in U_values:
        A_kw = results['spectral_functions'][U]
        if A_kw is None:
            continue

        # Integrate over k to get density of states
        dos = np.mean(A_kw, axis=0)

        # Find gap: minimum DOS near ω=0
        center_idx = len(omega_points) // 2
        window = 50  # Points around ω=0

        # Find peaks in upper and lower bands
        lower_band = dos[:center_idx - window//2]
        upper_band = dos[center_idx + window//2:]

        if len(lower_band) > 0 and len(upper_band) > 0:
            # Peak positions
            omega_lower = omega_points[:center_idx - window//2]
            omega_upper = omega_points[center_idx + window//2:]

            if len(omega_lower) > 0 and len(omega_upper) > 0:
                lower_peak_pos = omega_lower[np.argmax(lower_band)]
                upper_peak_pos = omega_upper[np.argmax(upper_band)]

                gap = upper_peak_pos - lower_peak_pos
                band_gaps.append(gap)
                U_plot.append(U)

    if band_gaps:
        ax.plot(U_plot, band_gaps, 'o-', markersize=8, linewidth=2)
        ax.set_xlabel(r'$U/t$', fontsize=14)
        ax.set_ylabel(r'Hubbard Gap $\Delta_H$ [t]', fontsize=14)
        ax.set_title('Hubbard Band Splitting', fontsize=14)
        ax.grid(True, alpha=0.3)

        # Linear fit for large U
        if len(U_plot) >= 3:
            coeffs = np.polyfit(U_plot[len(U_plot)//2:], band_gaps[len(U_plot)//2:], 1)
            U_fit = np.linspace(min(U_plot), max(U_plot), 100)
            gap_fit = coeffs[0] * U_fit + coeffs[1]
            ax.plot(U_fit, gap_fit, '--', color='red', alpha=0.5,
                   label=f'Fit: $\\Delta \\approx {coeffs[0]:.2f}U {coeffs[1]:+.2f}$')
            ax.legend(fontsize=11)

    plt.tight_layout()

    for ext in ['pdf', 'png']:
        save_path = FIG_DIR / f"{save_prefix}_hubbard_bands_L{L}.{ext}"
        plt.savefig(save_path, dpi=300 if ext == 'png' else None, bbox_inches='tight')
    print(f"  ✓ Saved: {save_prefix}_hubbard_bands_L{L}.(pdf,png)")

    plt.close()


def analyze_spectral_weight(results, save_prefix="module3"):
    """
    Analyze spectral weight distribution.

    Args:
        results: Dictionary containing spectral function data
        save_prefix: Prefix for saved figures
    """
    L = results['L']
    U_values = results['U_values']
    k_points = results['k_points']
    omega_points = results['omega_points']

    print("\nAnalyzing spectral weight distribution...")

    fig, axes = plt.subplots(1, 2, figsize=(14, 6))

    # Panel 1: Total spectral weight vs U
    ax = axes[0]
    weights = []

    for U in U_values:
        A_kw = results['spectral_functions'][U]
        if A_kw is not None:
            # Integrate A(k,ω) over k and ω (should be normalized)
            dk = k_points[1] - k_points[0] if len(k_points) > 1 else 1
            dw = omega_points[1] - omega_points[0] if len(omega_points) > 1 else 1
            total_weight = np.sum(A_kw) * dk * dw / (2*np.pi)
            weights.append(total_weight)
        else:
            weights.append(0)

    ax.plot(U_values, weights, 'o-', markersize=8, linewidth=2)
    ax.axhline(y=1.0, color='red', linestyle='--', alpha=0.5,
              label='Sum rule ($N_e/L$)')
    ax.set_xlabel(r'$U/t$', fontsize=14)
    ax.set_ylabel('Total Spectral Weight', fontsize=14)
    ax.set_title('Spectral Weight Conservation', fontsize=14)
    ax.legend(fontsize=11)
    ax.grid(True, alpha=0.3)

    # Panel 2: Momentum distribution n(k)
    ax = axes[1]

    # Get momentum distribution (should be same for all U at half-filling)
    if 'momentum_distribution' in results:
        k_mom = results['momentum_distribution']['k']
        n_k = results['momentum_distribution']['n_k']

        ax.plot(k_mom / np.pi, n_k, 'o-', markersize=6, linewidth=2)
        ax.axhline(y=0.5, color='red', linestyle='--', alpha=0.5,
                  label='Half-filling')
        ax.set_xlabel(r'$k/\pi$', fontsize=14)
        ax.set_ylabel(r'$n(k) = \langle c^\dagger_k c_k \rangle$', fontsize=14)
        ax.set_title('Momentum Distribution', fontsize=14)
        ax.legend(fontsize=11)
        ax.grid(True, alpha=0.3)
        ax.set_ylim([0, 1])

    plt.tight_layout()

    for ext in ['pdf', 'png']:
        save_path = FIG_DIR / f"{save_prefix}_spectral_weight_L{L}.{ext}"
        plt.savefig(save_path, dpi=300 if ext == 'png' else None, bbox_inches='tight')
    print(f"  ✓ Saved: {save_prefix}_spectral_weight_L{L}.(pdf,png)")

    plt.close()


def main():
    """Main execution function."""
    print("\n" + "="*70)
    print(" "*15 + "MODULE 3: SPECTRAL ANALYSIS")
    print(" "*8 + "Single-Particle Green's Function & Spectral Properties")
    print("="*70 + "\n")

    # Configuration
    L = 8  # System size (ED limited to small L)
    U_values = [0, 2, 4, 6, 8]  # U/t values to calculate
    eta = 0.15  # Broadening parameter

    print("Configuration:")
    print(f"  System size: L = {L}")
    print(f"  U/t values: {U_values}")
    print(f"  Broadening η = {eta}")
    print()

    # Calculate spectral functions
    results = calculate_spectral_functions(
        L=L,
        U_values=U_values,
        eta=eta,
        n_k=25,
        n_omega=300
    )

    # Generate plots
    plot_spectral_functions_comparison(results)
    plot_hubbard_bands(results)
    analyze_spectral_weight(results)

    print("\n" + "="*70)
    print("✓ MODULE 3 COMPLETE")
    print(f"  Results saved in: {DATA_DIR}")
    print(f"  Figures saved in: {FIG_DIR}")
    print("="*70 + "\n")


if __name__ == "__main__":
    main()
