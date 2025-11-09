#!/usr/bin/env python3
"""
Comprehensive U-t Phase Diagram for 1D Hubbard Model

Creates publication-quality phase diagrams showing:
1. Double occupancy as function of U/t
2. Charge gap (Mott gap) evolution
3. Spin correlation strength
4. Phase boundaries and critical behavior

Combines data from both ED and DMRG calculations.
"""

import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from pathlib import Path
import pickle
from matplotlib.gridspec import GridSpec
import sys
sys.path.append(str(Path(__file__).parent.parent))

from src.utils.plotting import setup_publication_style

# Setup
sns.set_palette("husl")
setup_publication_style()

# Directories
RESULTS_DIR = Path(__file__).parent.parent / "results"
DATA_DIR = RESULTS_DIR / "data"
FIG_DIR = RESULTS_DIR / "figures"


def load_all_data():
    """Load all available data from ED and DMRG calculations."""
    data = {}

    # Load ED data (Module 1)
    ed_path = DATA_DIR / "module1_ed_results.pkl"
    if ed_path.exists():
        with open(ed_path, 'rb') as f:
            data['ed'] = pickle.load(f)
        print(f"✓ Loaded ED data: {list(data['ed'].get('L_values', []))}")
    else:
        print("⚠ ED data not found")
        data['ed'] = None

    # Load DMRG data (Module 2)
    dmrg_path = DATA_DIR / "module2_dmrg_results.pkl"
    if dmrg_path.exists():
        with open(dmrg_path, 'rb') as f:
            data['dmrg'] = pickle.load(f)
        print(f"✓ Loaded DMRG data: {list(data['dmrg'].get('L_values', []))}")
    else:
        print("⚠ DMRG data not found")
        data['dmrg'] = None

    return data


def create_master_phase_diagram(data, save_name="comprehensive_phase_diagram"):
    """
    Create the master phase diagram with all observables.

    Args:
        data: Dictionary containing ED and DMRG results
        save_name: Filename for saved figure
    """
    print("\nCreating comprehensive phase diagram...")

    fig = plt.figure(figsize=(18, 12))
    gs = GridSpec(3, 3, figure=fig, hspace=0.35, wspace=0.35)

    # ===== Row 1: Energy and Double Occupancy =====

    # Plot 1: Ground state energy per site
    ax1 = fig.add_subplot(gs[0, 0])
    plot_energy(ax1, data)

    # Plot 2: Double occupancy
    ax2 = fig.add_subplot(gs[0, 1])
    plot_double_occupancy(ax2, data)

    # Plot 3: Charge gap
    ax3 = fig.add_subplot(gs[0, 2])
    plot_charge_gap(ax3, data)

    # ===== Row 2: Spin Correlations =====

    # Plot 4: NN spin correlation
    ax4 = fig.add_subplot(gs[1, 0])
    plot_spin_correlation_nn(ax4, data)

    # Plot 5: Entanglement entropy (DMRG only)
    ax5 = fig.add_subplot(gs[1, 1])
    plot_entanglement(ax5, data)

    # Plot 6: Correlation length
    ax6 = fig.add_subplot(gs[1, 2])
    plot_correlation_length(ax6, data)

    # ===== Row 3: Phase Diagram and Summary =====

    # Plot 7-9: Combined phase diagram
    ax7 = fig.add_subplot(gs[2, :])
    plot_phase_regions(ax7, data)

    # Overall title
    fig.suptitle('1D Hubbard Model: Comprehensive Phase Diagram\n' +
                'Mott-Hubbard Metal-Insulator Transition',
                fontsize=18, fontweight='bold', y=0.995)

    # Save
    for ext in ['pdf', 'png']:
        save_path = FIG_DIR / f"{save_name}.{ext}"
        plt.savefig(save_path, dpi=300 if ext == 'png' else None, bbox_inches='tight')
    print(f"  ✓ Saved: {save_name}.(pdf,png)")

    plt.show()


def plot_energy(ax, data):
    """Plot ground state energy per site."""
    # Plot ED data
    if data['ed'] is not None:
        for L in data['ed'].get('L_values', []):
            E = np.array(data['ed']['energies'][L]) / L
            U = data['ed']['U_values']
            ax.plot(U, E, 'o-', label=f'ED, L={L}', markersize=5, alpha=0.8)

    # Plot DMRG data
    if data['dmrg'] is not None:
        for L in data['dmrg'].get('L_values', []):
            E = np.array(data['dmrg']['energies'][L]) / L
            U = data['dmrg']['U_values']
            ax.plot(U, E, 's--', label=f'DMRG, L={L}', markersize=5, alpha=0.8)

    ax.set_xlabel(r'$U/t$', fontsize=12)
    ax.set_ylabel(r'$E_0/L$ [t]', fontsize=12)
    ax.set_title('(a) Ground State Energy', fontsize=13, fontweight='bold')
    ax.legend(fontsize=9, ncol=2)
    ax.grid(True, alpha=0.3)


def plot_double_occupancy(ax, data):
    """Plot double occupancy."""
    # Plot ED data
    if data['ed'] is not None:
        for L in data['ed'].get('L_values', []):
            D = np.array(data['ed']['double_occupancy'][L])
            U = data['ed']['U_values']
            ax.plot(U, D, 'o-', label=f'ED, L={L}', markersize=5, alpha=0.8)

    # Plot DMRG data
    if data['dmrg'] is not None:
        for L in data['dmrg'].get('L_values', []):
            D = np.array(data['dmrg']['double_occupancy'][L])
            U = data['dmrg']['U_values']
            ax.plot(U, D, 's--', label=f'DMRG, L={L}', markersize=5, alpha=0.8)

    # Reference: U=0 limit
    ax.axhline(y=0.25, color='gray', linestyle=':', alpha=0.7,
              label='Free fermions')

    # U→∞ limit
    ax.axhline(y=0, color='red', linestyle=':', alpha=0.7,
              label='Atomic limit')

    ax.set_xlabel(r'$U/t$', fontsize=12)
    ax.set_ylabel(r'$\langle D \rangle$', fontsize=12)
    ax.set_title('(b) Double Occupancy', fontsize=13, fontweight='bold')
    ax.legend(fontsize=9, ncol=2)
    ax.grid(True, alpha=0.3)
    ax.set_ylim([-0.02, 0.3])


def plot_charge_gap(ax, data):
    """Plot charge gap (Mott gap)."""
    # Plot ED data
    if data['ed'] is not None:
        for L in data['ed'].get('L_values', []):
            gap = np.array(data['ed']['charge_gap'][L])
            U = data['ed']['U_values']
            # Filter out large unphysical values (boundary effects)
            valid = gap < 10
            ax.plot(U[valid], gap[valid], 'o-', label=f'ED, L={L}',
                   markersize=5, alpha=0.8)

    # Plot DMRG data
    if data['dmrg'] is not None:
        for L in data['dmrg'].get('L_values', []):
            gap = np.array(data['dmrg']['charge_gap'][L])
            U = data['dmrg']['U_values']
            # Filter NaN and large values
            valid = ~np.isnan(gap) & (gap < 10)
            if np.any(valid):
                ax.plot(U[valid], gap[valid], 's--', label=f'DMRG, L={L}',
                       markersize=5, alpha=0.8)

    # Reference line
    ax.axhline(y=0, color='gray', linestyle=':', alpha=0.7)

    ax.set_xlabel(r'$U/t$', fontsize=12)
    ax.set_ylabel(r'$\Delta_c$ [t]', fontsize=12)
    ax.set_title('(c) Charge Gap (Mott Gap)', fontsize=13, fontweight='bold')
    ax.legend(fontsize=9, ncol=2)
    ax.grid(True, alpha=0.3)


def plot_spin_correlation_nn(ax, data):
    """Plot nearest-neighbor spin correlation."""
    # Plot ED data
    if data['ed'] is not None:
        for L in data['ed'].get('L_values', []):
            corr = np.array(data['ed']['spin_correlation'][L])
            U = data['ed']['U_values']
            ax.plot(U, corr, 'o-', label=f'ED, L={L}', markersize=5, alpha=0.8)

    # Plot DMRG data
    if data['dmrg'] is not None:
        for L in data['dmrg'].get('L_values', []):
            corr = np.array(data['dmrg']['spin_correlation'][L])
            U = data['dmrg']['U_values']
            ax.plot(U, corr, 's--', label=f'DMRG, L={L}', markersize=5, alpha=0.8)

    # Reference
    ax.axhline(y=0, color='gray', linestyle=':', alpha=0.7)

    # Heisenberg limit (approximate)
    ax.axhline(y=-0.25/3, color='red', linestyle=':', alpha=0.7,
              label='Heisenberg (U→∞)')

    ax.set_xlabel(r'$U/t$', fontsize=12)
    ax.set_ylabel(r'$\langle S_0^z S_1^z \rangle$', fontsize=12)
    ax.set_title('(d) NN Spin Correlation', fontsize=13, fontweight='bold')
    ax.legend(fontsize=9, ncol=2)
    ax.grid(True, alpha=0.3)


def plot_entanglement(ax, data):
    """Plot entanglement entropy (DMRG only)."""
    if data['dmrg'] is not None:
        for L in data['dmrg'].get('L_values', []):
            S = np.array(data['dmrg']['entanglement_entropy'][L])
            U = data['dmrg']['U_values']
            ax.plot(U, S, 's-', label=f'L={L}', markersize=5, alpha=0.8)

        ax.set_xlabel(r'$U/t$', fontsize=12)
        ax.set_ylabel(r'$S_{\mathrm{ent}}(L/2)$', fontsize=12)
        ax.set_title('(e) Entanglement Entropy', fontsize=13, fontweight='bold')
        ax.legend(fontsize=9)
        ax.grid(True, alpha=0.3)
    else:
        ax.text(0.5, 0.5, 'DMRG data\nnot available',
               ha='center', va='center', transform=ax.transAxes,
               fontsize=12, color='gray')
        ax.set_xlabel(r'$U/t$', fontsize=12)
        ax.set_title('(e) Entanglement Entropy', fontsize=13, fontweight='bold')


def plot_correlation_length(ax, data):
    """
    Plot correlation length extracted from spin correlations.

    ξ is extracted from exponential decay of spin correlations.
    """
    # This requires spatial correlation data
    # For now, show placeholder or simplified version

    ax.text(0.5, 0.5, 'Correlation Length\nξ(U)\n\n(To be computed from\nspatial correlations)',
           ha='center', va='center', transform=ax.transAxes,
           fontsize=11, color='gray')
    ax.set_xlabel(r'$U/t$', fontsize=12)
    ax.set_ylabel(r'$\xi/a$', fontsize=12)
    ax.set_title('(f) Spin Correlation Length', fontsize=13, fontweight='bold')


def plot_phase_regions(ax, data):
    """
    Plot phase diagram with regions marked.

    Shows the transition from metallic (U→0) to Mott insulator (U large).
    """
    # Determine U range from data
    U_min, U_max = 0, 10

    if data['ed'] is not None:
        U_values = data['ed']['U_values']
        U_max = max(U_max, U_values.max())
    if data['dmrg'] is not None:
        U_values = data['dmrg']['U_values']
        U_max = max(U_max, U_values.max())

    # Create phase diagram background
    ax.axvspan(0, 2, alpha=0.15, color='blue', label='Weakly Correlated')
    ax.axvspan(2, 4, alpha=0.15, color='yellow', label='Intermediate')
    ax.axvspan(4, U_max, alpha=0.15, color='red', label='Mott Insulator')

    # Plot key observables on same axis
    if data['ed'] is not None:
        L_largest = max(data['ed'].get('L_values', [6]))
        U = data['ed']['U_values']

        # Normalized double occupancy (0-1 scale)
        D = np.array(data['ed']['double_occupancy'][L_largest])
        D_norm = D / 0.25  # Normalize by free fermion value
        ax.plot(U, D_norm, 'o-', label=f'$\\langle D\\rangle$ (norm.)', linewidth=2)

        # Normalized spin correlation magnitude
        Sz = np.abs(np.array(data['ed']['spin_correlation'][L_largest]))
        Sz_max = 0.25/3  # Heisenberg limit
        Sz_norm = Sz / Sz_max
        ax.plot(U, Sz_norm, 's-', label=f'$|\\langle S^z S^z\\rangle|$ (norm.)',
               linewidth=2)

    # Add markers for characteristic energy scales
    ax.axvline(x=0, color='black', linestyle='--', alpha=0.5, linewidth=1)

    ax.set_xlabel(r'Interaction Strength $U/t$', fontsize=14)
    ax.set_ylabel('Normalized Observables', fontsize=14)
    ax.set_title('(g) Phase Diagram: Metallic to Mott Insulator Transition',
                fontsize=14, fontweight='bold')
    ax.legend(fontsize=11, loc='best')
    ax.grid(True, alpha=0.3)
    ax.set_xlim([0, U_max])
    ax.set_ylim([0, 1.1])

    # Add phase labels
    ax.text(1, 0.95, 'Luttinger\nLiquid', ha='center', va='top',
           fontsize=11, fontweight='bold', color='blue')
    ax.text(6, 0.95, 'Mott\nInsulator', ha='center', va='top',
           fontsize=11, fontweight='bold', color='red')


def create_U_vs_Observable_plots(data, save_prefix="phase_diagram"):
    """
    Create individual high-quality plots for each observable vs U.

    Args:
        data: Dictionary containing all data
        save_prefix: Prefix for saved figures
    """
    print("\nCreating individual observable plots...")

    observables = [
        ('energies', 'Energy per Site', r'$E_0/L$ [t]', lambda x, L: x/L),
        ('double_occupancy', 'Double Occupancy', r'$\langle D \rangle$', lambda x, L: x),
        ('charge_gap', 'Charge Gap', r'$\Delta_c$ [t]', lambda x, L: x),
        ('spin_correlation', 'NN Spin Correlation', r'$\langle S_0^z S_1^z \rangle$',
         lambda x, L: x),
    ]

    for key, title, ylabel, transform in observables:
        fig, ax = plt.subplots(figsize=(10, 6))

        # Plot ED
        if data['ed'] is not None and key in data['ed']:
            for L in data['ed'].get('L_values', []):
                y = transform(np.array(data['ed'][key][L]), L)
                U = data['ed']['U_values']
                # Filter valid values
                if key == 'charge_gap':
                    valid = (y < 10) & (y >= 0)
                    ax.plot(U[valid], y[valid], 'o-', label=f'ED, L={L}',
                           markersize=6, linewidth=2, alpha=0.8)
                else:
                    ax.plot(U, y, 'o-', label=f'ED, L={L}', markersize=6,
                           linewidth=2, alpha=0.8)

        # Plot DMRG
        if data['dmrg'] is not None and key in data['dmrg']:
            for L in data['dmrg'].get('L_values', []):
                y = transform(np.array(data['dmrg'][key][L]), L)
                U = data['dmrg']['U_values']
                # Filter valid values
                if key == 'charge_gap':
                    valid = ~np.isnan(y) & (y < 10) & (y >= 0)
                    if np.any(valid):
                        ax.plot(U[valid], y[valid], 's--', label=f'DMRG, L={L}',
                               markersize=6, linewidth=2, alpha=0.8)
                else:
                    valid = ~np.isnan(y)
                    ax.plot(U[valid], y[valid], 's--', label=f'DMRG, L={L}',
                           markersize=6, linewidth=2, alpha=0.8)

        ax.set_xlabel(r'$U/t$', fontsize=14)
        ax.set_ylabel(ylabel, fontsize=14)
        ax.set_title(f'{title} vs Interaction Strength', fontsize=15)
        ax.legend(fontsize=11, framealpha=0.9)
        ax.grid(True, alpha=0.3)

        plt.tight_layout()

        # Save
        filename = f"{save_prefix}_{key}"
        for ext in ['pdf', 'png']:
            save_path = FIG_DIR / f"{filename}.{ext}"
            plt.savefig(save_path, dpi=300 if ext == 'png' else None,
                       bbox_inches='tight')
        print(f"  ✓ Saved: {filename}.(pdf,png)")

        plt.close()


def main():
    """Main execution."""
    print("\n" + "="*70)
    print(" "*20 + "PHASE DIAGRAM GENERATION")
    print(" "*15 + "1D Hubbard Model U-t Phase Diagram")
    print("="*70 + "\n")

    # Load data
    data = load_all_data()

    if data['ed'] is None and data['dmrg'] is None:
        print("\n✗ ERROR: No data found!")
        print("  Please run Module 1 (ED) and/or Module 2 (DMRG) first.")
        return

    # Create comprehensive phase diagram
    create_master_phase_diagram(data)

    # Create individual plots
    create_U_vs_Observable_plots(data)

    print("\n" + "="*70)
    print("✓ PHASE DIAGRAM GENERATION COMPLETE")
    print(f"  Figures saved in: {FIG_DIR}")
    print("="*70 + "\n")


if __name__ == "__main__":
    main()
