"""
Plotting utilities for visualization.
"""

import matplotlib.pyplot as plt
import seaborn as sns
import numpy as np
from pathlib import Path


def setup_plot_style():
    """Set up publication-quality plot style."""
    # Use seaborn style with customizations
    sns.set_style("whitegrid")
    sns.set_context("paper", font_scale=1.5)

    # Custom matplotlib parameters
    plt.rcParams.update({
        'figure.figsize': (8, 6),
        'figure.dpi': 100,
        'savefig.dpi': 300,
        'savefig.bbox': 'tight',
        'font.family': 'serif',
        'font.serif': ['Times New Roman', 'DejaVu Serif'],
        'mathtext.fontset': 'cm',
        'axes.labelsize': 14,
        'axes.titlesize': 16,
        'xtick.labelsize': 12,
        'ytick.labelsize': 12,
        'legend.fontsize': 12,
        'lines.linewidth': 2,
        'lines.markersize': 8,
    })


def save_figure(fig, filename: str, output_dir: str = "results/figures"):
    """
    Save figure to file.

    Args:
        fig: Matplotlib figure
        filename: Output filename (without extension)
        output_dir: Output directory
    """
    output_path = Path(output_dir)
    output_path.mkdir(parents=True, exist_ok=True)

    # Save in multiple formats
    for ext in ['png', 'pdf']:
        filepath = output_path / f"{filename}.{ext}"
        fig.savefig(filepath, dpi=300, bbox_inches='tight')
        print(f"Saved: {filepath}")


def plot_energy_vs_U(U_values, energies_dict, L_values, figsize=(10, 6)):
    """
    Plot ground state energy vs U/t for different system sizes.

    Args:
        U_values: Array of U/t values
        energies_dict: Dictionary {L: energy_array}
        L_values: List of system sizes
        figsize: Figure size

    Returns:
        Matplotlib figure
    """
    setup_plot_style()
    fig, ax = plt.subplots(figsize=figsize)

    colors = plt.cm.viridis(np.linspace(0.2, 0.9, len(L_values)))

    for i, L in enumerate(L_values):
        if L in energies_dict:
            ax.plot(U_values, energies_dict[L], 'o-', color=colors[i],
                   label=f'L={L}', linewidth=2, markersize=6)

    ax.set_xlabel(r'$U/t$')
    ax.set_ylabel(r'$E_0 / L$')
    ax.set_title('Ground State Energy vs Interaction Strength')
    ax.legend(loc='best', frameon=True)
    ax.grid(True, alpha=0.3)

    return fig


def plot_observable_vs_U(U_values, observable_dict, L_values, ylabel, title,
                        figsize=(10, 6), ylim=None):
    """
    Plot an observable vs U/t for different system sizes.

    Args:
        U_values: Array of U/t values
        observable_dict: Dictionary {L: observable_array}
        L_values: List of system sizes
        ylabel: Y-axis label
        title: Plot title
        figsize: Figure size
        ylim: Y-axis limits (optional)

    Returns:
        Matplotlib figure
    """
    setup_plot_style()
    fig, ax = plt.subplots(figsize=figsize)

    colors = plt.cm.viridis(np.linspace(0.2, 0.9, len(L_values)))

    for i, L in enumerate(L_values):
        if L in observable_dict:
            ax.plot(U_values, observable_dict[L], 'o-', color=colors[i],
                   label=f'L={L}', linewidth=2, markersize=6)

    ax.set_xlabel(r'$U/t$')
    ax.set_ylabel(ylabel)
    ax.set_title(title)
    ax.legend(loc='best', frameon=True)
    ax.grid(True, alpha=0.3)

    if ylim is not None:
        ax.set_ylim(ylim)

    return fig


def plot_correlation_function(r_values, correlations_dict, U_values, title,
                             ylabel, logscale=False, figsize=(10, 6)):
    """
    Plot correlation function vs distance for different U values.

    Args:
        r_values: Array of distances
        correlations_dict: Dictionary {U: correlation_array}
        U_values: List of U values to plot
        title: Plot title
        ylabel: Y-axis label
        logscale: Use log scale for y-axis
        figsize: Figure size

    Returns:
        Matplotlib figure
    """
    setup_plot_style()
    fig, ax = plt.subplots(figsize=figsize)

    colors = plt.cm.plasma(np.linspace(0.2, 0.9, len(U_values)))

    for i, U in enumerate(U_values):
        if U in correlations_dict:
            corr = correlations_dict[U]
            if logscale:
                # Take absolute value for log plot
                ax.semilogy(r_values, np.abs(corr), 'o-', color=colors[i],
                          label=f'U/t={U:.1f}', linewidth=2, markersize=6)
            else:
                ax.plot(r_values, corr, 'o-', color=colors[i],
                       label=f'U/t={U:.1f}', linewidth=2, markersize=6)

    ax.set_xlabel(r'Distance $r$')
    ax.set_ylabel(ylabel)
    ax.set_title(title)
    ax.legend(loc='best', frameon=True)
    ax.grid(True, alpha=0.3)

    return fig


def plot_phase_diagram(U_values, gaps, L_values=None, figsize=(10, 6)):
    """
    Plot charge gap vs U/t (Mott-Hubbard phase diagram).

    Args:
        U_values: Array of U/t values
        gaps: Array of charge gap values or dict {L: gap_array}
        L_values: System sizes (if gaps is dict)
        figsize: Figure size

    Returns:
        Matplotlib figure
    """
    setup_plot_style()
    fig, ax = plt.subplots(figsize=figsize)

    if isinstance(gaps, dict):
        colors = plt.cm.viridis(np.linspace(0.2, 0.9, len(L_values)))
        for i, L in enumerate(L_values):
            if L in gaps:
                ax.plot(U_values, gaps[L], 'o-', color=colors[i],
                       label=f'L={L}', linewidth=2, markersize=6)
    else:
        ax.plot(U_values, gaps, 'o-', color='C0', linewidth=2, markersize=8)

    ax.axhline(y=0, color='k', linestyle='--', alpha=0.5)
    ax.set_xlabel(r'$U/t$')
    ax.set_ylabel(r'Charge Gap $\Delta_c$')
    ax.set_title('Mott-Hubbard Phase Transition')
    if L_values is not None:
        ax.legend(loc='best', frameon=True)
    ax.grid(True, alpha=0.3)

    return fig
