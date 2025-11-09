"""
Observables calculation for DMRG using TeNPy.
"""

import numpy as np
import warnings
warnings.filterwarnings('ignore', category=FutureWarning)

try:
    TENPY_AVAILABLE = True
except ImportError:
    TENPY_AVAILABLE = False


class DMRGObservables:
    """
    Calculate observables from DMRG ground state.

    Uses TeNPy's MPS methods to compute correlation functions
    and other physical quantities.
    """

    def __init__(self, dmrg_calc):
        """
        Initialize with a DMRGCalculator instance.

        Args:
            dmrg_calc: DMRGCalculator with computed ground state
        """
        self.calc = dmrg_calc
        self.psi = dmrg_calc.psi
        self.model = dmrg_calc.model
        self.L = dmrg_calc.L

        if self.psi is None:
            raise ValueError("Must run DMRG calculation first!")

    def double_occupancy(self):
        """
        Calculate average double occupancy.

        Returns:
            Average ⟨n_↑ n_↓⟩
        """
        # In TeNPy, double occupancy operator is 'Nup Ndown'
        D = 0.0
        for i in range(self.L):
            D += self.psi.expectation_value('Nup Ndown', [i])
        return D / self.L

    def particle_density(self, spin=None):
        """
        Calculate particle density profile.

        Args:
            spin: 'up', 'down', or None (both)

        Returns:
            Array of densities at each site
        """
        densities = np.zeros(self.L)

        if spin is None or spin == 'up':
            for i in range(self.L):
                densities[i] += self.psi.expectation_value('Nup', [i])
        if spin is None or spin == 'down':
            for i in range(self.L):
                densities[i] += self.psi.expectation_value('Ndown', [i])

        return densities

    def spin_correlation(self, r_max=None):
        """
        Calculate spin-spin correlation function ⟨S^z_0 S^z_r⟩.

        Args:
            r_max: Maximum distance (default: L//2)

        Returns:
            Array of correlations
        """
        if r_max is None:
            r_max = self.L // 2

        correlations = np.zeros(r_max + 1)

        # Average over all starting positions
        for i0 in range(self.L):
            for r in range(r_max + 1):
                j = (i0 + r) % self.L
                # S^z = (N_up - N_down) / 2
                # ⟨S^z_i S^z_j⟩ = ⟨(N_up - N_down)_i (N_up - N_down)_j⟩ / 4
                corr = self.psi.correlation_function('Sz', 'Sz', [i0], [j])[0, 0]
                correlations[r] += corr

        correlations /= self.L
        return correlations

    def density_correlation(self, r_max=None):
        """
        Calculate density-density correlation function.

        Args:
            r_max: Maximum distance

        Returns:
            Array of correlations
        """
        if r_max is None:
            r_max = self.L // 2

        correlations = np.zeros(r_max + 1)

        # Average density
        n_avg = self.calc.N / self.L

        # Correlation function
        for i0 in range(self.L):
            for r in range(r_max + 1):
                j = (i0 + r) % self.L
                # Total density = N_up + N_down
                corr = self.psi.correlation_function('Ntot', 'Ntot', [i0], [j])[0, 0]
                correlations[r] += corr

        correlations /= self.L
        correlations -= n_avg**2  # Subtract disconnected part

        return correlations

    def entanglement_entropy(self):
        """
        Calculate entanglement entropy across all bonds.

        Returns:
            Array of entanglement entropies
        """
        return self.psi.entanglement_entropy()

    def get_summary(self):
        """
        Get a summary of key observables.

        Returns:
            Dictionary of observables
        """
        summary = {
            'energy': self.calc.E0,
            'energy_per_site': self.calc.E0 / self.L,
            'double_occupancy': self.double_occupancy(),
            'particle_density': self.particle_density(),
            'max_bond_dim': max(self.psi.chi),
            'entanglement_entropy': self.entanglement_entropy(),
        }

        # Spin correlation
        spin_corr = self.spin_correlation(r_max=min(5, self.L//2))
        summary['spin_corr_nn'] = spin_corr[1] if len(spin_corr) > 1 else 0

        return summary


def calculate_charge_gap_dmrg(L, N, U, t=1.0, chi_max=100):
    """
    Calculate charge gap using DMRG for three particle sectors.

    Args:
        L: System size
        N: Particle number (half-filling: N=L)
        U: Interaction strength
        t: Hopping
        chi_max: Bond dimension

    Returns:
        Charge gap Δ_c
    """
    from .ground_state import run_dmrg_ground_state

    print(f"\nCalculating charge gap with DMRG (L={L}, U/t={U/t:.2f})...")

    # N particles
    calc_N = run_dmrg_ground_state(L, N, U, t, chi_max)
    E_N = calc_N.E0

    # N+1 particles
    calc_Np1 = run_dmrg_ground_state(L, N+1, U, t, chi_max)
    E_Np1 = calc_Np1.E0

    # N-1 particles
    calc_Nm1 = run_dmrg_ground_state(L, N-1, U, t, chi_max)
    E_Nm1 = calc_Nm1.E0

    gap = E_Np1 + E_Nm1 - 2 * E_N

    print(f"  Charge gap: Δ_c = {gap:.6f}")

    return gap
