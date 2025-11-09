"""
Physical observables calculations for the Hubbard model.

This module implements various physical quantities:
- Double occupancy
- Spin-spin correlations
- Charge gap
- Density-density correlations
- Momentum distribution
"""

import numpy as np
from scipy.sparse import lil_matrix, csc_matrix
from typing import Tuple, Optional
from .hamiltonian import HubbardED


class ObservablesCalculator:
    """
    Calculator for physical observables in the Hubbard model.

    Works with a HubbardED solver instance to compute various
    correlation functions and observables.
    """

    def __init__(self, ed_solver: HubbardED):
        """
        Initialize observables calculator.

        Args:
            ed_solver: HubbardED instance
        """
        self.ed = ed_solver
        self.basis = ed_solver.basis
        self.L = ed_solver.L

    def calculate_double_occupancy(self, state: Optional[np.ndarray] = None) -> float:
        """
        Calculate average double occupancy ⟨D⟩ = (1/L) ∑_i ⟨n_{i,↑} n_{i,↓}⟩

        Args:
            state: State vector (default: ground state)

        Returns:
            Average double occupancy
        """
        if state is None:
            _, state = self.ed.get_ground_state()

        D = 0.0
        for i, up_state in enumerate(self.basis.up_states):
            for j, down_state in enumerate(self.basis.down_states):
                idx = i * len(self.basis.down_states) + j
                # Count double occupancies in this configuration
                double_occ = self.basis.popcount(up_state & down_state)
                D += double_occ * np.abs(state[idx])**2

        return D / self.L

    def calculate_spin_correlation(self, r_max: Optional[int] = None,
                                   state: Optional[np.ndarray] = None) -> np.ndarray:
        """
        Calculate spin-spin correlation function ⟨S_0^z S_r^z⟩

        Args:
            r_max: Maximum distance (default: L//2)
            state: State vector (default: ground state)

        Returns:
            Array of correlations for r = 0, 1, ..., r_max
        """
        if state is None:
            _, state = self.ed.get_ground_state()
        if r_max is None:
            r_max = self.L // 2

        correlations = np.zeros(r_max + 1)

        # S_i^z = (n_{i,↑} - n_{i,↓}) / 2
        for r in range(r_max + 1):
            corr = 0.0
            # Average over all starting positions
            for i0 in range(self.L):
                site_j = (i0 + r) % self.L
                # Build S_i^z S_j^z operator and compute expectation
                corr += self._spin_z_correlation_ij(i0, site_j, state)
            correlations[r] = corr / self.L

        return correlations

    def _spin_z_correlation_ij(self, i: int, j: int,
                                state: np.ndarray) -> float:
        """
        Calculate ⟨S_i^z S_j^z⟩ for a given state.

        S_i^z = (n_{i,↑} - n_{i,↓}) / 2

        Args:
            i: First site
            j: Second site
            state: State vector

        Returns:
            Correlation value
        """
        corr = 0.0

        for idx_up, up_state in enumerate(self.basis.up_states):
            for idx_down, down_state in enumerate(self.basis.down_states):
                idx = idx_up * len(self.basis.down_states) + idx_down

                # n_{i,↑}, n_{i,↓}, n_{j,↑}, n_{j,↓}
                n_i_up = int(self.basis.is_occupied(up_state, i))
                n_i_down = int(self.basis.is_occupied(down_state, i))
                n_j_up = int(self.basis.is_occupied(up_state, j))
                n_j_down = int(self.basis.is_occupied(down_state, j))

                # S_i^z = (n_{i,↑} - n_{i,↓}) / 2
                # S_j^z = (n_{j,↑} - n_{j,↓}) / 2
                S_i_z = 0.5 * (n_i_up - n_i_down)
                S_j_z = 0.5 * (n_j_up - n_j_down)

                corr += S_i_z * S_j_z * np.abs(state[idx])**2

        return corr

    def calculate_density_correlation(self, r_max: Optional[int] = None,
                                     state: Optional[np.ndarray] = None) -> np.ndarray:
        """
        Calculate density-density correlation function ⟨n_0 n_r⟩ - ⟨n_0⟩⟨n_r⟩

        Args:
            r_max: Maximum distance (default: L//2)
            state: State vector (default: ground state)

        Returns:
            Array of correlations for r = 0, 1, ..., r_max
        """
        if state is None:
            _, state = self.ed.get_ground_state()
        if r_max is None:
            r_max = self.L // 2

        correlations = np.zeros(r_max + 1)

        # Calculate average density
        n_avg = (self.ed.N_up + self.ed.N_down) / self.L

        for r in range(r_max + 1):
            corr = 0.0
            for i0 in range(self.L):
                site_j = (i0 + r) % self.L
                corr += self._density_correlation_ij(i0, site_j, state)
            correlations[r] = corr / self.L - n_avg**2

        return correlations

    def _density_correlation_ij(self, i: int, j: int,
                                 state: np.ndarray) -> float:
        """
        Calculate ⟨n_i n_j⟩ where n_i = n_{i,↑} + n_{i,↓}

        Args:
            i: First site
            j: Second site
            state: State vector

        Returns:
            Correlation value
        """
        corr = 0.0

        for idx_up, up_state in enumerate(self.basis.up_states):
            for idx_down, down_state in enumerate(self.basis.down_states):
                idx = idx_up * len(self.basis.down_states) + idx_down

                n_i = (int(self.basis.is_occupied(up_state, i)) +
                       int(self.basis.is_occupied(down_state, i)))
                n_j = (int(self.basis.is_occupied(up_state, j)) +
                       int(self.basis.is_occupied(down_state, j)))

                corr += n_i * n_j * np.abs(state[idx])**2

        return corr


def calculate_charge_gap(L: int, N: int, t: float = 1.0, U: float = 0.0,
                        pbc: bool = True) -> float:
    """
    Calculate charge gap at half-filling.

    Δ_c = E_0(N+1) + E_0(N-1) - 2*E_0(N)

    Args:
        L: Number of sites
        N: Number of particles (should be L for half-filling)
        t: Hopping parameter
        U: On-site interaction
        pbc: Periodic boundary conditions

    Returns:
        Charge gap
    """
    assert N == L, "Charge gap calculation requires half-filling (N=L)"

    print(f"\nCalculating charge gap for L={L}, U/t={U/t:.2f}...")

    # N particles
    ed_N = HubbardED(L, N//2, N//2, t=t, U=U, pbc=pbc)
    E_N, _ = ed_N.solve_ground_state()
    E_N = E_N[0]

    # N+1 particles
    # Add one spin-up electron
    ed_Np1 = HubbardED(L, N//2 + 1, N//2, t=t, U=U, pbc=pbc)
    E_Np1, _ = ed_Np1.solve_ground_state()
    E_Np1 = E_Np1[0]

    # N-1 particles
    # Remove one spin-up electron
    ed_Nm1 = HubbardED(L, N//2 - 1, N//2, t=t, U=U, pbc=pbc)
    E_Nm1, _ = ed_Nm1.solve_ground_state()
    E_Nm1 = E_Nm1[0]

    charge_gap = E_Np1 + E_Nm1 - 2 * E_N

    print(f"  E_0(N-1) = {E_Nm1:.6f}")
    print(f"  E_0(N)   = {E_N:.6f}")
    print(f"  E_0(N+1) = {E_Np1:.6f}")
    print(f"  Charge gap Δ_c = {charge_gap:.6f}")

    return charge_gap


def test_observables():
    """Test observables calculations."""
    print("="*60)
    print("Testing Observables Calculations")
    print("="*60)

    L = 6
    N = 6  # Half-filling
    U = 4.0

    # Create ED solver
    ed = HubbardED(L, N//2, N//2, t=1.0, U=U, pbc=True)
    ed.solve_ground_state()

    # Create observables calculator
    obs = ObservablesCalculator(ed)

    # Test 1: Double occupancy
    print("\n1. Double occupancy:")
    D = obs.calculate_double_occupancy()
    print(f"   ⟨D⟩ = {D:.6f}")
    print(f"   Expected: < 0.25 (U=0 value) due to repulsion")
    assert 0 < D < 0.25, "Double occupancy should be reduced by interaction!"

    # Test 2: Spin correlations
    print("\n2. Spin-spin correlations:")
    spin_corr = obs.calculate_spin_correlation(r_max=L//2)
    print(f"   ⟨S_0^z S_0^z⟩ = {spin_corr[0]:.6f}")
    print(f"   ⟨S_0^z S_1^z⟩ = {spin_corr[1]:.6f}")
    print(f"   Expected: nearest-neighbor correlation < 0 (AFM)")
    assert spin_corr[1] < 0, "Nearest-neighbor spin correlation should be negative!"

    # Test 3: Charge gap
    print("\n3. Charge gap:")
    gap = calculate_charge_gap(L, N, t=1.0, U=U, pbc=True)
    print(f"   Expected: gap > 0 for U > 0 at half-filling")
    assert gap > 0, "Charge gap should be positive for U>0!"

    print("\n✓ All observable tests passed!")


if __name__ == "__main__":
    test_observables()
