"""
Hubbard model Hamiltonian construction and exact diagonalization.

Implements sparse matrix construction for efficient diagonalization
of the Hubbard Hamiltonian in a given particle number sector.
"""

import numpy as np
from scipy.sparse import lil_matrix, csc_matrix
from scipy.sparse.linalg import eigsh, eigs
from typing import Tuple, Optional
from .basis import FockBasis


class HubbardED:
    """
    Exact Diagonalization solver for 1D Hubbard model.

    Hamiltonian:
        H = -t ∑_{⟨i,j⟩,σ} (c†_{i,σ} c_{j,σ} + h.c.) + U ∑_i n_{i,↑} n_{i,↓}

    Attributes:
        L (int): Number of sites
        N_up (int): Number of spin-up electrons
        N_down (int): Number of spin-down electrons
        t (float): Hopping parameter
        U (float): On-site interaction strength
        pbc (bool): Periodic boundary conditions
        basis (FockBasis): Fock space basis
        H (scipy.sparse matrix): Hamiltonian matrix
    """

    def __init__(self, L: int, N_up: int, N_down: int,
                 t: float = 1.0, U: float = 0.0,
                 pbc: bool = True):
        """
        Initialize Hubbard ED solver.

        Args:
            L: Number of sites
            N_up: Number of spin-up electrons
            N_down: Number of spin-down electrons
            t: Hopping parameter (default: 1.0)
            U: On-site Coulomb repulsion (default: 0.0)
            pbc: Use periodic boundary conditions (default: True)
        """
        self.L = L
        self.N_up = N_up
        self.N_down = N_down
        self.t = t
        self.U = U
        self.pbc = pbc

        # Construct basis
        self.basis = FockBasis(L, N_up, N_down)
        print(f"Hilbert space dimension: {self.basis.dim}")

        # Construct Hamiltonian
        self.H = None
        self._build_hamiltonian()

        # Cache for eigenstates
        self._E0 = None
        self._psi0 = None

    def _build_hamiltonian(self):
        """
        Build the Hubbard Hamiltonian matrix.

        Uses sparse matrix representation for efficiency.
        """
        dim = self.basis.dim
        H = lil_matrix((dim, dim), dtype=np.float64)

        print(f"Building Hamiltonian for L={self.L}, N_up={self.N_up}, N_down={self.N_down}...")

        # Iterate over all basis states
        for i, up_state in enumerate(self.basis.up_states):
            for j, down_state in enumerate(self.basis.down_states):
                idx = i * len(self.basis.down_states) + j

                # ===== U term (diagonal) =====
                # Count double occupancies
                double_occ = self.basis.popcount(up_state & down_state)
                H[idx, idx] += self.U * double_occ

                # ===== Hopping term (off-diagonal) =====
                # Determine neighbor pairs
                neighbors = []
                for site in range(self.L - 1):
                    neighbors.append((site, site + 1))
                if self.pbc:
                    neighbors.append((self.L - 1, 0))

                # Spin-up hopping
                for site_i, site_j in neighbors:
                    # Hop from site_i to site_j
                    new_up_state, sign = self.basis.hop_fermion(up_state, site_i, site_j)
                    if new_up_state != 0:
                        new_idx = self.basis.get_index(new_up_state, down_state)
                        if new_idx != -1:
                            H[idx, new_idx] += -self.t * sign

                    # Hop from site_j to site_i (hermitian conjugate)
                    new_up_state, sign = self.basis.hop_fermion(up_state, site_j, site_i)
                    if new_up_state != 0:
                        new_idx = self.basis.get_index(new_up_state, down_state)
                        if new_idx != -1:
                            H[idx, new_idx] += -self.t * sign

                # Spin-down hopping
                for site_i, site_j in neighbors:
                    # Hop from site_i to site_j
                    new_down_state, sign = self.basis.hop_fermion(down_state, site_i, site_j)
                    if new_down_state != 0:
                        new_idx = self.basis.get_index(up_state, new_down_state)
                        if new_idx != -1:
                            H[idx, new_idx] += -self.t * sign

                    # Hop from site_j to site_i
                    new_down_state, sign = self.basis.hop_fermion(down_state, site_j, site_i)
                    if new_down_state != 0:
                        new_idx = self.basis.get_index(up_state, new_down_state)
                        if new_idx != -1:
                            H[idx, new_idx] += -self.t * sign

        # Convert to CSC format for efficient eigenvalue computation
        self.H = csc_matrix(H)
        print(f"Hamiltonian built. Matrix size: {dim}×{dim}, "
              f"Non-zero elements: {self.H.nnz}")

    def solve_ground_state(self, k: int = 1) -> Tuple[np.ndarray, np.ndarray]:
        """
        Solve for the ground state(s) using sparse eigenvalue solver.

        Args:
            k: Number of lowest eigenstates to find (default: 1)

        Returns:
            Tuple of (eigenvalues, eigenvectors)
            eigenvalues: Array of shape (k,)
            eigenvectors: Array of shape (dim, k)
        """
        print(f"Solving for {k} lowest eigenstate(s)...")

        # Use eigsh for hermitian matrices
        eigenvalues, eigenvectors = eigsh(self.H, k=k, which='SA')

        # Cache ground state
        self._E0 = eigenvalues[0]
        self._psi0 = eigenvectors[:, 0]

        print(f"Ground state energy: E0 = {self._E0:.10f}")
        print(f"Ground state energy per site: E0/L = {self._E0/self.L:.10f}")

        return eigenvalues, eigenvectors

    def get_ground_state(self) -> Tuple[float, np.ndarray]:
        """
        Get cached ground state, computing it if necessary.

        Returns:
            Tuple of (E0, psi0)
        """
        if self._E0 is None:
            self.solve_ground_state()
        return self._E0, self._psi0

    def expectation_value(self, operator: np.ndarray,
                         state: Optional[np.ndarray] = None) -> complex:
        """
        Compute expectation value of an operator.

        Args:
            operator: Operator matrix (sparse or dense)
            state: State vector (default: ground state)

        Returns:
            Expectation value ⟨ψ|O|ψ⟩
        """
        if state is None:
            _, state = self.get_ground_state()

        return np.vdot(state, operator @ state)

    def __repr__(self) -> str:
        return (f"HubbardED(L={self.L}, N_up={self.N_up}, N_down={self.N_down}, "
                f"t={self.t}, U={self.U}, pbc={self.pbc})")


def test_hamiltonian():
    """Test the Hamiltonian construction."""
    print("="*60)
    print("Testing HubbardED with U=0 (free fermions)")
    print("="*60)

    # Test 1: U=0 case (should give free fermion result)
    L = 6
    N = 6  # Half-filling
    ed = HubbardED(L, N//2, N//2, t=1.0, U=0.0, pbc=True)

    E0, psi0 = ed.solve_ground_state()
    E0 = E0[0]  # Extract scalar from array

    # For free fermions on a ring with half-filling
    # The allowed momenta are k = 2πn/L for n = 0, 1, ..., L-1
    # Energy for momentum k is: ε(k) = -2t cos(k)
    # For half-filling, we fill the lowest N states
    ks = 2 * np.pi * np.arange(L) / L
    single_particle_energies = -2 * ed.t * np.cos(ks)
    single_particle_energies.sort()

    # Ground state energy is sum of lowest N single-particle energies
    E0_exact = 2 * np.sum(single_particle_energies[:N//2])  # Factor of 2 for spin

    print(f"\nComparison with exact result (U=0):")
    print(f"  ED energy:    E0 = {E0:.10f}")
    print(f"  Exact energy: E0 = {E0_exact:.10f}")
    print(f"  Difference:  ΔE = {abs(E0 - E0_exact):.2e}")

    assert abs(E0 - E0_exact) < 1e-10, "U=0 energy doesn't match free fermions!"

    print("\n" + "="*60)
    print("Testing HubbardED with U≠0")
    print("="*60)

    # Test 2: U≠0 case
    ed_int = HubbardED(L, N//2, N//2, t=1.0, U=4.0, pbc=True)
    E0_int, _ = ed_int.solve_ground_state()
    E0_int = E0_int[0]  # Extract scalar from array

    print(f"\nWith interactions (U=4.0):")
    print(f"  Ground state energy: E0 = {E0_int:.10f}")
    print(f"  Energy per site: E0/L = {E0_int/L:.10f}")

    # Check that interaction increases energy
    assert E0_int > E0, "Interaction should increase ground state energy!"

    print("\n✓ All tests passed!")


if __name__ == "__main__":
    test_hamiltonian()
