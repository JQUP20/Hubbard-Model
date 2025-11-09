"""
Single-particle Green's function and spectral function calculations.

This module implements:
- Single-particle Green's function G(k,ω)
- Spectral function A(k,ω) = -Im[G(k,ω)]/π
- Momentum-resolved spectral properties

The Green's function is calculated using the Lehmann representation:
G(k,ω) = ∑_n |⟨n|c_k|0⟩|² / (ω - E_n + E_0 + iη)
       + ∑_m |⟨m|c†_k|0⟩|² / (ω + E_m - E_0 + iη)

where |0⟩ is the ground state.
"""

import numpy as np
from scipy.sparse import csc_matrix
from typing import Tuple, List, Optional
from .hamiltonian import HubbardED
from .basis import FockBasis
from tqdm import tqdm


class GreensFunction:
    """
    Calculator for single-particle Green's function and spectral properties.
    """

    def __init__(self, ed_solver: HubbardED, eta: float = 0.1):
        """
        Initialize Green's function calculator.

        Args:
            ed_solver: HubbardED instance with solved ground state
            eta: Broadening parameter for delta functions (default: 0.1)
        """
        self.ed = ed_solver
        self.L = ed_solver.L
        self.eta = eta
        self.basis = ed_solver.basis

        # Ground state info
        self.E0, self.psi0 = ed_solver.get_ground_state()

    def create_annihilation_operator(self, k: float, spin: str = 'up') -> csc_matrix:
        """
        Create momentum-space annihilation operator c_k,σ.

        c_k,σ = (1/√L) ∑_j e^{-ikj} c_{j,σ}

        Args:
            k: Momentum value
            spin: 'up' or 'down'

        Returns:
            Annihilation operator matrix in N-1 particle sector
        """
        # Need to create operator that maps from N-particle to (N-1)-particle space
        N_up_new = self.ed.N_up - 1 if spin == 'up' else self.ed.N_up
        N_down_new = self.ed.N_down - 1 if spin == 'down' else self.ed.N_down

        if N_up_new < 0 or N_down_new < 0:
            # Cannot annihilate if no particles of that spin
            return None

        # Create basis for N-1 system
        basis_new = FockBasis(self.L, N_up_new, N_down_new)
        dim_old = len(self.basis)
        dim_new = len(basis_new)

        # Build operator matrix
        from scipy.sparse import lil_matrix
        c_k = lil_matrix((dim_new, dim_old), dtype=complex)

        # Fourier phase factor
        phase_factor = 1.0 / np.sqrt(self.L)

        # Loop over all states in old basis
        for idx_old in range(dim_old):
            up_state, down_state = self.basis.get_state(idx_old)

            # Try annihilating at each site
            for j in range(self.L):
                if spin == 'up':
                    # Check if site j is occupied by up spin
                    if not (up_state & (1 << j)):
                        continue
                    # Remove particle
                    up_state_new, sign = self.basis.annihilate_fermion(up_state, j)
                    down_state_new = down_state
                else:  # spin == 'down'
                    if not (down_state & (1 << j)):
                        continue
                    down_state_new, sign = self.basis.annihilate_fermion(down_state, j)
                    up_state_new = up_state

                if sign == 0:
                    continue

                # Find index in new basis
                try:
                    idx_new = basis_new.state_to_index(up_state_new, down_state_new)
                    # Add momentum phase and Fourier factor
                    phase = np.exp(-1j * k * j)
                    c_k[idx_new, idx_old] += sign * phase * phase_factor
                except KeyError:
                    continue

        return c_k.tocsc(), basis_new

    def create_creation_operator(self, k: float, spin: str = 'up') -> csc_matrix:
        """
        Create momentum-space creation operator c†_k,σ.

        c†_k,σ = (1/√L) ∑_j e^{ikj} c†_{j,σ}

        Args:
            k: Momentum value
            spin: 'up' or 'down'

        Returns:
            Creation operator matrix in N+1 particle sector
        """
        # Need to create operator that maps from N-particle to (N+1)-particle space
        N_up_new = self.ed.N_up + 1 if spin == 'up' else self.ed.N_up
        N_down_new = self.ed.N_down + 1 if spin == 'down' else self.ed.N_down

        if N_up_new > self.L or N_down_new > self.L:
            # Cannot create if all sites occupied
            return None

        # Create basis for N+1 system
        basis_new = FockBasis(self.L, N_up_new, N_down_new)
        dim_old = len(self.basis)
        dim_new = len(basis_new)

        # Build operator matrix
        from scipy.sparse import lil_matrix
        c_dag_k = lil_matrix((dim_new, dim_old), dtype=complex)

        # Fourier phase factor
        phase_factor = 1.0 / np.sqrt(self.L)

        # Loop over all states in old basis
        for idx_old in range(dim_old):
            up_state, down_state = self.basis.get_state(idx_old)

            # Try creating at each site
            for j in range(self.L):
                if spin == 'up':
                    # Check if site j is empty for up spin
                    if up_state & (1 << j):
                        continue
                    # Add particle
                    up_state_new, sign = self.basis.create_fermion(up_state, j)
                    down_state_new = down_state
                else:  # spin == 'down'
                    if down_state & (1 << j):
                        continue
                    down_state_new, sign = self.basis.create_fermion(down_state, j)
                    up_state_new = up_state

                if sign == 0:
                    continue

                # Find index in new basis
                try:
                    idx_new = basis_new.state_to_index(up_state_new, down_state_new)
                    # Add momentum phase and Fourier factor
                    phase = np.exp(1j * k * j)
                    c_dag_k[idx_new, idx_old] += sign * phase * phase_factor
                except KeyError:
                    continue

        return c_dag_k.tocsc(), basis_new

    def calculate_spectral_function(self, k_points: np.ndarray,
                                   omega_points: np.ndarray,
                                   spin: str = 'up',
                                   n_excited: int = 20) -> np.ndarray:
        """
        Calculate spectral function A(k,ω) using Lehmann representation.

        A(k,ω) = -Im[G(k,ω)]/π

        where G(k,ω) has two parts:
        - Particle addition: ∑_m |⟨m|c†_k|0⟩|² / (ω - (E_m - E_0) + iη)
        - Particle removal: ∑_n |⟨n|c_k|0⟩|² / (ω + (E_n - E_0) + iη)

        Args:
            k_points: Array of momentum points
            omega_points: Array of frequency points
            spin: 'up' or 'down'
            n_excited: Number of excited states to include

        Returns:
            A(k,ω): Array of shape (len(k_points), len(omega_points))
        """
        A_kw = np.zeros((len(k_points), len(omega_points)))

        print(f"\nCalculating spectral function A(k,ω) for {spin} spin...")
        print(f"k-points: {len(k_points)}, ω-points: {len(omega_points)}")

        for ik, k in enumerate(tqdm(k_points, desc="k-points")):
            # === Particle Removal Part (c_k |0⟩) ===
            result = self.create_annihilation_operator(k, spin)
            if result is not None:
                c_k, basis_minus = result

                # Create Hamiltonian for N-1 system
                from .hamiltonian import HubbardED
                ed_minus = HubbardED(
                    L=self.L,
                    N_up=basis_minus.N_up,
                    N_down=basis_minus.N_down,
                    t=self.ed.t,
                    U=self.ed.U,
                    periodic=self.ed.periodic
                )

                # Get excited states
                if n_excited < len(basis_minus):
                    from scipy.sparse.linalg import eigsh
                    energies_minus, states_minus = eigsh(
                        ed_minus.H, k=n_excited, which='SA'
                    )
                else:
                    from scipy.sparse.linalg import eigsh
                    energies_minus, states_minus = eigsh(
                        ed_minus.H, k=min(n_excited, len(basis_minus)-2), which='SA'
                    )

                # Calculate overlaps |⟨n|c_k|0⟩|²
                c_k_psi0 = c_k.dot(self.psi0)
                overlaps = np.abs(states_minus.T.conj().dot(c_k_psi0))**2

                # Add contributions to A(k,ω)
                for n, (E_n, overlap) in enumerate(zip(energies_minus, overlaps)):
                    # Lorentzian broadening
                    omega_n = -(E_n - self.E0)  # Removal energy
                    for iw, omega in enumerate(omega_points):
                        lorentzian = self.eta / (np.pi * ((omega - omega_n)**2 + self.eta**2))
                        A_kw[ik, iw] += overlap * lorentzian

            # === Particle Addition Part (c†_k |0⟩) ===
            result = self.create_creation_operator(k, spin)
            if result is not None:
                c_dag_k, basis_plus = result

                # Create Hamiltonian for N+1 system
                ed_plus = HubbardED(
                    L=self.L,
                    N_up=basis_plus.N_up,
                    N_down=basis_plus.N_down,
                    t=self.ed.t,
                    U=self.ed.U,
                    periodic=self.ed.periodic
                )

                # Get excited states
                if n_excited < len(basis_plus):
                    from scipy.sparse.linalg import eigsh
                    energies_plus, states_plus = eigsh(
                        ed_plus.H, k=n_excited, which='SA'
                    )
                else:
                    from scipy.sparse.linalg import eigsh
                    energies_plus, states_plus = eigsh(
                        ed_plus.H, k=min(n_excited, len(basis_plus)-2), which='SA'
                    )

                # Calculate overlaps |⟨m|c†_k|0⟩|²
                c_dag_k_psi0 = c_dag_k.dot(self.psi0)
                overlaps = np.abs(states_plus.T.conj().dot(c_dag_k_psi0))**2

                # Add contributions to A(k,ω)
                for m, (E_m, overlap) in enumerate(zip(energies_plus, overlaps)):
                    # Lorentzian broadening
                    omega_m = E_m - self.E0  # Addition energy
                    for iw, omega in enumerate(omega_points):
                        lorentzian = self.eta / (np.pi * ((omega - omega_m)**2 + self.eta**2))
                        A_kw[ik, iw] += overlap * lorentzian

        return A_kw

    def calculate_momentum_distribution(self, spin: str = 'up') -> np.ndarray:
        """
        Calculate momentum distribution n(k) = ⟨c†_k c_k⟩.

        Args:
            spin: 'up' or 'down'

        Returns:
            n(k) for k in Brillouin zone
        """
        # Momentum points in 1st Brillouin zone
        k_points = 2 * np.pi * np.arange(self.L) / self.L

        n_k = np.zeros(self.L)

        for ik, k in enumerate(k_points):
            # Build c†_k c_k operator
            # This doesn't change particle number, so stays in same Hilbert space
            from scipy.sparse import lil_matrix
            n_k_op = lil_matrix((len(self.basis), len(self.basis)), dtype=complex)

            for j in range(self.L):
                for i in range(self.L):
                    # c†_{i,σ} c_{j,σ} with momentum phases
                    phase = np.exp(1j * k * (i - j)) / self.L

                    # Build the operator in the many-body basis
                    for idx in range(len(self.basis)):
                        up_state, down_state = self.basis.get_state(idx)

                        if spin == 'up':
                            state = up_state
                        else:
                            state = down_state

                        # Check if can hop from j to i
                        if not (state & (1 << j)):
                            continue
                        if state & (1 << i):
                            continue

                        # Perform hop
                        new_state, sign = self.basis.hop_fermion(state, j, i)
                        if sign == 0:
                            continue

                        # Find new state index
                        if spin == 'up':
                            new_up_state = new_state
                            new_down_state = down_state
                        else:
                            new_up_state = up_state
                            new_down_state = new_state

                        idx_new = self.basis.state_to_index(new_up_state, new_down_state)
                        n_k_op[idx_new, idx] += sign * phase

            # Calculate expectation value
            n_k[ik] = np.real(self.psi0.conj().dot(n_k_op.dot(self.psi0)))

        return k_points, n_k


def plot_spectral_function(k_points: np.ndarray, omega_points: np.ndarray,
                          A_kw: np.ndarray, U: float, L: int,
                          save_path: Optional[str] = None):
    """
    Plot spectral function A(k,ω) as a 2D color map.

    Args:
        k_points: Momentum array
        omega_points: Frequency array
        A_kw: Spectral function array
        U: Interaction strength
        L: System size
        save_path: Path to save figure (optional)
    """
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm

    fig, ax = plt.subplots(figsize=(10, 6))

    # Use logarithmic color scale to see structure
    im = ax.pcolormesh(k_points / np.pi, omega_points,
                       A_kw.T, shading='auto',
                       cmap='hot', norm=LogNorm(vmin=1e-3, vmax=A_kw.max()))

    ax.set_xlabel(r'Momentum $k/\pi$', fontsize=14)
    ax.set_ylabel(r'Energy $\omega/t$', fontsize=14)
    ax.set_title(f'Spectral Function $A(k,\omega)$ for 1D Hubbard Model\n' +
                 f'$L={L}$, $U/t={U}$', fontsize=14)

    # Add colorbar
    cbar = plt.colorbar(im, ax=ax)
    cbar.set_label(r'$A(k,\omega)$ [arb. units]', fontsize=12)

    # Add zero energy line
    ax.axhline(y=0, color='cyan', linestyle='--', alpha=0.5, linewidth=1)

    plt.tight_layout()

    if save_path:
        plt.savefig(save_path, dpi=300, bbox_inches='tight')
        plt.savefig(save_path.replace('.pdf', '.png'), dpi=150, bbox_inches='tight')

    return fig, ax
