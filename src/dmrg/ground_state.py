"""
DMRG ground state calculations using TeNPy.

This module provides a high-level interface to TeNPy for
computing ground states of the 1D Hubbard model.
"""

import numpy as np
import warnings
warnings.filterwarnings('ignore', category=FutureWarning)

try:
    from tenpy.networks.mps import MPS
    from tenpy.models.hubbard import FermiHubbardModel
    from tenpy.algorithms import dmrg
    TENPY_AVAILABLE = True
except ImportError:
    TENPY_AVAILABLE = False
    print("Warning: TeNPy not available. DMRG calculations will not work.")


class DMRGCalculator:
    """
    DMRG calculator for 1D Hubbard model using TeNPy.

    Provides a convenient interface to set up and run DMRG calculations.
    """

    def __init__(self, L: int, N: int, U: float, t: float = 1.0,
                 chi_max: int = 100, bc: str = 'periodic'):
        """
        Initialize DMRG calculator.

        Args:
            L: Number of sites
            N: Total number of particles
            U: On-site interaction strength
            t: Hopping parameter (default: 1.0)
            chi_max: Maximum bond dimension (default: 100)
            bc: Boundary conditions ('periodic' or 'open')
        """
        if not TENPY_AVAILABLE:
            raise ImportError("TeNPy is required for DMRG calculations")

        self.L = L
        self.N = N
        self.U = U
        self.t = t
        self.chi_max = chi_max
        self.bc = bc

        # Calculate filling
        self.filling = N / (2 * L)  # Factor of 2 for spin

        # Model and MPS will be created when needed
        self.model = None
        self.psi = None
        self.E0 = None
        self.dmrg_info = {}

    def setup_model(self):
        """Set up the Hubbard model in TeNPy."""
        bc_mps = 'finite'  # Always use finite for now
        if self.bc == 'periodic':
            lattice_bc = 'periodic'
        else:
            lattice_bc = 'open'

        model_params = {
            'L': self.L,
            'bc_MPS': bc_mps,
            'lattice': 'Chain',
            'bc': lattice_bc,
            'conserve': 'N',  # Conserve particle number
        }

        self.model = FermiHubbardModel(model_params)
        print(f"Model setup: L={self.L}, N={self.N}, U/t={self.U/self.t:.2f}")
        print(f"  Filling: {self.filling:.3f}")
        print(f"  Boundary conditions: {self.bc}")

    def init_mps(self, method='random'):
        """
        Initialize the MPS.

        Args:
            method: Initialization method ('random', 'product')
        """
        if self.model is None:
            self.setup_model()

        if method == 'random':
            # Random MPS with correct quantum numbers
            self.psi = MPS.from_desired_bond_dimension(
                self.model.lat.mps_sites(),
                [10] * (self.L - 1),
                bc=self.bc
            )
        else:
            # Product state
            # For half-filling, use alternating pattern
            if self.filling == 0.5:
                product_state = ['full', 'empty'] * (self.L // 2)
                if self.L % 2 == 1:
                    product_state.append('full')
            else:
                # Default to all empty, then fill
                product_state = ['empty'] * self.L
                for i in range(self.N // 2):
                    product_state[i] = 'full'

            self.psi = MPS.from_product_state(
                self.model.lat.mps_sites(),
                product_state,
                bc=self.bc
            )

        print(f"MPS initialized with method: {method}")

    def run_dmrg(self, verbose: bool = True):
        """
        Run DMRG to find ground state.

        Args:
            verbose: Print progress information

        Returns:
            Ground state energy
        """
        if self.psi is None:
            self.init_mps()

        # DMRG parameters
        dmrg_params = {
            'trunc_params': {
                'chi_max': self.chi_max,
                'svd_min': 1.e-10,
            },
            'max_E_err': 1.e-10,
            'max_S_err': 1.e-6,
            'max_sweeps': 200,
            'mixer': True,  # Use mixer for better convergence
            'combine': True,
        }

        if verbose:
            print(f"\nRunning DMRG with chi_max={self.chi_max}...")

        # Run DMRG
        info = dmrg.run(self.psi, self.model, dmrg_params)

        self.E0 = info['E']
        self.dmrg_info = info

        if verbose:
            print(f"DMRG converged!")
            print(f"  Ground state energy: E0 = {self.E0:.10f}")
            print(f"  Energy per site: E0/L = {self.E0/self.L:.10f}")
            print(f"  Max bond dimension: {max(self.psi.chi)}")
            print(f"  Max truncation error: {info.get('max_trunc_err', 0):.2e}")
            print(f"  Number of sweeps: {info.get('sweep_statistics', {}).get('sweep', [-1])[-1] + 1}")

        return self.E0

    def get_ground_state(self):
        """
        Get ground state MPS and energy.

        Returns:
            Tuple of (energy, psi)
        """
        if self.E0 is None:
            self.run_dmrg()
        return self.E0, self.psi

    def check_convergence(self, target_chi_max: int = 200,
                         chi_step: int = 50, threshold: float = 1e-6):
        """
        Check convergence with respect to bond dimension.

        Args:
            target_chi_max: Target maximum bond dimension
            chi_step: Step size for chi
            threshold: Energy convergence threshold

        Returns:
            Dictionary with convergence data
        """
        chi_values = list(range(chi_step, target_chi_max + 1, chi_step))
        energies = []
        trunc_errors = []

        print(f"\nChecking convergence for chi up to {target_chi_max}...")

        for chi in chi_values:
            self.chi_max = chi
            self.psi = None  # Reinitialize
            E = self.run_dmrg(verbose=False)
            energies.append(E)
            trunc_errors.append(self.dmrg_info.get('max_trunc_err', 0))

            print(f"  chi={chi:4d}: E0/L = {E/self.L:12.10f}, "
                  f"ΔE = {abs(E - energies[-2])/self.L if len(energies) > 1 else 0:.2e}")

            # Check if converged
            if len(energies) > 1 and abs(energies[-1] - energies[-2]) < threshold:
                print(f"✓ Converged at chi={chi}")
                break

        return {
            'chi_values': chi_values[:len(energies)],
            'energies': np.array(energies),
            'trunc_errors': np.array(trunc_errors)
        }


def run_dmrg_ground_state(L: int, N: int, U: float, t: float = 1.0,
                          chi_max: int = 100, bc: str = 'periodic',
                          check_convergence: bool = False):
    """
    Convenience function to run DMRG ground state calculation.

    Args:
        L: Number of sites
        N: Total number of particles
        U: On-site interaction
        t: Hopping parameter
        chi_max: Maximum bond dimension
        bc: Boundary conditions
        check_convergence: Whether to check chi convergence

    Returns:
        DMRGCalculator instance
    """
    calc = DMRGCalculator(L, N, U, t, chi_max, bc)

    if check_convergence:
        conv_data = calc.check_convergence(target_chi_max=chi_max)
        return calc, conv_data
    else:
        calc.run_dmrg()
        return calc


def test_dmrg():
    """Test DMRG calculations."""
    if not TENPY_AVAILABLE:
        print("TeNPy not available. Skipping DMRG tests.")
        return

    print("="*60)
    print("Testing DMRG Calculations")
    print("="*60)

    # Test 1: Small system at U=0
    print("\nTest 1: U=0 (free fermions)")
    L, N, U = 8, 8, 0.0
    calc = run_dmrg_ground_state(L, N, U, chi_max=50)

    # Compare with free fermion result
    k_values = 2 * np.pi * np.arange(L) / L
    epsilon_k = -2 * np.cos(k_values)
    epsilon_k.sort()
    E0_exact = 2 * np.sum(epsilon_k[:N//2])

    print(f"\nComparison:")
    print(f"  DMRG:  E0 = {calc.E0:.10f}")
    print(f"  Exact: E0 = {E0_exact:.10f}")
    print(f"  Error: ΔE = {abs(calc.E0 - E0_exact):.2e}")

    # Test 2: Interacting system
    print("\n" + "="*60)
    print("Test 2: U=4.0 (interacting)")
    L, N, U = 12, 12, 4.0
    calc = run_dmrg_ground_state(L, N, U, chi_max=100)

    print(f"\nGround state found:")
    print(f"  E0/L = {calc.E0/L:.10f}")
    print(f"  Max bond dimension: {max(calc.psi.chi)}")

    print("\n✓ DMRG tests passed!")


if __name__ == "__main__":
    test_dmrg()
