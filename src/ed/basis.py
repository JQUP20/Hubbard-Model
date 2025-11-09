"""
Fock space basis construction for Hubbard model using binary representation.

The basis states are represented using binary integers where each bit
represents the occupation of a site. For example, for L=4:
    |1010⟩ is represented as integer 10 (binary 1010b)

This representation allows for efficient bit operations.
"""

import numpy as np
from typing import List, Tuple
from itertools import combinations


class FockBasis:
    """
    Construct Fock basis for a given particle number sector.

    Attributes:
        L (int): Number of sites
        N_up (int): Number of spin-up electrons
        N_down (int): Number of spin-down electrons
        up_states (np.ndarray): Array of basis states for spin-up
        down_states (np.ndarray): Array of basis states for spin-down
        dim (int): Dimension of Hilbert space
    """

    def __init__(self, L: int, N_up: int, N_down: int):
        """
        Initialize Fock basis.

        Args:
            L: Number of sites
            N_up: Number of spin-up electrons
            N_down: Number of spin-down electrons
        """
        self.L = L
        self.N_up = N_up
        self.N_down = N_down

        # Generate basis states
        self.up_states = self._generate_states(L, N_up)
        self.down_states = self._generate_states(L, N_down)

        self.dim = len(self.up_states) * len(self.down_states)

        # Create lookup dictionaries for fast index finding
        self.up_state_to_index = {state: i for i, state in enumerate(self.up_states)}
        self.down_state_to_index = {state: i for i, state in enumerate(self.down_states)}

    def _generate_states(self, L: int, N: int) -> np.ndarray:
        """
        Generate all basis states with N particles on L sites.

        Uses combination of bit positions to create all valid states.

        Args:
            L: Number of sites
            N: Number of particles

        Returns:
            Array of integers representing basis states
        """
        if N > L:
            return np.array([], dtype=np.uint64)

        states = []
        # Iterate over all combinations of N occupied sites
        for occupied_sites in combinations(range(L), N):
            # Create binary representation
            state = 0
            for site in occupied_sites:
                state |= (1 << site)
            states.append(state)

        return np.array(states, dtype=np.uint64)

    def get_index(self, up_state: int, down_state: int) -> int:
        """
        Get the index of a state in the full Hilbert space.

        Args:
            up_state: Spin-up configuration
            down_state: Spin-down configuration

        Returns:
            Index in the combined basis, or -1 if state not found
        """
        up_idx = self.up_state_to_index.get(up_state, -1)
        down_idx = self.down_state_to_index.get(down_state, -1)

        if up_idx == -1 or down_idx == -1:
            return -1

        return up_idx * len(self.down_states) + down_idx

    def get_state(self, index: int) -> Tuple[int, int]:
        """
        Get the (up_state, down_state) corresponding to an index.

        Args:
            index: Index in the combined basis

        Returns:
            Tuple of (up_state, down_state)
        """
        up_idx = index // len(self.down_states)
        down_idx = index % len(self.down_states)
        return self.up_states[up_idx], self.down_states[down_idx]

    @staticmethod
    def popcount(x: int) -> int:
        """
        Count the number of 1 bits in an integer (population count).

        Args:
            x: Integer to count bits in

        Returns:
            Number of 1 bits
        """
        return bin(x).count('1')

    @staticmethod
    def is_occupied(state: int, site: int) -> bool:
        """
        Check if a site is occupied in a given state.

        Args:
            state: Binary representation of the state
            site: Site index to check

        Returns:
            True if site is occupied
        """
        return bool(state & (1 << site))

    @staticmethod
    def hop_fermion(state: int, from_site: int, to_site: int) -> Tuple[int, int]:
        """
        Hop a fermion from one site to another, computing the sign.

        Returns the new state and the fermion sign from anticommutation.

        Args:
            state: Initial state
            from_site: Site to hop from
            to_site: Site to hop to

        Returns:
            Tuple of (new_state, sign), where sign is ±1.
            Returns (0, 0) if hop is invalid.
        """
        # Check if from_site is occupied and to_site is empty
        if not (state & (1 << from_site)):
            return 0, 0
        if state & (1 << to_site):
            return 0, 0

        # Calculate fermion sign
        # Count number of occupied sites between from_site and to_site
        min_site = min(from_site, to_site)
        max_site = max(from_site, to_site)

        # Mask to count particles between the two sites
        mask = ((1 << max_site) - 1) ^ ((1 << (min_site + 1)) - 1)
        n_between = FockBasis.popcount(state & mask)

        sign = 1 if n_between % 2 == 0 else -1

        # Create new state
        new_state = state ^ (1 << from_site) ^ (1 << to_site)

        return new_state, sign

    @staticmethod
    def annihilate_fermion(state: int, site: int) -> Tuple[int, int]:
        """
        Annihilate a fermion at a given site, computing the sign.

        Args:
            state: Initial state
            site: Site to annihilate at

        Returns:
            Tuple of (new_state, sign), where sign is ±1.
            Returns (0, 0) if site is empty.
        """
        # Check if site is occupied
        if not (state & (1 << site)):
            return 0, 0

        # Calculate fermion sign (count particles to the left)
        mask = (1 << site) - 1
        n_left = FockBasis.popcount(state & mask)
        sign = 1 if n_left % 2 == 0 else -1

        # Remove particle
        new_state = state ^ (1 << site)

        return new_state, sign

    @staticmethod
    def create_fermion(state: int, site: int) -> Tuple[int, int]:
        """
        Create a fermion at a given site, computing the sign.

        Args:
            state: Initial state
            site: Site to create at

        Returns:
            Tuple of (new_state, sign), where sign is ±1.
            Returns (0, 0) if site is already occupied.
        """
        # Check if site is empty
        if state & (1 << site):
            return 0, 0

        # Calculate fermion sign (count particles to the left)
        mask = (1 << site) - 1
        n_left = FockBasis.popcount(state & mask)
        sign = 1 if n_left % 2 == 0 else -1

        # Add particle
        new_state = state | (1 << site)

        return new_state, sign

    def state_to_index(self, up_state: int, down_state: int) -> int:
        """
        Get the index of a state in the full Hilbert space.

        This is an alias for get_index() but raises KeyError if not found,
        which is more convenient for some use cases.

        Args:
            up_state: Spin-up configuration
            down_state: Spin-down configuration

        Returns:
            Index in the combined basis

        Raises:
            KeyError: If state not found in basis
        """
        idx = self.get_index(up_state, down_state)
        if idx == -1:
            raise KeyError(f"State not found in basis: up={bin(up_state)}, down={bin(down_state)}")
        return idx

    def __repr__(self) -> str:
        return (f"FockBasis(L={self.L}, N_up={self.N_up}, N_down={self.N_down}, "
                f"dim={self.dim})")

    def print_state(self, up_state: int, down_state: int) -> str:
        """
        Return a human-readable representation of a state.

        Args:
            up_state: Spin-up configuration
            down_state: Spin-down configuration

        Returns:
            String representation like "|↑↓·↑⟩"
        """
        result = "|"
        for i in range(self.L):
            up = self.is_occupied(up_state, i)
            down = self.is_occupied(down_state, i)
            if up and down:
                result += "↑↓"
            elif up:
                result += "↑·"
            elif down:
                result += "·↓"
            else:
                result += "··"
        result += "⟩"
        return result


def test_basis():
    """Test the FockBasis implementation."""
    print("Testing FockBasis...")

    # Test 1: Small system
    L, N_up, N_down = 4, 2, 2
    basis = FockBasis(L, N_up, N_down)
    print(f"\n{basis}")
    print(f"Dimension: {basis.dim}")
    print(f"Expected: C(4,2) × C(4,2) = 6 × 6 = 36")
    assert basis.dim == 36, "Dimension mismatch!"

    # Test 2: Print some states
    print("\nFirst few states:")
    for i in range(min(5, basis.dim)):
        up_state, down_state = basis.get_state(i)
        print(f"  State {i}: {basis.print_state(up_state, down_state)}")

    # Test 3: Hopping operation
    print("\nTesting hopping:")
    state = 0b1010  # |1010⟩
    print(f"  Initial state: {bin(state)}")
    new_state, sign = FockBasis.hop_fermion(state, 1, 0)
    print(f"  Hop 1→0: {bin(new_state)}, sign={sign}")
    assert new_state == 0b1001, "Hopping failed!"

    # Test 4: Half-filling
    L = 6
    basis_half = FockBasis(L, L//2, L//2)
    print(f"\nHalf-filling system (L={L}):")
    print(f"  {basis_half}")
    print(f"  Hilbert space dimension: {basis_half.dim}")

    print("\n✓ All tests passed!")


if __name__ == "__main__":
    test_basis()
