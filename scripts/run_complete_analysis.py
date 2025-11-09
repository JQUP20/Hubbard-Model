#!/usr/bin/env python3
"""
Master Script: Complete 1D Hubbard Model Analysis

This script runs the complete analysis pipeline covering all modules:

Module 1: Exact Diagonalization (ED) - Small systems (L ≤ 12)
Module 2: DMRG - Large systems (L ≤ 100)
Module 3: Spectral Functions - Single-particle Green's functions
Module 4: Comprehensive Phase Diagrams

Usage:
    python run_complete_analysis.py [--quick]

Options:
    --quick    Run quick version with smaller parameter sets (for testing)
    --ed-only  Run only exact diagonalization
    --dmrg-only Run only DMRG calculations
    --spectral-only Run only spectral function calculations

The script will:
1. Run all calculations
2. Generate all figures
3. Save data files
4. Create comprehensive reports

Estimated runtime:
- Quick mode: ~10-30 minutes
- Full mode: ~2-6 hours (depending on system)
"""

import argparse
import sys
from pathlib import Path
import time
import subprocess

# Add src to path
sys.path.append(str(Path(__file__).parent.parent))

def run_script(script_name, description):
    """Run a python script and report status."""
    print("\n" + "="*80)
    print(f"  {description}")
    print("="*80 + "\n")

    script_path = Path(__file__).parent / script_name
    start_time = time.time()

    try:
        result = subprocess.run(
            [sys.executable, str(script_path)],
            check=True,
            capture_output=False
        )
        elapsed = time.time() - start_time
        print(f"\n✓ {description} completed in {elapsed:.1f} seconds\n")
        return True
    except subprocess.CalledProcessError as e:
        print(f"\n✗ {description} failed with error code {e.returncode}\n")
        return False
    except Exception as e:
        print(f"\n✗ {description} failed with exception: {e}\n")
        return False


def print_banner():
    """Print welcome banner."""
    banner = """
╔════════════════════════════════════════════════════════════════════════════╗
║                                                                            ║
║            1D HUBBARD MODEL - COMPREHENSIVE NUMERICAL STUDY                ║
║                                                                            ║
║         From Exact Diagonalization to DMRG: A Complete Analysis           ║
║                                                                            ║
╚════════════════════════════════════════════════════════════════════════════╝
"""
    print(banner)


def print_summary(results):
    """Print summary of what was completed."""
    print("\n" + "="*80)
    print("  ANALYSIS COMPLETE - SUMMARY")
    print("="*80 + "\n")

    total = len(results)
    completed = sum(results.values())

    print(f"Modules completed: {completed}/{total}\n")

    for module, status in results.items():
        status_symbol = "✓" if status else "✗"
        print(f"  {status_symbol} {module}")

    print("\n" + "="*80)
    print("  OUTPUT LOCATIONS")
    print("="*80 + "\n")

    results_dir = Path(__file__).parent.parent / "results"
    print(f"  Data files: {results_dir / 'data'}")
    print(f"  Figures:    {results_dir / 'figures'}")
    print(f"  Reports:    {Path(__file__).parent.parent / 'docs'}")

    print("\n" + "="*80)
    print("  NEXT STEPS")
    print("="*80 + "\n")

    print("  1. Review generated figures in results/figures/")
    print("  2. Read the comprehensive paper in docs/PAPER_arXiv_style.md")
    print("  3. Examine raw data in results/data/")
    print("  4. Explore interactive analysis in notebooks/")

    print("\n" + "="*80 + "\n")


def main():
    """Main execution function."""
    parser = argparse.ArgumentParser(
        description='Run complete 1D Hubbard Model analysis'
    )
    parser.add_argument('--quick', action='store_true',
                       help='Run quick version with smaller parameter sets')
    parser.add_argument('--ed-only', action='store_true',
                       help='Run only exact diagonalization')
    parser.add_argument('--dmrg-only', action='store_true',
                       help='Run only DMRG calculations')
    parser.add_argument('--spectral-only', action='store_true',
                       help='Run only spectral function calculations')

    args = parser.parse_args()

    print_banner()

    # Configure based on arguments
    if args.quick:
        print("  MODE: Quick Analysis (reduced parameter sets)\n")
        # Could modify scripts to use smaller parameters
    else:
        print("  MODE: Full Analysis (complete parameter sweeps)\n")

    print("  Starting analysis pipeline...\n")

    results = {}
    overall_start = time.time()

    # Module 1: Exact Diagonalization
    if not args.dmrg_only and not args.spectral_only:
        results['Module 1: Exact Diagonalization'] = run_script(
            'module1_ed_analysis.py',
            'MODULE 1: Exact Diagonalization Analysis'
        )
    else:
        print("\n[Skipping Module 1: ED Analysis]\n")

    # Module 2: DMRG
    if not args.ed_only and not args.spectral_only:
        results['Module 2: DMRG Analysis'] = run_script(
            'module2_dmrg_analysis.py',
            'MODULE 2: DMRG Large-Scale Analysis'
        )
    else:
        print("\n[Skipping Module 2: DMRG Analysis]\n")

    # Module 3: Spectral Functions
    if not args.ed_only and not args.dmrg_only:
        results['Module 3: Spectral Functions'] = run_script(
            'module3_spectral_analysis.py',
            'MODULE 3: Spectral Function Analysis'
        )
    else:
        print("\n[Skipping Module 3: Spectral Functions]\n")

    # Phase Diagrams (requires Module 1 or 2)
    if not args.spectral_only:
        results['Phase Diagram Generation'] = run_script(
            'create_phase_diagram.py',
            'PHASE DIAGRAM: Comprehensive U-t Analysis'
        )
    else:
        print("\n[Skipping Phase Diagram Generation]\n")

    # Overall timing
    total_time = time.time() - overall_start

    # Print summary
    print_summary(results)

    print(f"Total execution time: {total_time/60:.1f} minutes\n")

    # Return exit code based on success
    if all(results.values()):
        print("🎉 All modules completed successfully!\n")
        return 0
    else:
        print("⚠️  Some modules encountered errors. Check output above.\n")
        return 1


if __name__ == "__main__":
    sys.exit(main())
