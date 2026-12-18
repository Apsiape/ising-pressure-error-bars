# Calculations for Error bars for the critical Ising pressure

Use Python 3.13 with its standard library and PowerShell 7. Run these commands in the directory containing the programs, with assertions enabled. All calculations below are offline.

```text
python -I -B current_check.py
python -I -B spin_check.py
python -I -B offsets.py
python -I -B binary.py
python -I -B outward.py
pwsh -NoProfile -File ledger.ps1
```

Each command prints its results. Compare with the text file of the same stem in `expected`, allowing for platform line endings.

- `current_check.py` sums the three edge multiplicity classes with rational weights, tests the source switch and the two-side comparison, and computes the Cauchy inverse and determinant.
- `spin_check.py` uses integer spin weights, connected partitions, fraction-free determinants and directed decimal division. It also tests the conditional edge identity on all 11,664 assignments of edge types and marked sets on four vertices.
- `offsets.py` uses integer numerators to test the signed trace-offset identities, monotonicity and norm estimates for orders 1 through 64. The threshold tests square positive quantities to compare them as integers.
- `binary.py` uses fixed-point intervals in units of 2^(-180) with explicit series tails. `outward.py` uses outward rounding on IEEE binary64 systems and rational brackets for roots. The two methods use different series and both test the uniform Toeplitz estimates, temperature errors, crossings and cubic constants. The circuit in the proof uses divisor 8. The extra divisor 4 and entrywise minor estimates are numerical comparisons only.
- `ledger.ps1` recomputes the collected constants with exact integer powers.

On a triangle with exp(K) = 2 and exp(h) = 3/2 the current and spin programs must give the same eight rational numbers in the order printed by the programs.

```text
15/19 235/271 2705/3523 1279/3523 352/66937 3525/5149 21201/66937 400/5149
```

For an optional comparison of the five public sections of the September 2026 preprint used in the conditional argument, run the following command with network access.

```text
python -I -B source.py
```

The output gives the section names, line counts and SHA-256 digests. The address follows the public main branch, so a changed digest can indicate a later revision. The digests identify source text. The calculations check finite identities and coefficients. The proofs of the uniform bounds and thermodynamic limits are in the paper.
