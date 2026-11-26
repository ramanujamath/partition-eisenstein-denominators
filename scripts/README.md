# Supplementary verification scripts

Pure Python 3 (no external packages). Run from this folder.

| Script | Paper | Checks |
|---|---|---|
| `denominators.py 5 7 11 13` | I | Least denominator exponent d_{l,a} (Table 1) and the A_13 example |
| `factor_counts.py` | III | Eisenstein factor counts e_a(F_{u l}) (Table 1) |
| `overpartitions_prime_square.py` | II | Prime-square lift (Theorem A) for overpartitions, l = 5, 7, 11, 13 |
| `identities.py` | I, III | Inverse bracket identity, Euler-transformation identity, residue identity, resonant-row inverse |
| `hecke.py` | — | Shared library: Eisenstein series, Delta, brackets F_r, Hecke images, lattice test |

Lattice membership is tested against the triangular integral basis Delta^j E_4^a E_6^b using more
coefficients than the Sturm bound in every case. The proofs in the papers do not depend on these scripts.
