# Partition progressions and Eisenstein denominators modulo prime powers

Three companion papers on explicit congruences for Ramanujan's partition progression series

$$A_\ell=\prod_{n\ge1}(1-q^{\ell n})\sum_{n\ge0}p\big(\ell n-\tfrac{\ell^2-1}{24}\big)q^n$$

modulo powers of a prime $\ell$.

## Main result (Part I)

Modulo $\ell^a$, $A_\ell \equiv G/E_{\ell-1}^{\,d}$ with $G$ a level-one modular form of weight $d(\ell-1)$.
With $k=(\ell-1)/2$, the least exponent $d_{\ell,a}$ satisfies

- $d_{\ell,a}\le a$ for $a<k$ (conjecturally $=a$),
- $d_{\ell,k}=d_{\ell,k+1}=k+1$,
- $d_{\ell,k+2}=k+3$ for $\ell\ge7$.

The first jump comes from $E_2$, the one theta moment that no Rankin–Cohen bracket replaces. The second comes
from the residue $-2\ell^3E_4^{\ell}$ of the Hecke image $F_{2\ell}|T_\ell$.

## Contents

| Folder | Paper |
|---|---|
| [`part1/`](part1) | **How many Eisenstein denominators does a partition progression need?** The main theorem, its mechanism, and tables for $\ell\le17$. |
| [`part2/`](part2) | **Prime-power numerators for reciprocal theta series.** Lifts Wang's construction to $\ell^a$ for 14 eta-quotients (overpartitions, pod, …), plus the weighted-trace congruence mod $\ell^2$. |
| [`part3/`](part3) | **Eisenstein factors in Hecke images of Rankin–Cohen brackets.** Exact factor counts, the residue $\ell^{2u-1}J_u^{\ell}$ at precision $\ell^{2u}$, and a conjectured profile. |
| [`scripts/`](scripts) | Pure-Python verification scripts for every table and numerical check. |

Each paper folder contains the PDF and its LaTeX source. Build with `latexmk -pdf paperN.tex`.

Part I uses one result from Part III (Corollary 1.2).

## Author

Anonymous
