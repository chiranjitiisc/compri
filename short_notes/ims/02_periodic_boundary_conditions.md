# 02 · Periodic Boundary Conditions (PBC)

*Source: Lec 3 "Calculation of Energy/Forces".*

## What problem are we solving?
We can simulate about $10^3$–$10^6$ molecules, but a real sample has about $10^{23}$. In a small box, a large fraction of the molecules sit at the **surface**, so we would be computing surface properties instead of bulk ones.

**Derivation (surface fraction).** For a box of side $L$, surface $\sim L^2$ and volume $\sim L^3$:
$$
\frac{\text{surface molecules}}{\text{all molecules}}\sim\frac{L^2}{L^3}=\frac1L\sim\frac{1}{N^{1/3}}
$$

| $N$ | surface fraction |
|---|---|
| $10^{23}$ | $\sim10^{-7}$–$10^{-8}$ |
| $10^{6}$ | $\sim10^{-2}$ |

So a $10^6$-molecule box differs from bulk even with the correct model. The fix is PBC.

## The idea

```
 +-----+-----+-----+
 | . : | . : | . : |
 |  .  |  .  |  .  |      the central box (red in your notes)
 +-----+=====+-----+      is copied in all 3 directions
 | . : ‖ . : ‖ . : |
 |  .  ‖  •→ ‖  .  |  ← when • leaves on the right,
 +-----+=====+-----+     its image enters on the left
 | . : | . : | . : |
 +-----+-----+-----+
```
- The box is replicated infinitely in $x$, $y$ and $z$. Every molecule is surrounded by others, so there are **no surfaces**.
- Every image copies the motion of its original. Box walls are imaginary.
- We **store only the central box**. When a molecule leaves, it is put back in through the opposite face.

## Implementation (box from $-L/2$ to $L/2$)
$$
x \leftarrow x - L\cdot\text{ANINT}\!\left(\frac{x}{L}\right)\quad(\text{same for }y,z)
$$
ANINT = nearest integer, e.g. ANINT(2.3) = 2, ANINT(5.7) = 6. In Python: `x -= L*np.round(x/L)`.

**Worked example (from notes):** $L=5$, the atom moves from $x=2.0$ to $x=3.0$ (outside $+2.5$):
$$
x = 3.0 - 5.0\cdot\text{ANINT}(0.6) = 3.0-5.0 = -2.0 \;\checkmark
$$
For a box from $0$ to $L$, use `x -= L*np.floor(x/L)` instead.

## Energy under PBC
Each atom interacts with all other atoms **and all their images**:
$$
U=\frac12\sum_{i=1}^{N}\sum_{\substack{j=1\\ j\ne i}}^{\infty}u(r_{ij})=\frac12\sum_i u_i
$$
The upper limit is $\infty$ because of the images. This sum is split at a cutoff $r_c$:
- $r_{ij}\le r_c$: computed explicitly with the **minimum image convention** (next note)
- $r_{ij}>r_c$: handled analytically with **long-range corrections**

## Rules and side effects
- **Cutoff:** $r_c\le L/2$, so that at most one image of each atom lies within $r_c$.
- The box must be larger than the range of the correlations you care about. Fluctuations with wavelength $>L$ are missing (finite-size effects).
- PBC imposes an artificial periodicity, which matters near phase transitions and for long-wavelength properties.
- NPT and Ewald use **scaled coordinates** $\vec s=\vec r/L\in[-\tfrac12,\tfrac12)$.

## Exam points
- Why PBC: surface fraction $\sim N^{-1/3}$.
- Be able to write the ANINT wrap and do the 1D example.
- PBC alone does not tell you which image to use. That is the minimum image convention.
