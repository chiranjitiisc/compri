# 10 · Coordination Number

*Source: Stat_Thermo lec_03 (Topic 3 §4).*

## What problem are we solving?
How many **nearest neighbours** does an atom have? This single number summarises the local packing: close-packed, open network, and so on.

## Derivation
The average number of atoms in a shell at $r$ is $dn=\rho\,g(r)\,4\pi r^2dr$. Add up the shells out to the end of the first peak:
$$\boxed{N_c=\int_0^{r_{\min}}\rho\,g(r)\,4\pi r^2\,dr}$$
$r_{\min}$ is the **first minimum** of $g(r)$, the boundary of the first coordination shell.

**Running coordination number:** $n(R)=4\pi\rho\int_0^Rg(r)\,r^2\,dr$. It has a step-like rise; the shoulder at $r_{\min}$ gives $N_c$.

```
 g(r)                         n(R)
  |   /\                       |          ____/
  |  /  \  _                   |      ___/
 1|_/____\/_\___               |  ___/   ← plateau ≈ N_c
  |/     ↑                     | /
  0      r_min      r          0      r_min       R
```

## Typical values
| System | $N_c$ |
|---|---|
| FCC / HCP crystal | 12 |
| BCC crystal | 8 (+6 just beyond) |
| simple liquid (Ar near the triple point) | about 12 (≈ 10–12) |
| liquid water (O–O) | about 4.4 (tetrahedral network) |

## Worked illustration
Liquid argon has $\rho=0.021$ Å⁻³. Suppose the first shell spans 3.0–5.0 Å with an average $g\approx1.5$:
$$N_c\approx\rho\,\bar g\,\tfrac{4\pi}{3}(5.0^3-3.0^3)=0.021\times1.5\times410.5\approx13$$
This is close to 12, as expected for a close-packed liquid. A real calculation integrates $g$ bin by bin.

**Shell check (from the notes):** the shell from 5.0 to 5.1 Å holds 0.57 atoms on average. $V_{\text{shell}}=\frac{4\pi}{3}(5.1^3-5.0^3)=32.05$ Å³, so the random count is $0.021\times32.05=0.673$ and $g=0.57/0.673=0.85$. That is below 1: the gap after the first shell.

## From a simulation
$n(r_k)=\sum_{k'\le k}h[k']/(MN)$: the cumulative histogram per atom. The $\rho$ and shell volumes cancel.

## Notes and traps
- The first-peak area is a **redistribution** of neighbours, not extra atoms: they are pushed out of the core $r<\sigma$.
- The result depends on where you put $r_{\min}$. Report it.
- For mixtures use partial $g_{\alpha\beta}$ and $\rho_\beta$: $N_c^{\alpha\beta}=4\pi\rho_\beta\int_0^{r_{\min}}g_{\alpha\beta}r^2dr$.

## Exam points
- The formula and its derivation from $dn=\rho g4\pi r^2dr$; choosing $r_{\min}$.
- Typical values; computing it from a histogram.
