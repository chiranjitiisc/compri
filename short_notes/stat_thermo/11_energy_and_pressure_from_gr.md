# 11 · Energy and Pressure Calculations from $g(r)$

*Source: Stat_Thermo lec_03 (Topic 3 §8–§9). Linked IMS notes: 04 (tail corrections), 10 (virial pressure).*

## What problem are we solving?
For a **pairwise-additive** potential $U=\sum_{i<j}u(r_{ij})$, the thermodynamics needs only pair information. Knowing $g(r)$, we get $E$ and $P$ (the equation of state).

## Key tool: the pair-sum rule (derivation)
For any pair function $f$:
$$\Big\langle\sum_{i\ne j}f(r_{ij})\Big\rangle=N(N-1)\langle f(r_{12})\rangle=\int\!\!\int N(N-1)P^{(2)}f\,d\vec r_1d\vec r_2=\int\!\!\int\rho^{(2)}(\vec r_1,\vec r_2)f(r_{12})\,d\vec r_1d\vec r_2$$
With $\rho^{(2)}=\rho^2g(r_{12})$: integrating over $\vec r_1$ gives $V$, and $d\vec r_{12}=4\pi r^2dr$. So the sum is $\rho^2V\int g f\,4\pi r^2dr$. Halve it for $i<j$:
$$\boxed{\Big\langle\sum_{i<j}f(r_{ij})\Big\rangle=\frac N2\,\rho\int_0^\infty f(r)\,g(r)\,4\pi r^2\,dr}$$
(Counting picture: each atom sees $\rho g\,4\pi r^2dr$ neighbours at $r$, and the $\tfrac12$ is there because each pair belongs to two atoms.)

## Energy equation
Put $f=u$ and add the kinetic part $\tfrac32NkT$:
$$\boxed{\frac EN=\frac32kT+2\pi\rho\int_0^\infty u(r)\,g(r)\,r^2\,dr}$$
- The integrand $u\,g\,r^2$ is dominated by the first peak (in the attractive well), so $E_{\text{pot}}<0$ for a liquid.
- Setting $g=1$ for $r>r_c$ gives the **tail correction** $2\pi\rho\int_{r_c}^\infty u\,r^2dr$. For LJ: $2\pi\rho\cdot4\varepsilon\Big[\dfrac{\sigma^{12}}{9r_c^9}-\dfrac{\sigma^6}{3r_c^3}\Big]$.

## Pressure equation (virial theorem route)
**Step 1, virial theorem.** Let $G=\sum_i\vec r_i\cdot\vec p_i$. Then
$$\frac{dG}{dt}=\sum_i\frac{\vec p_i\cdot\vec p_i}{m}+\sum_i\vec r_i\cdot\vec F_i=2K+\sum_i\vec r_i\cdot\vec F_i$$
In equilibrium $G$ stays bounded, so $\langle dG/dt\rangle=0$:
$$2\langle K\rangle+\Big\langle\sum_i\vec r_i\cdot\vec F_i\Big\rangle=0$$

**Step 2, split the forces.**
- **Walls:** the wall at $x=L$ pushes with force $-PL^2$ at $x=L$, giving $-PV$; the same for $y$ and $z$. Total $=-3PV$.
- **Atoms:** pair the forces ($\vec F_{ij}=-\vec F_{ji}$): $\sum_i\vec r_i\cdot\vec F_i^{\text{atoms}}=\sum_{i<j}\vec r_{ij}\cdot\vec F_{ij}=-\sum_{i<j}r_{ij}u'(r_{ij})$.

With $\langle K\rangle=\tfrac32NkT$:
$$3NkT-3PV-\Big\langle\sum_{i<j}r_{ij}u'(r_{ij})\Big\rangle=0\ \Rightarrow\ PV=NkT-\frac13\Big\langle\sum_{i<j}r_{ij}u'(r_{ij})\Big\rangle$$

**Step 3, pair-sum rule** with $f=r\,u'$:
$$\boxed{P=\rho kT-\frac{2\pi}{3}\rho^2\int_0^\infty r^3\,u'(r)\,g(r)\,dr}$$
| Region | $u'$ | Effect on $P$ |
|---|---|---|
| repulsive core | $<0$ | raises $P$ |
| attractive well and tail | $>0$ | lowers $P$ |
| no interaction | $0$ | $P=\rho kT$ (ideal gas) ✓ |

(The same result follows from $P=kT\,\partial\ln Q/\partial V$ with scaled coordinates; see IMS note 10.)
Tail correction: $P_{lrc}=-\frac{2\pi}{3}\rho^2\int_{r_c}^\infty r^3u'\,dr$.

## Practical remarks
- MD codes compute $P$ directly from $\sum\vec r_{ij}\cdot\vec F_{ij}$ in each frame, not from a binned $g(r)$.
- $P$ is a **small difference of large numbers** (repulsion minus attraction), so it is very sensitive to the core edge of $g(r)$. A coarse $g$ gives a poor $P$.
- Both formulas need a **pairwise-additive** potential. Many-body potentials need more than $g(r)$.

## Exam points
- Derive the pair-sum rule.
- Energy equation; tail correction.
- Virial theorem → $PV=NkT-\frac13\langle\sum r u'\rangle$ → pressure equation; the sign table.
