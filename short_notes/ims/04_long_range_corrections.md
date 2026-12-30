# 04 · Long-Range (Tail) Corrections

*Sources: Lec 3 (end), Ewald slides "Simple long-range correction".*

## What problem are we solving?
We cut the potential at $r_c$ to keep the cost finite, but pairs beyond $r_c$ still contribute. We estimate their contribution **analytically**.

$$
u_i=\sum_{\{j:\,r_{ij}\le r_c\}}u(r_{ij})+\sum_{\{j:\,r_{ij}>r_c\}}u(r_{ij})=u_i^{(SR)}+u_i^{(LR)}
$$
- SR: a finite number of terms, computed explicitly (MIC)
- LR: an infinite number of terms, computed analytically using an approximation

## Key assumption
At large distance, the positions of other atoms are uncorrelated with atom $i$:
$$
\rho(r)\approx\rho=\frac NV\qquad\Longleftrightarrow\qquad g(r)=1\ \ \text{for } r>r_c
$$

## Derivation: energy correction
The number of atoms in a shell at $r$ is $\rho\,4\pi r^2dr$, so
$$
u_i^{(LR)}=\int_{r_c}^{\infty}\rho\,u(r)\,4\pi r^2\,dr
$$
Sum over $N$ atoms, with $\tfrac12$ so each pair is counted once:
$$
\boxed{U=U^{SR}+\frac N2\,4\pi\rho\int_{r_c}^{\infty}r^2u(r)\,dr=U^{SR}+\frac{2\pi N^2}{V}\int_{r_c}^{\infty}r^2u(r)\,dr}
$$

**LJ:**
$$
\int_{r_c}^{\infty}r^2\,4\varepsilon\!\left[\frac{\sigma^{12}}{r^{12}}-\frac{\sigma^6}{r^6}\right]dr
=4\varepsilon\left[\frac{\sigma^{12}}{9r_c^9}-\frac{\sigma^6}{3r_c^3}\right]
$$
$$
\boxed{U_{lrc}^{LJ}=\frac{8}{9}\pi N\rho\varepsilon\sigma^3\left[\left(\frac{\sigma}{r_c}\right)^9-3\left(\frac{\sigma}{r_c}\right)^3\right]}
$$

## Pressure correction
From the virial, the tail of $\sum_{i<j}r\,u'(r)$ is $\tfrac N2\int_{r_c}^\infty\rho\,4\pi r^2\,[r\,u'(r)]\,dr$. So
$$
\boxed{P_{lrc}=-\frac{2\pi}{3}\rho^2\int_{r_c}^{\infty}r^3\frac{du}{dr}\,dr}
\qquad\Rightarrow\qquad
P_{lrc}^{LJ}=\frac{32}{9}\pi\rho^2\varepsilon\sigma^3\left[\left(\frac{\sigma}{r_c}\right)^9-\frac32\left(\frac{\sigma}{r_c}\right)^3\right]
$$
Chemical potential: $\mu_{lrc}=2U_{lrc}/N$.
For $r_c=2.5\sigma$ these corrections are about **5–10 %** of the totals. They are negative, because the tail is attractive.

## When does a tail correction exist?
Let $u(r)\sim C/r^n$:
$$
U^{LR}\sim\int_{r_c}^{\infty}\frac{r^2}{r^n}\,dr=\int_{r_c}^{\infty}\frac{dr}{r^{n-2}}
\quad\text{converges only if}\quad \boxed{n>3}
$$
- LJ: $n=6$ ✓
- Coulomb: $n=1$, giving $\int r\,dr$, which **diverges** ✗
- Dipole–dipole: $n=3$, log-divergent ✗

For Coulomb and dipolar systems, truncation plus a tail correction is impossible. Use **Ewald summation** (or a dielectric continuum).

## Practical notes
- $U_{lrc}$ and $P_{lrc}$ depend on $\rho$. In NPT volume moves, recompute them when $V$ changes.
- Forces: $\vec f_i=-\nabla_i U^{SR}$. The tail correction is constant in a fixed box, so it adds no force.
- The correction assumes $g(r)=1$ beyond $r_c$, so $r_c$ must be large enough for this to hold (it fails for strongly structured systems or interfaces).

## Exam points
- Derive $U=U^{SR}+\tfrac{2\pi N^2}{V}\int r^2u\,dr$ and say where the $\tfrac12$ comes from.
- Do the LJ integral.
- Convergence condition $n>3$, and why Coulomb needs Ewald.
