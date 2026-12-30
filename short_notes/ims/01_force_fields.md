# 01 · Force Fields

*Sources: Lec 2 (why molecular models), Lec 3 & 11 (LJ, forces), Lec 7 (reduced units), Intermolecular Forces slides.*

## What problem are we solving?
To simulate we need the potential energy $U(\vec r^N)$: forces come from it in MD, and $e^{-\beta U}$ in MC. Quantum mechanics is too expensive for $10^3$–$10^6$ atoms, so we use an **empirical classical model** called a *force field*.

Workflow (Lec 2): propose model → simulate → compare with experiment → refine parameters.
For a given model, a simulation gives the **exact** answer. So if a theory (e.g. the vdW EOS) disagrees with the simulation, the theory is wrong, not the model.

## The general form

$$
U = \underbrace{U_{\text{bond}} + U_{\text{angle}} + U_{\text{torsion}}}_{\text{intramolecular (bonded)}} + \underbrace{U_{\text{LJ}} + U_{\text{Coul}}}_{\text{intermolecular (non-bonded)}}
$$

| Term | Typical form |
|---|---|
| Bond stretch | $\tfrac12 k_b (r-r_0)^2$ |
| Angle bend | $\tfrac12 k_\theta(\theta-\theta_0)^2$ |
| Torsion (dihedral) | $\sum_n \tfrac{V_n}{2}\,[1+\cos(n\phi-\delta_n)]$ |
| van der Waals | $4\varepsilon_{ij}\left[(\sigma_{ij}/r)^{12}-(\sigma_{ij}/r)^6\right]$ |
| Electrostatic | $\dfrac{q_iq_j}{4\pi\varepsilon_0 r}$ |

- **Mixing rules (Lorentz–Berthelot):** $\sigma_{ij}=\tfrac12(\sigma_i+\sigma_j)$, $\ \varepsilon_{ij}=\sqrt{\varepsilon_i\varepsilon_j}$
- Atoms in the same molecule that are 1–2 or 1–3 bonded are excluded from the non-bonded terms; 1–4 pairs are usually scaled down.
- Simplest model: **hard spheres**, with $u=\infty$ for $r<\sigma$ and $0$ otherwise. This is easy in MC but awkward in MD, because the force is undefined at the discontinuity (Lec 11).
- Examples (standard, not in your notes): OPLS, AMBER, CHARMM, GROMOS; water models SPC/E and TIP3P.

## Lennard-Jones potential: key derivations

```
 u(r)
  |  \
  |   \
 0+----\---------------------- r
  |   σ \      ___-----
  |      \__--- 
 -ε ......\/  ← minimum at r = 2^(1/6) σ
```

- $r^{-6}$ term: dispersion (induced dipole–induced dipole, London) attraction. It has a physical origin.
- $r^{-12}$ term: Pauli repulsion. The exponent 12 is empirical, chosen because $r^{-12}=(r^{-6})^2$ is cheap to compute.

**Zero:** $u(\sigma)=4\varepsilon(1-1)=0$.

**Minimum:**
$$
\frac{du}{dr}=4\varepsilon\left[-\frac{12\sigma^{12}}{r^{13}}+\frac{6\sigma^6}{r^7}\right]=0
\;\Rightarrow\; r^6=2\sigma^6 \;\Rightarrow\; \boxed{r_{\min}=2^{1/6}\sigma}
$$
$$
u(r_{\min}) = 4\varepsilon\left[\tfrac14-\tfrac12\right]=\boxed{-\varepsilon}
$$

**Pair force** (positive = repulsive):
$$
f_{ij}=-\frac{du}{dr}=\frac{24\varepsilon}{r}\left[2\left(\frac{\sigma}{r}\right)^{12}-\left(\frac{\sigma}{r}\right)^6\right]
$$

**Force vector on atom $i$** (chain rule):
$$
\vec f_i=-\nabla_{\vec r_i}U=-\sum_{j\ne i}\frac{du}{dr_{ij}}\nabla_{\vec r_i}r_{ij},\qquad
\frac{\partial r_{ij}}{\partial x_i}=\frac{x_i-x_j}{r_{ij}}\;\Rightarrow\;\nabla_{\vec r_i}r_{ij}=\hat r_{ij}
$$
$$
\boxed{\vec f_i=\sum_{j\ne i} f_{ij}\,\hat r_{ij}},\qquad \hat r_{ij}=\frac{\vec r_i-\vec r_j}{r_{ij}}
$$
Newton's 3rd law: $\vec f_{ji}=-\vec f_{ij}$, so each pair is computed once.

> ⚠ Notes typo (Lec 11): $\partial r_{ij}/\partial x_i$ is $(x_i-x_j)/r_{ij}$, not $x_i/r_{ij}$. Also, the expression written as "$du/dr$" for LJ is actually $-du/dr$ (the force).

## Reduced units (Lec 7)
Use $\sigma$, $\varepsilon$ and $m$ as the units. Then $u^*=4[(1/r^*)^{12}-(1/r^*)^6]$, and one simulation gives results for **every** LJ fluid (corresponding states).

| Quantity | Reduced |
|---|---|
| length, energy | $r^*=r/\sigma$, $U^*=U/\varepsilon$ |
| temperature | $T^*=k_BT/\varepsilon$ |
| density | $\rho^*=\rho\sigma^3$ |
| pressure | $P^*=P\sigma^3/\varepsilon$ |
| time | $t^*=t/\sqrt{m\sigma^2/\varepsilon}$ |

Argon: $\sigma=3.405$ Å, $\varepsilon/k_B=119.8$ K. LJ critical point $T_c^*\approx1.3$–$1.4$; triple point $T^*\approx0.7$.

## Exam points
- Force field = functional form **plus** parameters; both matter.
- Be able to derive $r_{\min}$, $u_{\min}$, $f(r)$ and $\vec f_i$.
- Coulomb ($1/r$) cannot simply be cut off; see Long-range corrections and Ewald.
