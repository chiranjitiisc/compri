# 03 · Conservation Laws

*Source: Stat_Thermo lec_01 (Topic 1 §7).*

## What problem are we solving?
Which quantities stay constant during the motion? They define the surface in phase space that an isolated system moves on. That is the starting point of the NVE ensemble, and it is how we check MD.

## Rule 1: a cyclic coordinate gives a conserved momentum
If $q_k$ does **not appear** in $\mathcal L$ (only $\dot q_k$ does), then $\partial\mathcal L/\partial q_k=0$, and Euler–Lagrange gives
$$\frac{d}{dt}\frac{\partial\mathcal L}{\partial\dot q_k}=0\quad\Rightarrow\quad\boxed{p_k=\text{constant}}$$
In Hamilton's form: $\dot p_k=-\partial H/\partial q_k=0$.
- Free particle: $\mathcal L=\tfrac12m\dot x^2$ has no $x$, so $p_x$ is conserved.
- Central force: $\mathcal L=\tfrac12m(\dot r^2+r^2\dot\phi^2)-U(r)$ has no $\phi$, so $p_\phi=mr^2\dot\phi$ is conserved (angular momentum). Example: $r$ goes $2\to1$ m, so $\dot\phi$ goes $1\to4$ rad/s (an ice skater pulling in their arms).

## Rule 2: no explicit time in $H$ gives conserved energy
$$\frac{dH}{dt}=\sum_i\Big(\frac{\partial H}{\partial q_i}\dot q_i+\frac{\partial H}{\partial p_i}\dot p_i\Big)+\frac{\partial H}{\partial t}
=\sum_i\Big(\frac{\partial H}{\partial q_i}\frac{\partial H}{\partial p_i}-\frac{\partial H}{\partial p_i}\frac{\partial H}{\partial q_i}\Big)+\frac{\partial H}{\partial t}=\boxed{\frac{\partial H}{\partial t}}$$
If $H$ has no explicit $t$, then $H=K+U=E$ is **constant**.

## Total momentum of $N$ interacting atoms
If $U(\vec r_1+\vec a,\dots,\vec r_N+\vec a)=U$ for any shift $\vec a$ (translation invariance), then $\frac{d}{d\vec a}U=\sum_i\nabla_iU=0$, so
$$\frac{d}{dt}\sum_i\vec p_i=\sum_i\vec f_i=-\sum_i\nabla_iU=0$$
Equivalently, pair forces obey Newton's 3rd law ($\vec f_{ij}=-\vec f_{ji}$).

## The pattern: symmetry ↔ conservation (Noether)
| Nothing changes if you... | Conserved |
|---|---|
| shift the system in space | linear momentum |
| rotate it | angular momentum |
| wait (no $t$ in $H$) | energy |

## Why it matters for statistical thermodynamics and MD
- An isolated system keeps $E$ fixed, so it moves on the surface $H(q,p)=E$. This is the **NVE / microcanonical** ensemble.
- **MD in a periodic box:** $E$ and total $\vec P$ are conserved. Angular momentum is **not**, because PBC breaks rotational symmetry. So the temperature uses $N_f=3N-3$ degrees of freedom.
- A wall depending only on $z$: $p_x$ and $p_y$ are conserved, $p_z$ is not.
- An NVE run checks the integrator: there should be no long-term drift in $E$.
- A **thermostat** deliberately breaks energy conservation (NVT). Langevin and Andersen thermostats also break momentum conservation.
- Conservation of $E$ is **separate** from Liouville's theorem. Liouville comes from the Hamiltonian structure and holds even when $H$ depends on $t$.

## Exam points
- Derive Rules 1 and 2. Give the polar example (angular momentum).
- The Noether table; the effect of PBC; $3N-3$.
