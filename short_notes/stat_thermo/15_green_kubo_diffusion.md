# 15 · Green–Kubo Relation for Diffusion

*Sources: IMS lec 12 handwritten ("Green–Kubo functions") and MolSim12 notes Part V–VI.*

## What problem are we solving?
Transport coefficients describe non-equilibrium flow (a concentration gradient leads to a flux). **Green–Kubo** says they can be computed from **equilibrium fluctuations**, as the time integral of an autocorrelation function.

## Result for diffusion
$$\boxed{D=\frac13\int_0^\infty\langle\vec v(t)\cdot\vec v(0)\rangle\,dt}=\int_0^\infty\langle v_x(t)v_x(0)\rangle\,dt\quad(\text{isotropic})$$
For an anisotropic system (surface, layers): $D_\alpha=\int_0^\infty\langle v_\alpha(t)v_\alpha(0)\rangle dt$.

## Derivation (from the MSD)
**1.** The displacement is the time integral of the velocity:
$$\vec r(t)-\vec r(0)=\int_0^t\vec v(t')\,dt'$$
**2.** Square and average:
$$\text{MSD}(t)=\int_0^t\!\!\int_0^t\langle\vec v(t')\cdot\vec v(t'')\rangle\,dt'\,dt''=\int_0^t\!\!\int_0^tC_v(t'-t'')\,dt'\,dt''$$
(by stationarity the average depends only on $t'-t''$)
**3.** $C_v$ is even, so use the triangle $t''<t'$ twice. Then set $s=t'-t''$ and swap the order of integration:
$$\text{MSD}(t)=2\int_0^tdt'\int_0^{t'}C_v(s)\,ds=\boxed{2\int_0^t(t-s)\,C_v(s)\,ds}\qquad(\text{exact})$$
**4.** Differentiate:
$$\frac{d\,\text{MSD}}{dt}=2\int_0^tC_v(s)\,ds$$
**5.** At long times, $d\,\text{MSD}/dt\to6D$ (Einstein, note 14):
$$6D=2\int_0^\infty C_v(s)\,ds\ \Rightarrow\ \boxed{D=\frac13\int_0^\infty C_v(t)\,dt}$$

*(Lecture-notes version: chop $t$ into $n$ steps, so $\Delta x=\sum_kv_{x,k}\Delta t$ and $\langle\Delta x^2\rangle=\Delta t^2\sum_j\sum_k\langle v_{x,j}v_{x,k}\rangle$. Counting the $n$ diagonal terms and the $2(n-q)$ terms at each separation $q$ gives $\langle\Delta x^2\rangle\to2t\int_0^\infty C_x\,ds$, which compared with $2Dt$ is the same result.)*

## Check with an exponential VACF
With $C_v=C_0e^{-s/\tau}$ ($C_0=3kT/m$):
$$\text{MSD}(t)=2C_0\tau\big[t-\tau(1-e^{-t/\tau})\big]$$
- $t\ll\tau$: $\text{MSD}\approx C_0t^2$ (**ballistic**) ✓
- $t\gg\tau$: $\text{MSD}\approx2C_0\tau\,t=6Dt$ with $D=C_0\tau/3=\frac{kT}{m}\tau$ (**diffusive**) ✓

**The MSD is the VACF integrated twice.** Both carry the same information. The running integral $\frac13\int_0^tC_v$ equals $\frac16\,d\text{MSD}/dt$.

## MSD route vs VACF route
| | Einstein (MSD) | Green–Kubo (VACF) |
|---|---|---|
| needs | unwrapped positions | velocities |
| read off | slope at long $t$ | plateau of the running integral |
| noise | grows at long lag | long-time tail, noisy integral |
| example (LJ liquid, notes) | 0.0303 | 0.0304 |

## Other Green–Kubo relations (general form)
For a coefficient $\gamma$ linked to a dynamical variable $A$: $\ \gamma=\int_0^\infty\langle\dot A(t)\dot A(0)\rangle dt$, and the Einstein form is $\ 2\gamma t=\langle[A(t)-A(0)]^2\rangle$.

| Coefficient | Green–Kubo |
|---|---|
| self-diffusion | $D=\frac13\int_0^\infty\langle\vec v(t)\cdot\vec v(0)\rangle dt$ |
| shear viscosity | $\eta=\dfrac{V}{kT}\int_0^\infty\langle P_{\alpha\beta}(t)P_{\alpha\beta}(0)\rangle dt\quad(\alpha\ne\beta)$ |
| thermal conductivity | $\lambda=\dfrac{V}{3kT^2}\int_0^\infty\langle\vec J_q(t)\cdot\vec J_q(0)\rangle dt$ |

Pressure (stress) tensor, from the lecture: $\ P_{\alpha\beta}=\dfrac1V\Big(\sum_i\dfrac{p_{i\alpha}p_{i\beta}}{m}+\sum_ir_{i\alpha}f_{i\beta}\Big)$ (use the pair form $\sum_{i<j}r_{ij,\alpha}f_{ij,\beta}$ under PBC).

## Exam points
- State and **derive** $D=\frac13\int\langle\vec v(t)\cdot\vec v(0)\rangle dt$ from the MSD (the exact double-integral route).
- Exponential example (ballistic → diffusive); MSD vs GK.
- The general form and the viscosity formula.
