# 12 · Time Autocorrelation Functions

*Sources: IMS lec 2 & 11 ("time correlation functions" as dynamical properties), IMS lec 12 handwritten and typed notes.*

## What problem are we solving?
Static averages ($\langle E\rangle$, $g(r)$) say nothing about **how fast** things happen. A time correlation function measures **how long a fluctuation is remembered**. Integrating it gives the transport coefficients ($D$, $\eta$, $\lambda$), and its Fourier transform gives spectra.
It needs real dynamics, so it comes from **MD**, not MC.

## Definition
$$\boxed{C_{AB}(t)=\langle A(t)\,B(0)\rangle=\lim_{\tau\to\infty}\frac1\tau\int_0^\tau A(t_0+t)\,B(t_0)\,dt_0}$$
**Autocorrelation:** $B=A$, giving $C_{AA}(t)=\langle A(t)A(0)\rangle$, i.e. $A$ correlated with **itself** at a later time.
**Stationarity** (equilibrium): only the time difference matters, $\langle A(t_0+t)A(t_0)\rangle$ is independent of $t_0$.

## Properties (with short derivations)
1. **Start value:** $C(0)=\langle A^2\rangle$.
2. **Bounded:** $|C(t)|\le C(0)$ (Cauchy–Schwarz).
3. **Even in time:** $C(-t)=\langle A(-t)A(0)\rangle\overset{\text{shift by }t}{=}\langle A(0)A(t)\rangle=C(t)$.
4. **Flat at $t=0$:** $\dot C(0)=\langle\dot A(0)A(0)\rangle=\tfrac12\frac{d}{dt}\langle A^2\rangle=0$.
   Curvature: differentiating $\langle A(t+s)A(s)\rangle$ with respect to $s$ gives zero, which leads to $\ddot C(0)=-\langle\dot A^2\rangle$. So
$$C(t)\approx\langle A^2\rangle-\tfrac12\langle\dot A^2\rangle t^2+\dots$$
5. **Decorrelation:** $C(t)\to\langle A\rangle^2$ as $t\to\infty$ (0 if $\langle A\rangle=0$).

**Normalised form:** $c(t)=\dfrac{\langle\delta A(t)\delta A(0)\rangle}{\langle\delta A^2\rangle}$, with $\delta A=A-\langle A\rangle$. It starts at 1 and decays to 0.
**Correlation (memory) time:** $\boxed{\tau_c=\int_0^\infty c(t)\,dt}$. For an exponential, $c=e^{-t/\tau}$ gives $\tau_c=\tau$.

## Computing from a trajectory
$$C(k\Delta t)=\frac{1}{N_{\text{org}}}\sum_{\text{origins }t_0}A(t_0+k\Delta t)\,A(t_0)\qquad(\text{also averaged over atoms for single-particle }A)$$
- Use **many time origins** for better statistics. Keep the maximum lag much shorter than the run length (fewer origins at long lags means noisier values).
- Using FFT (Wiener–Khinchin), the cost is $O(M\log M)$ instead of $O(M^2)$.
- Save frames often enough to resolve the decay (a few points per collision time).
- Use NVE or a gentle thermostat. Strong stochastic thermostats (Andersen, Langevin) corrupt the dynamics.

## Where autocorrelation functions show up
| $A$ | ACF | Gives |
|---|---|---|
| velocity $\vec v_i$ | VACF | self-diffusion $D$ (note 13, 15) |
| off-diagonal stress $P_{xy}$ | stress ACF | shear viscosity $\eta$ |
| heat flux $\vec J_q$ | heat-flux ACF | thermal conductivity $\lambda$ |
| charge current $\vec J$ | current ACF | electrical conductivity |
| any observable | its ACF | statistical inefficiency (error bars) $g=1+2\sum_k\rho_k$ |

**General Green–Kubo form:** $\ \gamma=\displaystyle\int_0^\infty\langle\dot A(t)\dot A(0)\rangle\,dt$, with the equivalent **Einstein form** $\ 2\gamma t=\langle[A(t)-A(0)]^2\rangle$ for large $t$ (note 15).

## Exam points
- Definition and stationarity; the properties (even, $C(0)=\langle A^2\rangle$, decay to $\langle A\rangle^2$, short-time expansion); $\tau_c$.
- How to compute it (time origins); why it needs MD.
