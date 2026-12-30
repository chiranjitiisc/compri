# 14 · Thermostats (NVT Molecular Dynamics)

*Sources: Lec 13 handwritten (rescaling, Andersen, Nosé–Hoover, Trotter integrator), typed notes MolSim13 / 13b (CSVR) / 13c (Langevin).*

## What problem are we solving?
Plain MD conserves $E$, so it samples NVE. Experiments happen at constant $T$, in contact with a heat bath. A thermostat must make the system sample the **canonical** distribution $\propto e^{-\beta H}$. That means the temperature must **fluctuate** correctly, not stay fixed.

## Temperature in MD
Equipartition: $K=\sum_i\tfrac12m_i|\vec v_i|^2=\tfrac32Nk_BT$, so
$$
\boxed{T_{\text{inst}}=\frac{2K}{3Nk_B}}\qquad(\text{use }N_f=3N-3\text{ if total momentum is conserved})
$$

### How much should $T$ fluctuate? (derivation, every step)

**Goal.** $N$, $V$ and the bath temperature $T_0$ are fixed, but the instantaneous temperature $T$ changes every step. Find

$$
\frac{\mathrm{Var}(T)}{\langle T\rangle^2}\qquad\text{and}\qquad\frac{\delta T}{T_0}=\frac{\sqrt{\mathrm{Var}(T)}}{T_0}
$$

**Step 1: $T$ as a sum of squares.** Equal masses; $K=\frac m2\sum_i\big(v_{ix}^2+v_{iy}^2+v_{iz}^2\big)=\frac32Nk_BT$, so

$$
T=\frac{m}{3Nk_B}\,S,\qquad S=\sum_{k=1}^{3N}v_k^2\qquad(3\text{ components}\times N\text{ atoms}=3N)
$$

**Step 2: one component.** Maxwell–Boltzmann is a Gaussian; matching with $\frac{1}{\sqrt{2\pi\sigma^2}}e^{-x^2/2\sigma^2}$:

$$
f(v_x)=\sqrt{\frac{m}{2\pi k_BT_0}}\;e^{-mv_x^2/2k_BT_0},\qquad \sigma^2=\frac{k_BT_0}{m}
$$

**Step 3: moments.** Average of a function: $\langle g\rangle=\int g(v)f(v)\,dv$ (continuous version of $\sum g(x_i)P(x_i)$).
- $f(-v)=f(v)$, so $v f$ is odd and $\langle v\rangle=0$ (all odd moments vanish; left and right are equally likely).
- Ladder rule: a Gaussian has $v f=-\sigma^2\,\frac{df}{dv}$; integrating by parts (boundary term zero),

$$
\langle v^n\rangle=(n-1)\,\sigma^2\,\langle v^{n-2}\rangle
$$

$$
\langle v^0\rangle=1\ \Rightarrow\ \langle v^2\rangle=\sigma^2,\qquad \langle v^4\rangle=3\sigma^4,\qquad \langle v^6\rangle=15\sigma^6
$$

(Same results from differentiating $I(a)=\int e^{-av^2}dv=\sqrt{\pi}\,a^{-1/2}$ with $a=1/2\sigma^2$.)

**Step 4: variance of one squared component.** With $X=v_x^2$ in $\mathrm{Var}(X)=\langle X^2\rangle-\langle X\rangle^2$:

$$
\mathrm{Var}(v_x^2)=\langle v_x^4\rangle-\langle v_x^2\rangle^2=3\sigma^4-\sigma^4=2\sigma^4
$$

**Step 5: sum of $3N$ independent terms.** Means add, and variances add:

$$
\langle S\rangle=3N\sigma^2,\qquad \mathrm{Var}(S)=3N\cdot2\sigma^4=6N\sigma^4
$$

**Step 6: average temperature.**

$$
\langle T\rangle=\frac{m}{3Nk_B}\,3N\sigma^2=\frac{m\sigma^2}{k_B}=T_0
$$

**Step 7: variance of temperature.** $\mathrm{Var}(aX)=a^2\,\mathrm{Var}(X)$:

$$
\mathrm{Var}(T)=\Big(\frac{m}{3Nk_B}\Big)^2\,6N\sigma^4
$$

**Step 8: relative variance.** The constant cancels:

$$
\frac{\mathrm{Var}(T)}{\langle T\rangle^2}=\frac{6N\sigma^4}{(3N\sigma^2)^2}=\frac{6N\sigma^4}{9N^2\sigma^4}
$$

$$
\boxed{\;\frac{\mathrm{Var}(T)}{\langle T\rangle^2}=\frac{2}{3N},\qquad \frac{\delta T}{T_0}=\sqrt{\frac{2}{3N}}\;}
$$

| N | $\delta T/T_0$ |
|---|---|
| 10 | 25.8% |
| 100 | 8.16% (about $\pm25$ K at 300 K) |
| 1,000 | 2.58% |
| 10,000 | 0.816% |
| 100,000 | 0.258% |

With the centre-of-mass motion removed, $f=3N-3$ components are free and $\delta T/T_0=\sqrt{2/f}$.

The instantaneous $T$ is **not constant** in NVT. A thermostat that keeps it fixed is wrong.

---
## 1. Velocity rescaling
Every step, multiply all velocities by $\lambda$ so that $K=\tfrac32Nk_BT_0$ exactly:
$$
T_{\text{new}}=\lambda^2T_{\text{inst}}=T_0\quad\Rightarrow\quad\boxed{\lambda=\sqrt{T_0/T_{\text{inst}}}}
$$
✗ Kinetic-energy fluctuations are zero, so this is an **isokinetic** ensemble, not canonical. Use it only to heat or cool a system quickly.

**Berendsen (weak coupling)**, the gentle version: relax $T$ with time constant $\tau_T$, $\ \dfrac{dT}{dt}=\dfrac{T_0-T}{\tau_T}$:
$$
\lambda^2T=T+\frac{\Delta t}{\tau_T}(T_0-T)\quad\Rightarrow\quad\boxed{\lambda^2=1+\frac{\Delta t}{\tau_T}\Big(\frac{T_0}{T}-1\Big)}
$$
✗ Fluctuations are still too small, so it is not canonical. Good for equilibration.

## 2. Andersen thermostat (stochastic collisions)
The atoms undergo random collisions with a heat bath at rate $\nu$, and move by Newton's laws between collisions. Successive collisions are uncorrelated.
1. Start from $\vec r^N(0),\vec p^N(0)$. 2. Integrate for $\Delta t$. The probability of a collision in $\Delta t$ is $\nu\Delta t$.
3. For each atom draw $X_i\in(0,1)$. 4. If $X_i<\nu\Delta t$, give atom $i$ a **new velocity drawn from Maxwell–Boltzmann** (each component Gaussian with $\sigma=\sqrt{k_BT_0/m}$).

✓ Gives the correct canonical distribution, so static properties are right.
✗ The dynamics depend on $\nu$ (momentum is not conserved and velocities are decorrelated), so **transport coefficients and time-correlation functions are wrong**.

## 3. Nosé–Hoover (deterministic, extended system)
Add one degree of freedom $s$ (the "bath") with mass $Q$. **Extended Lagrangian:**
$$
\mathcal L=\sum_{i}\frac{m_is^2\dot q_i^2}{2}-U+\frac Q2\dot s^2-\frac{L}{\beta}\ln s
$$
Momenta: $p_i=m_is^2\dot q_i$, $\ p_s=Q\dot s$. Legendre transform $H=\sum p\dot q-\mathcal L$:
$$
H_{\text{Nosé}}=\sum_i\frac{p_i^2}{2m_is^2}+U+\frac{p_s^2}{2Q}+\frac{L}{\beta}\ln s\qquad(\text{conserved})
$$
Hamilton's equations (virtual variables): $\dot{\vec r}_i=\frac{\vec p_i}{m_is^2}$, $\ \dot s=\frac{p_s}{Q}$, $\ \dot{\vec p}_i=\vec f_i$, $\ \dot p_s=\frac1s\Big(\sum\frac{|\vec p_i|^2}{m_is^2}-\frac L\beta\Big)$
- The extended system is microcanonical. In the **real** variables ($\vec p\,'=\vec p/s$, $dt'=dt/s$) the atoms are **canonical** if $L=3N$ (real-time averages; $L=3N+1$ for virtual-time averages).

**Equations in real variables** (real time $t'$ with $dt'=dt/s$; define $\xi=\ln s$ and $v_\xi=\dfrac{d\xi}{dt'}=\dfrac{p_s}{Q}$):
$$
\boxed{\dot{\vec r}_i=\vec v_i,\quad \dot{\vec v}_i=\frac{\vec f_i}{m_i}-v_\xi\vec v_i,\quad \dot\xi=v_\xi,\quad \dot v_\xi=\frac1Q\Big[\sum_im_iv_i^2-3Nk_BT_0\Big]}
$$
**Feedback loop:** if $K$ is too high, $v_\xi$ grows, the friction $-v_\xi\vec v$ slows the atoms down, and $K$ falls (and vice versa).
**Conserved quantity** (not a Hamiltonian; the equations of motion cannot be derived from it):
$$
H_{NH}=\sum_i\tfrac12m_iv_i^2+U+\tfrac12Qv_\xi^2+3Nk_BT_0\,\xi
$$
- $Q$ large gives weak, slow coupling. $Q$ small gives fast oscillations of $T$.
- A single NH thermostat can be **non-ergodic** for stiff or small systems (e.g. a harmonic oscillator). Use **NH chains**.
- **Integrator** (Martyna–Tuckerman–Berne, via Liouville/Trotter): $e^{iL\Delta t}\approx e^{iL_{\text{NH}}\Delta t/2}\,[\text{velocity-Verlet}]\,e^{iL_{\text{NH}}\Delta t/2}$, written out step by step below.

### Integrating Nosé–Hoover with velocity Verlet (step by step)

#### 1. Starting equations

**Equation 1: particle position**

$$
\frac{d\mathbf r_i}{dt}=\mathbf v_i
$$

**Equation 2: particle velocity**

$$
\frac{d\mathbf v_i}{dt}=\frac{\mathbf F_i}{m_i}-v_\xi\,\mathbf v_i
$$

**Equation 3: thermostat coordinate**

$$
\frac{d\xi}{dt}=v_\xi
$$

**Equation 4: thermostat velocity**

$$
\frac{dv_\xi}{dt}=\frac{1}{Q}\Big[\sum_i m_i\lvert\mathbf v_i\rvert^2-L\,k_BT_0\Big]
$$

#### 2. Meaning of all symbols

| Symbol | Meaning |
|---|---|
| $\mathbf r_i$, $\mathbf v_i$ | position and velocity vectors of particle $i$ |
| $\mathbf F_i$ | force on particle $i$, $\mathbf F_i=-\nabla_iU$ |
| $m_i$ | mass of particle $i$ |
| $U$, $\nabla_i$ | total potential energy; gradient with respect to the position of particle $i$ |
| $v_\xi$ | thermostat velocity (friction coefficient), units 1/time; $v_\xi>0$ brakes, $v_\xi<0$ accelerates |
| $\dot v_\xi$ | rate of change of $v_\xi$ (thermostat "acceleration"), from Equation 4 |
| $\xi$ | thermostat coordinate, $\xi=\ln s$, no units; needed only for $H_{\text{NH}}$ |
| $Q$ | thermostat mass (inertia): large $Q$ slow, small $Q$ fast |
| $L$ | particle degrees of freedom: $3N$, or $3N-3$ without centre-of-mass motion |
| $k_B$, $T_0$ | Boltzmann constant; target temperature |
| $\sum_i m_i\lvert\mathbf v_i\rvert^2$ | twice the instantaneous kinetic energy, $2K=Lk_BT_{\text{inst}}$ |
| $\Delta t$; $n$, $n+1$ | time step; current and next step index |
| superscripts $(1),(2),(3)$ | intermediate values inside one step |

Equation 4 is also $\dot v_\xi=\dfrac{Lk_B}{Q}\big(T_{\text{inst}}-T_0\big)$.

#### 3. What we know, and what we want

$$
\text{known: }\ \mathbf r_i^n,\ \mathbf v_i^n,\ \mathbf F_i^n,\ \xi^n,\ v_\xi^n\qquad\longrightarrow\qquad\text{wanted: }\ \mathbf r_i^{n+1},\ \mathbf v_i^{n+1},\ \mathbf F_i^{n+1},\ \xi^{n+1},\ v_\xi^{n+1}
$$

Three parts: thermostat half-step ($\Delta t/2$) → velocity Verlet ($\Delta t$) → thermostat half-step ($\Delta t/2$).

| Intermediate | Meaning |
|---|---|
| $v_\xi^{(1)}$, $v_\xi^{(2)}$ | $v_\xi$ after the first quarter update; at the end of the first thermostat half |
| $v_\xi^{(3)}$ | $v_\xi$ after the first quarter update of the second thermostat half |
| $\xi^{(1)}$ | $\xi$ at the end of the first thermostat half |
| $\mathbf v_i^{(1)}$, $\mathbf v_i^{(2)}$, $\mathbf v_i^{(3)}$ | velocity after the first scaling; after the first half kick; after the second half kick |

#### 4. Step-by-step integration

**Step 1. First thermostat half-step ($\Delta t/2$)**

(a) Thermostat acceleration with the current velocities:

$$
\dot v_\xi^{\,n}=\frac1Q\Big[\sum_im_i\lvert\mathbf v_i^n\rvert^2-Lk_BT_0\Big]
$$

(b) Quarter update of the thermostat velocity:

$$
v_\xi^{(1)}=v_\xi^n+\frac{\Delta t}{4}\,\dot v_\xi^{\,n}
$$

Why a quarter: the half-step lasts $\Delta t/2$, and the $v_\xi$ update is split into two equal $\Delta t/4$ pieces, one on each side of the scaling, so the half-step is symmetric.

(c) Thermostat coordinate (Equation 3, with $v_\xi$ held at $v_\xi^{(1)}$):

$$
\xi^{(1)}=\xi^n+\frac{\Delta t}{2}\,v_\xi^{(1)}
$$

(d) Scale the particle velocities:

$$
\mathbf v_i^{(1)}=\mathbf v_i^n\,\exp\Big(-v_\xi^{(1)}\,\frac{\Delta t}{2}\Big)
$$

This is the exact solution of the friction part of Equation 2, $\frac{d\mathbf v_i}{dt}=-v_\xi\mathbf v_i$, with $v_\xi$ held constant: decay if $v_\xi>0$, growth if $v_\xi<0$.

(e) The velocities changed, so recalculate:

$$
\dot v_\xi^{(1)}=\frac1Q\Big[\sum_im_i\lvert\mathbf v_i^{(1)}\rvert^2-Lk_BT_0\Big]
$$

(f) Complete the half-step:

$$
v_\xi^{(2)}=v_\xi^{(1)}+\frac{\Delta t}{4}\,\dot v_\xi^{(1)}
$$

(c) and (d) commute, because neither changes $v_\xi$. A variant updates $\xi$ with the average $\frac{\Delta t}{4}\big(v_\xi^n+2v_\xi^{(1)}+v_\xi^{(2)}\big)$. Since $\xi$ never feeds back into the motion, only the $H_{\text{NH}}$ bookkeeping changes; (c) is the Trotter form.

**Step 2. First physical-force half kick** (force part of Equation 2):

$$
\mathbf v_i^{(2)}=\mathbf v_i^{(1)}+\frac{\Delta t}{2}\,\frac{\mathbf F_i^n}{m_i}
$$

$\mathbf F_i^n$ is still correct, because the thermostat never moved the atoms.

**Step 3. Update positions** (Equation 1), then apply PBC:

$$
\mathbf r_i^{n+1}=\mathbf r_i^n+\Delta t\,\mathbf v_i^{(2)}
$$

**Step 4. New forces** (the only force call):

$$
\mathbf F_i^{n+1}=-\nabla_iU\big(\mathbf r^{n+1}\big)
$$

**Step 5. Second physical-force half kick:**

$$
\mathbf v_i^{(3)}=\mathbf v_i^{(2)}+\frac{\Delta t}{2}\,\frac{\mathbf F_i^{n+1}}{m_i}
$$

**Step 6. Second thermostat half-step ($\Delta t/2$)**, the same as Step 1, starting from $\mathbf v_i^{(3)}$ and $v_\xi^{(2)}$:

$$
\dot v_\xi^{(2)}=\frac1Q\Big[\sum_im_i\lvert\mathbf v_i^{(3)}\rvert^2-Lk_BT_0\Big],\qquad v_\xi^{(3)}=v_\xi^{(2)}+\frac{\Delta t}{4}\,\dot v_\xi^{(2)}
$$

$$
\xi^{n+1}=\xi^{(1)}+\frac{\Delta t}{2}\,v_\xi^{(3)},\qquad \mathbf v_i^{n+1}=\mathbf v_i^{(3)}\,\exp\Big(-v_\xi^{(3)}\,\frac{\Delta t}{2}\Big)
$$

$$
\dot v_\xi^{\,n+1}=\frac1Q\Big[\sum_im_i\lvert\mathbf v_i^{n+1}\rvert^2-Lk_BT_0\Big],\qquad v_\xi^{n+1}=v_\xi^{(3)}+\frac{\Delta t}{4}\,\dot v_\xi^{\,n+1}
$$

**Check at the end of the step** (should stay constant):

$$
H_{\text{NH}}=\tfrac12\sum_im_i\lvert\mathbf v_i^{n+1}\rvert^2+U\big(\mathbf r^{n+1}\big)+\tfrac12Q\big(v_\xi^{n+1}\big)^2+Lk_BT_0\,\xi^{n+1}
$$

#### 5. Complete integration flow

1. **Thermostat half-step:** calculate $\dot v_\xi$ → $v_\xi$ += $\frac{\Delta t}{4}\dot v_\xi$ → $\xi$ += $\frac{\Delta t}{2}v_\xi$ → $\mathbf v_i$ ×= $e^{-v_\xi\Delta t/2}$ → recalculate $\dot v_\xi$ → $v_\xi$ += $\frac{\Delta t}{4}\dot v_\xi$
2. **Half kick:** $\mathbf v_i\leftarrow\mathbf v_i+\frac{\Delta t}{2}\frac{\mathbf F_i}{m_i}$
3. **Position full step:** $\mathbf r_i\leftarrow\mathbf r_i+\Delta t\,\mathbf v_i$, then PBC
4. **New forces:** $\mathbf F_i=-\nabla_iU$
5. **Half kick:** $\mathbf v_i\leftarrow\mathbf v_i+\frac{\Delta t}{2}\frac{\mathbf F_i}{m_i}$
6. **Thermostat half-step:** repeat 1.

#### 6. What is happening physically

$K=\tfrac12\sum m_i\lvert\mathbf v_i\rvert^2$ → $\dot v_\xi=\frac{2K-Lk_BT_0}{Q}$ (positive if too hot) → $v_\xi$ grows if too hot, falls if too cold → $\mathbf v_i\to\mathbf v_i\,e^{-v_\xi\Delta t/2}$ (brake if $v_\xi>0$, accelerator if $v_\xi<0$) → new $K$ → repeat.

**Why this arrangement:** a symmetric splitting (thermostat ½ → velocity Verlet → thermostat ½, and each half is quarter → scale → quarter) is time-reversible and second order. $\dot v_\xi$ is recalculated after each scaling because Equation 4 depends on the kinetic energy. This is the single-thermostat scheme; LAMMPS uses Nosé–Hoover chains.

**Worked step** (1D spring: $m=k=1$, $f=-x$, $T_0=k_B=L=Q=1$, $\Delta t=0.1$; start $x=1$, $v=1.5$, too hot):

| Sub-step | $x$ | $v$ | $F$ | $\xi$ | $v_\xi$ |
|---|---|---|---|---|---|
| start | 1.00000 | 1.50000 | −1.00000 | 0 | 0 |
| 1(b) $v_\xi^{(1)}$ ($\dot v_\xi=1.25$) | | | | | 0.03125 |
| 1(c) $\xi^{(1)}$ | | | | 0.00156 | |
| 1(d) $v^{(1)}$ (× 0.99844) | | 1.49766 | | | |
| 1(e–f) $v_\xi^{(2)}$ ($\dot v_\xi=1.243$) | | | | | 0.06232 |
| 2 $v^{(2)}$ | | 1.44766 | | | |
| 3 $x^{n+1}$ | 1.14477 | | | | |
| 4 $F^{n+1}$ | | | −1.14477 | | |
| 5 $v^{(3)}$ | | 1.39042 | | | |
| 6 $v_\xi^{(3)}$ ($\dot v_\xi=0.933$) | | | | | 0.08566 |
| 6 $\xi^{n+1}$ | | | | 0.00585 | |
| 6 $v^{n+1}$ (× 0.99573) | | 1.38448 | | | |
| 6 $v_\xi^{n+1}$ ($\dot v_\xi=0.917$) | | | | | 0.10858 |

$H_{\text{NH}}$: $1.62500\to1.62537$ (conserved to $4\times10^{-4}$).

## 4. CSVR / Bussi (stochastic velocity rescaling)
This is Berendsen plus exactly the right noise. Rescale toward a **random** target kinetic energy drawn from the canonical distribution:
$$
dK=(K_0-K)\frac{dt}{\tau}+2\sqrt{\frac{KK_0}{N_f}}\frac{dW}{\sqrt\tau}
$$
✓ Canonical. ✓ Gentle and global, so the dynamics are barely affected.

## 5. Langevin
$$
m\dot{\vec v}=\vec f-\gamma m\vec v+\vec R(t),\qquad \langle R_\alpha(t)R_\beta(t')\rangle=2\gamma mk_BT_0\,\delta_{\alpha\beta}\delta(t-t')
$$
The friction and noise strengths are linked by the **fluctuation–dissipation** relation. ✓ Canonical and very robust (ergodic). ✗ Momentum is not conserved, and the dynamics depend on $\gamma$.

## Summary
| Thermostat | Canonical? | Dynamics OK? | Type |
|---|---|---|---|
| Velocity rescaling | ✗ (isokinetic) | ✗ | deterministic |
| Berendsen | ✗ | ~ | deterministic |
| Andersen | ✓ | ✗ (depends on $\nu$) | stochastic |
| Nosé–Hoover (chains) | ✓ | ✓ (mostly) | deterministic |
| CSVR | ✓ | ✓ | stochastic, global |
| Langevin | ✓ | ✗ (depends on $\gamma$) | stochastic, local |

> ⚠ Notes typos (Lec 13): $H=\sum p_i^2/2m_i+U$ (no extra ½); $H'=\sum|p'_i|^2/2m_i+U$ (missing 2).

## Exam points
- Derive $T_{\text{inst}}$ and $\mathrm{Var}(T)/\langle T\rangle^2=2/(3N)$, and say why rescaling is not canonical.
- Andersen algorithm and its drawback.
- Nosé Lagrangian → Hamiltonian → real-variable equations; the feedback loop; the conserved $H_{NH}$; the role of $Q$.
- NH + velocity Verlet: thermostat ½ (quarter $v_\xi$ → $\xi$ → scale $e^{-v_\xi\Delta t/2}$ → recompute $\dot v_\xi$ → quarter $v_\xi$) → velocity Verlet → thermostat ½. Why $\Delta t/4$, why the exponential, why recompute $\dot v_\xi$, why no extra force call.
