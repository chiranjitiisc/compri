# 15 · Barostats (NPT Molecular Dynamics)

*Sources: typed notes MolSim14a (Berendsen barostat), Lec 6/10 (virial, NPT ensemble). The Andersen / Parrinello–Rahman / MTK parts are standard textbook content, not in your handwritten notes.*

## What problem are we solving?
Experiments are at constant **pressure**. We often don't know the right density, and phase changes alter the volume. A barostat lets the box volume fluctuate so that the system samples the **NPT** ensemble, $\propto e^{-\beta(H+PV)}$.

## Instantaneous pressure (virial)
$$
\mathcal P=\frac{2K+\sum_{i<j}\vec r_{ij}\cdot\vec f_{ij}}{3V}
$$
It fluctuates strongly (about ±260 bar for 108 LJ atoms in argon units). **Only $\langle\mathcal P\rangle$ should equal $P_0$.**

## What a correct barostat must give
1. $\langle\mathcal P\rangle=P_0$
2. The correct volume fluctuations: $\ \boxed{\mathrm{Var}(V)=k_BT\,\langle V\rangle\,\kappa_T}$, where $\kappa_T=-\frac1V\left(\frac{\partial V}{\partial P}\right)_T$

### Derivation of the volume fluctuations, step by step

The size of the volume fluctuations depends on the temperature $T$, the average volume $\langle V\rangle$ and the compressibility $\kappa_T$. In NPT, $N$, $T$ and the external pressure $P$ are fixed and $V$ fluctuates: every volume is possible, but each has its own probability, set by its NVT partition function and the external pressure.

**Step 1: the NPT partition function.**

$$
\Delta(N,P,T)=\int_0^\infty e^{-\beta PV}\,Q(N,V,T)\,dV
$$

| Symbol | Meaning |
|---|---|
| $\Delta$ | NPT partition function |
| $Q(N,V,T)$ | NVT partition function at one particular volume |
| $P$, $V$, $T$ | external pressure, volume, temperature |
| $\beta$, $k_B$ | $1/(k_BT)$; Boltzmann constant |

Why $e^{-\beta PV}$: with an external pressure the Boltzmann weight is $e^{-\beta(E+PV)}=e^{-\beta E}\,e^{-\beta PV}$. $Q$ already holds the $e^{-\beta E}$ part, so multiply it by $e^{-\beta PV}$ and integrate over all volumes.

The probability density of a volume (a pdf: $p(V)\,dV$ is the probability of a volume between $V$ and $V+dV$):

$$
p(V)=\frac{e^{-\beta PV}\,Q(N,V,T)}{\Delta}
$$

**Step 2: the first derivative gives $\langle V\rangle$.**

$$
\langle V\rangle=\int_0^\infty V\,p(V)\,dV=\frac{1}{\Delta}\int_0^\infty V\,e^{-\beta PV}\,Q\,dV
$$

$Q$ does not depend on the external pressure, so differentiating $\Delta$ only brings down $-\beta V$ from the exponential:

$$
\frac{\partial\Delta}{\partial P}=-\beta\int_0^\infty V\,e^{-\beta PV}\,Q\,dV
$$

Divide by $\Delta$:

$$
\frac{\partial\ln\Delta}{\partial P}=\frac{1}{\Delta}\frac{\partial\Delta}{\partial P}=-\beta\,\langle V\rangle
$$

**Step 3: the second derivative, two ways.**

Way 1, differentiate Step 2 ($\beta$ is constant at fixed $T$):

$$
\frac{\partial^2\ln\Delta}{\partial P^2}=-\beta\,\frac{\partial\langle V\rangle}{\partial P}
$$

Way 2, the quotient rule:

$$
\frac{\partial^2\ln\Delta}{\partial P^2}=\frac{1}{\Delta}\frac{\partial^2\Delta}{\partial P^2}-\frac{1}{\Delta^2}\Big(\frac{\partial\Delta}{\partial P}\Big)^2
$$

$$
\frac{1}{\Delta}\frac{\partial^2\Delta}{\partial P^2}=\frac{\beta^2}{\Delta}\int_0^\infty V^2\,e^{-\beta PV}\,Q\,dV=\beta^2\langle V^2\rangle,\qquad \Big(\frac{1}{\Delta}\frac{\partial\Delta}{\partial P}\Big)^2=\beta^2\langle V\rangle^2
$$

$$
\frac{\partial^2\ln\Delta}{\partial P^2}=\beta^2\Big[\langle V^2\rangle-\langle V\rangle^2\Big]=\beta^2\,\mathrm{Var}(V)
$$

**Step 4: set them equal**, then divide by $\beta$ and use $\beta=1/k_BT$:

$$
\beta^2\,\mathrm{Var}(V)=-\beta\,\frac{\partial\langle V\rangle}{\partial P}\qquad\Rightarrow\qquad \mathrm{Var}(V)=-k_BT\,\frac{\partial\langle V\rangle}{\partial P}
$$

**Step 5: bring in the compressibility.**

$$
\kappa_T=-\frac{1}{\langle V\rangle}\Big(\frac{\partial\langle V\rangle}{\partial P}\Big)_T\quad\Rightarrow\quad\frac{\partial\langle V\rangle}{\partial P}=-\langle V\rangle\,\kappa_T
$$

Substitute into Step 4; the two minus signs cancel:

$$
\boxed{\;\mathrm{Var}(V)=k_BT\,\langle V\rangle\,\kappa_T\;}
$$

**Step 6: the relative fluctuation.**

$$
\sigma_V=\sqrt{k_BT\,\langle V\rangle\,\kappa_T}\qquad\Rightarrow\qquad\boxed{\;\frac{\sigma_V}{\langle V\rangle}=\sqrt{\frac{k_BT\,\kappa_T}{\langle V\rangle}}\;}
$$

**Example 1: ideal gas.** $V=Nk_BT/P$, so $\dfrac{\partial V}{\partial P}=-\dfrac{Nk_BT}{P^2}$ and

$$
\kappa_T=-\frac1V\Big(\frac{\partial V}{\partial P}\Big)_T=\frac1P
$$

$$
\frac{\sigma_V}{\langle V\rangle}=\sqrt{\frac{k_BT}{\langle V\rangle\,P}}=\sqrt{\frac{k_BT}{Nk_BT}}=\frac{1}{\sqrt N}\qquad(10\%\text{ for }N=100)
$$

**Example 2: water in a $(3\ \text{nm})^3$ box** ($k_BT=4.14\times10^{-21}$ J, $\kappa_T=4.5\times10^{-10}$ Pa⁻¹, $V=2.7\times10^{-26}$ m³):

$$
\frac{\sigma_V}{\langle V\rangle}=\sqrt{\frac{(4.14\times10^{-21})(4.5\times10^{-10})}{2.7\times10^{-26}}}=\sqrt{6.9\times10^{-5}}=0.83\%
$$

---
## 1. Berendsen barostat (weak coupling): the one in your lecture notes

**Idea:** the barostat version of the Berendsen thermostat. Nudge the pressure gently toward the target with a relaxation time $\tau_P$. We cannot set the pressure directly, only the box size; to **raise** the pressure **shrink** the box, to **lower** it **expand** the box.

### Deriving the scaling factor $\mu$

**Goal:** the factor $\mu$ by which every length (box and atom positions) is multiplied in one step.

**Step 1: the rule we want.** The gap shrinks exponentially, $P(t)=P_0+(P_{\text{start}}-P_0)e^{-t/\tau_P}$:

$$
\frac{dP}{dt}=\frac{P_0-\mathcal P}{\tau_P}
$$

**Step 2: one time step.**

$$
\Delta P=\big(P_0-\mathcal P\big)\,\frac{\Delta t}{\tau_P}
$$

**Step 3: we can only change the volume.** Compressibility, and its small-change form (more pressure, smaller volume):

$$
\kappa_T=-\frac{1}{V}\Big(\frac{\partial V}{\partial P}\Big)_T\qquad\Rightarrow\qquad\frac{\Delta V}{V}=-\kappa_T\,\Delta P
$$

**Step 4: put in the $\Delta P$ we want.**

$$
\frac{\Delta V}{V}=-\kappa_T\,\frac{\Delta t}{\tau_P}\,\big(P_0-\mathcal P\big)
$$

**Step 5: the new volume.**

$$
\frac{V_{\text{new}}}{V}=1+\frac{\Delta V}{V}=1-\kappa_T\,\frac{\Delta t}{\tau_P}\,\big(P_0-\mathcal P\big)
$$

**Step 6: volume and length factor.** Every length of the cubic box times $\mu$:

$$
V_{\text{new}}=(\mu L)^3=\mu^3V\qquad\Rightarrow\qquad\frac{V_{\text{new}}}{V}=\mu^3
$$

**Step 7: set Steps 5 and 6 equal.**

$$
\boxed{\;\mu^3=1-\kappa_T\,\frac{\Delta t}{\tau_P}\,\big(P_0-\mathcal P\big)\;}
$$

**Step 8: cube root.** With $(1+x)^{1/3}\approx1+x/3$ (Berendsen's original form):

$$
\mu=\Big[1-\kappa_T\,\frac{\Delta t}{\tau_P}\,\big(P_0-\mathcal P\big)\Big]^{1/3}\approx1-\frac{\kappa_T\,\Delta t}{3\,\tau_P}\,\big(P_0-\mathcal P\big)
$$

**Step 9: apply it to the box and the atoms together.**

$$
L\to\mu L,\qquad \vec r_i\to\mu\,\vec r_i
$$

### Why scale the positions too?
The atoms must stay inside the box **in the same relative arrangement**. Resizing only the box pushes atoms outside it when it shrinks and leaves an empty gap at the walls when it grows. Scaling the positions stretches or squeezes every distance by $\mu$, which changes the forces, the virial and so the pressure.

### Checks

| Situation | $P_0-\mathcal P$ | $\mu$ | Box | $\mathcal P$ |
|---|---|---|---|---|
| too high | $<0$ | $>1$ | expands | falls ✓ |
| too low | $>0$ | $<1$ | shrinks | rises ✓ |
| at target | $0$ | $1$ | unchanged | stays ✓ |

**Numbers (water):** $\kappa_T=4.5\times10^{-5}$ bar⁻¹, $\Delta t=2$ fs, $\tau_P=1$ ps ($\Delta t/\tau_P=0.002$), $\mathcal P=300$ bar, $P_0=1$ bar:

$$
\mu^3=1-(4.5\times10^{-5})(0.002)(1-300)=1+2.69\times10^{-5},\qquad \mu\approx1.000009
$$

Tiny steps, all in the same direction: most of the way to $P_0$ in about one $\tau_P$ (≈ 500 steps).

**A rough $\kappa_T$ is enough:** a wrong value only changes how fast $\mathcal P$ relaxes (it acts like a different $\tau_P$); the average still ends at $P_0$. Water $4.5\times10^{-5}$ bar⁻¹, a typical solid $\sim10^{-6}$ bar⁻¹, ideal gas $1/P$. LAMMPS asks for the bulk modulus $B=1/\kappa_T$.

### Where it goes in velocity Verlet
Rescaling moves atoms, so it comes **after the new positions and before the new forces**:

```
O   thermostat half step              v = c1·v + c2·z
    new positions                     r_new = r + v·Δt + ½(f_old/m)Δt²
B   BAROSTAT                          μ³ = 1 − κ(Δt/τP)(P0 − P);  r_new *= μ;  L *= μ
    wrap + new forces (new box)       f_new, W = forces(r_new, L)
    new velocities                    v = v + ½(f_old + f_new)/m·Δt
O   thermostat half step              v = c1·v + c2·z
    pressure for next step            P = (2K + W)/(3V)
```

- $\mathcal P$ used for $\mu$ is the one measured at the end of the previous step, so there is no extra force call.
- Everything that uses the box (minimum image, wrapping, $V=L^3$) must use the **current** $L$.
- Code changes: $L$ becomes a variable; `forces()` also returns the virial $W$; add $\mathcal P=(2K+W)/(3V)$; add the Berendsen step.

### The flaw: volume fluctuations too small
It always pulls $\mathcal P$ deterministically toward $P_0$, so natural volume swings are damped, just as the Berendsen thermostat damped $T$.

Test (your notes): 108 LJ atoms, $k_BT_0=1.5$, $P_0=3.93$, true $\kappa_T=0.053$, so the correct $\mathrm{std}(V)/V=\sqrt{1.5\times0.053/135}\approx0.024$.

| Barostat | $\tau_P$ | $\langle\mathcal P\rangle$ | std$(V)/V$ (correct 0.024) | $\kappa_T$ from fluctuations (true 0.053) |
|---|---|---|---|---|
| Berendsen | 0.5 | 3.930 ✓ | 0.013 ✗ | 0.016 ✗ |
| Berendsen | 5 | 3.928 ✓ | 0.007 ✗ | 0.005 ✗ |
| stochastic cell rescaling | 0.5 | 3.951 ✓ | 0.024 ✓ | 0.051 ✓ |

- The average pressure (and density) is right, so it is good for **equilibration**.
- The volume fluctuations are 2–4× too small and **depend on $\tau_P$**; as $\tau_P\to\infty$ the box freezes (NVT). Anything computed from fluctuations is wrong, so it is not true NPT.
- Usual recipe: equilibrate with Berendsen, then switch to a correct barostat (stochastic cell rescaling, `C-rescale` in GROMACS, or MTK, `fix npt` in LAMMPS).

## 2. Andersen barostat (extended system: a piston) (awareness only; not in your lecture notes)
The volume becomes a dynamical variable with "piston mass" $W$. In scaled coordinates $\vec r=V^{1/3}\vec s$:
$$
\mathcal L=\sum_i\tfrac12m_iV^{2/3}\dot{\vec s}_i^{\,2}-U(V^{1/3}\vec s^N)+\tfrac12W\dot V^2-P_0V
$$
Euler–Lagrange for $V$: $\ \partial_V(\text{KE})=\dfrac{2K}{3V}$, and $-\partial_VU=-\sum_{i<j}u'\dfrac{r_{ij}}{3V}=\dfrac{\sum\vec r\cdot\vec f}{3V}$. So
$$
\boxed{W\ddot V=\mathcal P-P_0}
$$
The piston accelerates whenever the internal pressure differs from the external one. Isotropic. This gives NPH; add a thermostat for NPT.

## 3. Parrinello–Rahman
The full box matrix $\mathbf h$ (all 9 components) is dynamical, so the **box shape** can change. Needed for solids, anisotropic stress and solid–solid phase transitions.

## 4. Others worth naming
- **MTK (Martyna–Tobias–Klein):** NH-chain thermostat plus barostat, with correct NPT (LAMMPS `fix npt`).
- **Stochastic cell rescaling (Bernetti–Bussi):** Berendsen plus noise. Correct fluctuations, the barostat analogue of CSVR.
- **MC barostat:** random volume moves with the NPT acceptance rule (note 09).

| Barostat | Correct NPT? | Shape change? |
|---|---|---|
| Berendsen | ✗ (suppressed $\delta V$) | isotropic or anisotropic scaling |
| Andersen | ✓ (with thermostat) | ✗ isotropic |
| Parrinello–Rahman | ✓ (approx.) | ✓ |
| MTK | ✓ | ✓ |

## Exam points
- Virial pressure; the two requirements for a correct barostat (derive $\mathrm{Var}(V)$).
- Berendsen: derive $\mu^3$ (Steps 1–9, including the cube-root approximation), why positions are scaled, the sign check, where it goes in velocity Verlet, and its flaw (too-small, $\tau_P$-dependent volume fluctuations).
- Andersen piston $W\ddot V=\mathcal P-P_0$.
