# 04 · Ensembles and their Connection with Thermodynamics (Overview)

*Sources: CH236 Ensembles lecture notes (Ayappa) §1.1–1.6; IMS lec 1 handwritten; Topic 2 notes.*

## What problem are we solving?
A macroscopic state needs only a few numbers ($N,V,T$). A microstate needs about $10^{23}$ positions and momenta. **How do we get measured (macroscopic) properties from microscopic states?**
Answer: average over all the microstates compatible with the macrostate, each weighted by its probability.

## Definitions
- **Macrostate:** a few thermodynamic variables (e.g. $N,V,T$).
- **Microstate:** a quantum state $E_j$, or a classical point $(\vec r^N,\vec p^N)$.
- **Ensemble:** a (mental) collection of $\eta\to\infty$ replicas of the system. They are macroscopically identical and microscopically different.
- **Mechanical property:** $M(\vec r^N,\vec p^N)$ depends on the microstate (energy, pressure, ...). **Thermal** properties ($S$, $A$, $\mu$) depend on the whole distribution.

## Two postulates
1. **Equal *a priori* probabilities:** an isolated system (fixed $E$) visits every accessible microstate with equal probability.
2. **Ergodic hypothesis:** time average = ensemble average:
$$\langle M\rangle_t=\lim_{T\to\infty}\frac1T\int_0^TM(t)\,dt=\langle M\rangle_e=\int M\,f(\vec r^N,\vec p^N)\,d\vec r^Nd\vec p^N$$
(MD computes the left side; MC computes the right side.)

## How every ensemble is derived (same recipe)
1. The walls decide what is fixed and what each member can exchange.
2. Write the constraints on the occupation numbers $n$ (number of members, total energy, and total $N$ or $V$ if those can vary).
3. Count the arrangements $\Omega=\eta!/\prod n!$. Take $\ln$, use Stirling, maximise with **Lagrange multipliers**.
4. Each constraint gives a multiplier, which turns out to be an intensive variable: $\beta=1/kT$ (energy), $-\beta\mu$ (particles), $\beta P$ (volume).
5. Normalise: the normaliser is the **partition function**.
6. Connect to thermodynamics through the **Gibbs entropy** $S=-k\sum_jp_j\ln p_j$, and identify the potential.

## Master table
| Ensemble | Fixed | Walls | Probability of a state | Partition function | Potential |
|---|---|---|---|---|---|
| **NVE** (micro-canonical) | $N,V,E$ | adiabatic, rigid, impermeable | $p_j=\dfrac{1}{\Omega}$ | $\Omega(N,V,E)$ | $S=k\ln\Omega$ |
| **NVT** (canonical) | $N,V,T$ | diathermal, rigid, impermeable | $\dfrac{e^{-\beta E_j}}{Q}$ | $Q=\sum_je^{-\beta E_j}$ | $A=-kT\ln Q$ |
| **μVT** (grand canonical) | $\mu,V,T$ | diathermal, rigid, permeable | $\dfrac{e^{-\beta E_j(N)}e^{\beta\mu N}}{\Xi}$ | $\Xi=\sum_Ne^{\beta\mu N}Q(N,V,T)$ | $PV=kT\ln\Xi$ |
| **NPT** (isothermal–isobaric) | $N,P,T$ | diathermal, movable, impermeable | $\dfrac{e^{-\beta E_j(V)}e^{-\beta PV}}{\Delta}$ | $\Delta=\sum_Ve^{-\beta PV}Q(N,V,T)$ | $G=-kT\ln\Delta$ |

**Classical (phase-space) forms**, with $\Lambda=h/\sqrt{2\pi mkT}$:
$$Q=\frac{1}{N!h^{3N}}\!\int\! e^{-\beta H}d\vec p^Nd\vec r^N=\frac{1}{N!\Lambda^{3N}}\!\int\! e^{-\beta U}d\vec r^N,\qquad
\Omega=\frac{1}{N!h^{3N}}\!\int\!\delta(H-E)\,d\vec p^Nd\vec r^N$$
$$\Xi=\sum_{N=0}^\infty e^{\beta\mu N}Q(N,V,T),\qquad \Delta=\frac{1}{V_0}\int_0^\infty e^{-\beta PV}Q(N,V,T)\,dV$$
(The IMS notes write $\Delta$ with a constant $C$ in place of $1/V_0$.)

**Ensemble average of a mechanical property** (canonical example, IMS lec 1):
$$\langle M\rangle=\frac{\int M(\vec r^N,\vec p^N)\,e^{-\beta H}\,d\vec r^Nd\vec p^N}{\int e^{-\beta H}\,d\vec r^Nd\vec p^N}$$

## How the ensembles fit together
- μVT contains NVT (pick the members with a given $N$), and NVT contains NVE (pick the members with a given $E$).
- Each partition function is a **Laplace transform** of the next one: $Q=\sum_E\Omega\,e^{-\beta E}$, $\ \Xi=\sum_NQ\,e^{\beta\mu N}$, $\ \Delta=\int Q\,e^{-\beta PV}dV$.
- The potentials are Legendre transforms of each other: $S\to A=E-TS\to G=A+PV$, and $-PV=A-\mu N$.
- **There is no μPT ensemble.** $\mu$, $P$ and $T$ are all intensive and related by Gibbs–Duhem, so nothing fixes the system size.

## Which ensemble to use?
- In the thermodynamic limit all ensembles give the same averages. Relative fluctuations scale as $\sim1/\sqrt N$.
- Choose by convenience and experiment: MD is naturally NVE; MC uses NVT, NPT (unknown density) or μVT (adsorption, open systems).
- **Fluctuations differ** between ensembles and give response functions: $C_V$ from $\langle\delta E^2\rangle$ (NVT), $\kappa_T$ from $\langle\delta V^2\rangle$ (NPT) or $\langle\delta N^2\rangle$ (μVT).

## Exam points
- The two postulates; the general recipe; the master table (weight, partition function, potential).
- Nesting and Laplace transforms; why there is no μPT.
