# 08 · NVE: the Microcanonical Ensemble

*Sources: CH236 Ensembles notes §1.6.2; Topic 1 (conservation of energy); IMS lec 1.*

## What problem are we solving?
An **isolated** system: $N$, $V$ and $E$ are all fixed (adiabatic, rigid, impermeable walls). It is the most basic ensemble, and the natural ensemble of **MD**, since Newton's equations conserve $E$.

## Partition function = number of microstates
$$\Omega(N,V,E)=\text{number of microstates with energy }E$$
Classical form (energy shell of width $\delta E$):
$$\boxed{\Omega=\frac{1}{N!\,h^{3N}}\int\delta\big(H(\vec p^N,\vec r^N)-E\big)\,d\vec p^Nd\vec r^N\ (\times\delta E)}$$
> ⚠ Lecture Eq. 1.103 omits the $N!$. It is needed for identical particles.

**Equal *a priori* probabilities:** $p_j=\dfrac1\Omega$ for each accessible state.

## Derivation of $S=k\ln\Omega$
From the Gibbs entropy:
$$S=-k\sum_{j=1}^{\Omega}p_j\ln p_j=-k\sum_{j=1}^{\Omega}\frac1\Omega\ln\frac1\Omega=-k\ln\frac1\Omega=\boxed{k\ln\Omega}$$

## Thermodynamics from $\Omega$
From $dS=\frac1TdE+\frac PTdV-\frac\mu TdN$:
$$\boxed{\frac1T=k\Big(\frac{\partial\ln\Omega}{\partial E}\Big)_{N,V},\quad P=kT\Big(\frac{\partial\ln\Omega}{\partial V}\Big)_{N,E},\quad \mu=-kT\Big(\frac{\partial\ln\Omega}{\partial N}\Big)_{V,E}}$$

**Why this defines temperature.** Put two systems in thermal contact with $E_1+E_2=E$ fixed. The most probable split maximises $\Omega_1(E_1)\,\Omega_2(E-E_1)$:
$$\frac{\partial\ln\Omega_1}{\partial E_1}=\frac{\partial\ln\Omega_2}{\partial E_2}\equiv\beta=\frac{1}{kT}$$
Equal $\beta$ means equal temperature (the zeroth law).

## Worked check: ideal gas
- Positions: $\int d\vec r^N=V^N$.
- Momenta: $\sum p^2/2m=E$ is a sphere of radius $\sqrt{2mE}$ in $3N$ dimensions. The shell volume is $\propto E^{3N/2-1}\,\delta E$.
$$\Omega\propto V^N E^{3N/2-1}\quad\Rightarrow\quad \ln\Omega\approx N\ln V+\tfrac{3N}{2}\ln E+\text{const}$$
- $\dfrac1T=k\dfrac{3N}{2E}$, so $\boxed{E=\tfrac32NkT}$
- $\dfrac PT=k\dfrac NV$, so $\boxed{PV=NkT}$ ✓

## In simulations
- **MD** samples NVE (if the integrator conserves energy). $T$ is not fixed; it fluctuates. Compute it from $T=2\langle K\rangle/(N_fk)$, with $N_f=3N-3$ because momentum is conserved.
- An isolated system moves on the surface $H=E$. Liouville's theorem keeps a uniform density on that surface uniform (note 02).
- $\Omega$ is awkward to compute directly. Construct NVE from NVT by picking the members with energy $E$.

## Exam points
- Definition of $\Omega$ (quantum and classical); $p_j=1/\Omega$.
- Derive $S=k\ln\Omega$; derivatives for $T$, $P$, $\mu$; thermal-contact argument.
- Ideal-gas check; MD = NVE.
