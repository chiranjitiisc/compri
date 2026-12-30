# 06 · μVT: the Grand Canonical Ensemble

*Sources: CH236 Ensembles notes §1.6.1; Topic2_muVT_Ensemble.md; IMS lec 1 and lec 8.*

## What problem are we solving?
**Open systems** at fixed $V$ and $T$ that exchange molecules with a reservoir at fixed $\mu$: adsorption in pores, phase equilibrium. Here $N$ fluctuates.

## Construction and constraints
Each member has fixed $V$. The walls are diathermal and **permeable** (thermal and chemical contact). The collection is then isolated.
$n_{Nj}$ is the number of members with $N$ particles in state $E_j(N,V)$.
$$\sum_N\sum_jn_{Nj}=\eta,\qquad\sum_N\sum_jn_{Nj}E_j(N,V)=E_T,\qquad\sum_N\sum_jn_{Nj}\,N=N_T$$

## Derivation of the distribution
Maximise $\ln\Omega=\eta\ln\eta-\sum n_{Nj}\ln n_{Nj}$ with three multipliers $\alpha$, $\beta$, $\gamma$:
$$-\ln n_{Nj}-1-\alpha-\beta E_j(N,V)-\gamma N=0\ \Rightarrow\ n_{Nj}\propto e^{-\beta E_j(N,V)}e^{-\gamma N}$$
Slicing at fixed $N$ recovers NVT, so $\beta=1/kT$. Matching the ideal gas (or thermodynamics) gives $\gamma=-\beta\mu$:
$$\boxed{p_{Nj}=\frac{e^{-\beta E_j(N,V)}\,e^{\beta\mu N}}{\Xi},\qquad \Xi(\mu,V,T)=\sum_{N=0}^\infty e^{\beta\mu N}\sum_je^{-\beta E_j(N,V)}=\sum_{N=0}^{\infty}\lambda^NQ(N,V,T)}$$
$\lambda=e^{\beta\mu}$ is the absolute activity. $\Xi$ is a sum of canonical partition functions.

## Connection to thermodynamics: $PV=kT\ln\Xi$
**Euler relation:** $A=-PV+\mu N$, so $PV=\mu N-A$ and
$$d(PV)=S\,dT+P\,dV+N\,d\mu$$
> ⚠ Lecture Eq. 1.94 line 1 prints $N\,d\mu-\mu\,dN-dA$. It should be $N\,d\mu+\mu\,dN-dA$.

**Gibbs entropy** with $\ln p_{Nj}=-\beta E_j+\beta\mu N-\ln\Xi$:
$$S=-k\sum_{N,j}p_{Nj}\ln p_{Nj}=\frac{\langle E\rangle}{T}-\frac{\mu\langle N\rangle}{T}+k\ln\Xi$$
Compare with the thermodynamic $S=\dfrac{E+PV-\mu N}{T}$:
$$\boxed{PV=kT\ln\Xi}\qquad(\text{grand potential }\Omega_G=-PV=-kT\ln\Xi)$$
Derivatives (from $d(PV)$):
$$P=\frac{kT\ln\Xi}{V},\quad \langle N\rangle=kT\Big(\frac{\partial\ln\Xi}{\partial\mu}\Big)_{V,T},\quad S=k\ln\Xi+kT\Big(\frac{\partial\ln\Xi}{\partial T}\Big)_{\mu,V}$$
$$\langle E\rangle=\frac{\sum_N\sum_jE_je^{-\beta E_j}e^{\beta\mu N}}{\Xi},\qquad \langle N\rangle=\frac{\sum_N\sum_jN\,e^{-\beta E_j}e^{\beta\mu N}}{\Xi}$$

**Number fluctuations:**
$$\langle N^2\rangle-\langle N\rangle^2=kT\Big(\frac{\partial\langle N\rangle}{\partial\mu}\Big)_{V,T}\ \big(=\langle N\rangle\ \text{for an ideal gas, i.e. Poisson}\big),\quad\text{relative size}\sim\frac{1}{\sqrt{\langle N\rangle}}$$

## Worked check: ideal gas
$Q_N=\frac{1}{N!}\big(\frac{V}{\Lambda^3}\big)^N$, so
$$\Xi=\sum_N\frac{1}{N!}\Big(\frac{\lambda V}{\Lambda^3}\Big)^N=\exp\!\Big(\frac{\lambda V}{\Lambda^3}\Big)$$
- $PV=kT\dfrac{\lambda V}{\Lambda^3}$
- $\langle N\rangle=\lambda\dfrac{\partial\ln\Xi}{\partial\lambda}=\dfrac{\lambda V}{\Lambda^3}$, so $\boxed{PV=\langle N\rangle kT}$ ✓
- $\lambda=e^{\beta\mu}=\rho\Lambda^3$, so $\mu=kT\ln(\rho\Lambda^3)$, the same as from NVT ✓

## Classical form (used in GCMC)
$$\Xi=\sum_{N=0}^\infty\frac{e^{\beta\mu N}}{N!\,\Lambda^{3N}}\int e^{-\beta U(\vec r^N)}d\vec r^N=\sum_N\frac{V^Ne^{\beta\mu N}}{N!\,\Lambda^{3N}}\int e^{-\beta U}d\vec s^N$$
So the probability of a microstate is $f(\vec r^N;N)\propto\dfrac{V^Ne^{\beta\mu N}}{N!\Lambda^{3N}}e^{-\beta U}$. This is the basis of GCMC insertion and deletion moves.

## Exam points
- Three constraints; derive $p_{Nj}$; $\Xi=\sum\lambda^NQ_N$.
- Derive $PV=kT\ln\Xi$ from the Gibbs entropy plus the Euler relation; $\langle N\rangle$ and $S$ from $\Xi$.
- Ideal-gas check; number fluctuations.
