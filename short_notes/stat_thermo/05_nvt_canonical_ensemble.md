# 05 · NVT: the Canonical Ensemble

*Sources: CH236 Ensembles notes §1.2–1.5; Topic2_NVT_Ensemble.md; pressure_and_understanding_q.md.*

## Construction
$\eta$ members, each with fixed $N$ and $V$. The walls are diathermal, rigid and impermeable. The whole collection is equilibrated with a bath at $T$, then isolated (total energy $E_T$).
Let $n_i$ be the number of members in state $E_i$.

## Derivation of the Boltzmann distribution
**Constraints:** $\sum_in_i=\eta$ and $\sum_in_iE_i=E_T$.

**Counting:** $\Omega(\mathbf n)=\dfrac{\eta!}{n_1!\,n_2!\cdots}$. For large $\eta$ one occupation vector $\mathbf n^*$ dominates, so $p_j=n_j^*/\eta$.

**Stirling** ($\ln N!\approx N\ln N-N$):
$$\ln\Omega=\eta\ln\eta-\sum_in_i\ln n_i$$

**Lagrange multipliers:**
$$\frac{\partial}{\partial n_j}\Big[\eta\ln\eta-\sum_in_i\ln n_i-\alpha\Big(\sum_in_i-\eta\Big)-\beta\Big(\sum_in_iE_i-E_T\Big)\Big]=0$$
$$-\ln n_j-1-\alpha-\beta E_j=0\ \Rightarrow\ n_j=e^{-\alpha'}e^{-\beta E_j}\quad(\alpha'=1+\alpha)$$
Normalise with $\sum n_j=\eta$:
$$\boxed{p_j=\frac{n_j}{\eta}=\frac{e^{-\beta E_j}}{Q},\qquad Q(N,V,T)=\sum_je^{-\beta E_j}}$$

## Finding $\beta$ (from the ideal-gas pressure)
- The pressure of state $j$ is $P_j=-(\partial E_j/\partial V)_N$ (adiabatic work).
- Particle in a box: $E=\frac{h^2}{8mL^2}(n_x^2+n_y^2+n_z^2)\propto V^{-2/3}$, so $P_j=\frac{2}{3}\frac{E_j}{V}$.
- For one particle, $Q=V\big(\frac{2\pi m}{\beta h^2}\big)^{3/2}$ gives $\langle E\rangle=-\partial\ln Q/\partial\beta=\frac{3}{2\beta}$.
- So $PV=\frac23\langle E\rangle=\frac1\beta$. Compare with $PV=kT$:
$$\boxed{\beta=\frac{1}{kT}}$$
> ⚠ Lecture notes Eq. 1.42 prints "$\beta=kT$". It should be $\beta=1/kT$.

## Connection to thermodynamics
**Energy:** $\ \dfrac{\partial Q}{\partial T}=\dfrac{1}{kT^2}\sum E_je^{-E_j/kT}$, so $\ \boxed{\langle E\rangle=kT^2\left(\dfrac{\partial\ln Q}{\partial T}\right)_{N,V}}$

**Pressure:** $\ \boxed{P=\sum_jP_jp_j=kT\left(\dfrac{\partial\ln Q}{\partial V}\right)_{N,T}}$

**Entropy and Helmholtz free energy.** Write $\langle E\rangle=\sum E_jp_j$, so $d\langle E\rangle=\sum E_j\,dp_j+\sum p_j\,dE_j$.
- With $E_j=-kT(\ln p_j+\ln Q)$ and $\sum dp_j=0$, the first sum is $-kT\sum\ln p_j\,dp_j=-kT\,d\big(\sum p_j\ln p_j\big)$.
- The second sum is $\sum p_j(\partial E_j/\partial V)dV=-P\,dV$.
- Compare with $dE=T\,dS-P\,dV$:
$$\boxed{S=-k\sum_jp_j\ln p_j}=\frac{\langle E\rangle}{T}+k\ln Q\quad\Rightarrow\quad\boxed{A=E-TS=-kT\ln Q}$$
Then from $dA=-S\,dT-P\,dV+\mu\,dN$:
$$P=kT\Big(\frac{\partial\ln Q}{\partial V}\Big)_{T,N},\quad S=k\ln Q+kT\Big(\frac{\partial\ln Q}{\partial T}\Big)_{V,N},\quad \mu=-kT\Big(\frac{\partial\ln Q}{\partial N}\Big)_{V,T}$$

**Energy fluctuations → heat capacity:**
$$\frac{\partial\langle E\rangle}{\partial\beta}=-\big(\langle E^2\rangle-\langle E\rangle^2\big)\quad\Rightarrow\quad\boxed{\langle\delta E^2\rangle=kT^2C_V}$$

## $N$ particles
- **Distinguishable** (e.g. atoms on lattice sites): $Q=q^N$. Energies add, so the partition functions multiply. Also $q=q_{tr}\,q_{rot}\,q_{vib}$.
- **Indistinguishable** (a gas): $Q=\dfrac{q^N}{N!}$. Valid when there are far more accessible states than particles, i.e. $\rho\Lambda^3\ll1$ (each state holds at most one particle).
- $\Lambda=\dfrac{h}{\sqrt{2\pi mkT}}$ (thermal de Broglie wavelength). For one particle, $q_{tr}=V/\Lambda^3$.

## Ideal gas
$$Q=\frac{1}{N!}\left(\frac{V}{\Lambda^3}\right)^N\ \Rightarrow\ P=\frac{NkT}{V},\quad E=\frac32NkT,\quad \mu=kT\ln(\rho\Lambda^3)=\mu^0(T)+kT\ln P$$
(with $\mu^0=kT\ln(\Lambda^3/kT)$)

Other ideal systems (lecture notes):
- Harmonic oscillator: $q_{vib}=\dfrac{e^{-\Theta/2T}}{1-e^{-\Theta/T}}$, which tends to $T/\Theta$ at high $T$ ($\Theta=h\nu/k$). Einstein crystal: $Q=q_{vib}^{3N}$.
- Rigid rotor: $q_{rot}\approx T/(\sigma\Theta_r)$.
- Lattice adsorption: $Q=\dfrac{M!}{N!(M-N)!}e^{-N\varepsilon_s/kT}$.

## Classical (phase-space) form
Replace the sum over states by $\frac{1}{N!h^{3N}}\int d\vec p^Nd\vec r^N$:
$$Q=\frac{1}{N!h^{3N}}\int e^{-\beta\left[\sum\frac{p^2}{2m}+U\right]}d\vec p^Nd\vec r^N$$
The momentum integrals are Gaussian: $\int_{-\infty}^{\infty}e^{-\beta p^2/2m}dp=\sqrt{2\pi mkT}$. There are $3N$ of them, so
$$\boxed{Q=\frac{Z_N}{N!\,\Lambda^{3N}},\qquad Z_N=\int e^{-\beta U(\vec r^N)}\,d\vec r^N\ \ (\text{configurational integral})}$$
- Probability density: $f(\vec r^N)=e^{-\beta U}/Z_N$. Only **configurations** matter, which is why MC samples positions only.
- Classical harmonic oscillator: $q=\frac1h\int\!\!\int e^{-\beta(p^2/2\mu+k_sx^2/2)}dp\,dx=kT/h\nu$, the same as the high-$T$ quantum result ✓

## Exam points
- Full derivation: constraints → Stirling → Lagrange → $p_j$; $\beta=1/kT$ via the pressure.
- $E$, $P$, $S$, $A$, $\mu$ from $Q$ (derive $S=-k\sum p\ln p$ and $A=-kT\ln Q$).
- $q^N$ vs $q^N/N!$ and when $N!$ is valid; ideal gas; classical $Q=Z/(N!\Lambda^{3N})$; $\langle\delta E^2\rangle=kT^2C_V$.
