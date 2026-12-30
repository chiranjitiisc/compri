# 07 · NPT: the Isothermal–Isobaric Ensemble

*Sources: Topic2_NPT_Ensemble.md; IMS lec 1 and lec 10 (NPT MC).*

## The partition function (the formula first)
**Discrete form** (sum over volumes $V$ and the states $j$ at each volume):
$$\boxed{\Delta(N,P,T)=\sum_V\sum_je^{-\beta E_j(N,V)}\,e^{-\beta PV}=\sum_Ve^{-\beta PV}\,Q(N,V,T)}$$
**Continuous volume** ($V_0$ is a volume unit that makes $\Delta$ dimensionless):
$$\boxed{\Delta(N,P,T)=\frac{1}{V_0}\int_0^\infty e^{-\beta PV}\,Q(N,V,T)\;dV}$$
**Classical (phase-space) form:**
$$\Delta=\frac{1}{V_0\,N!\,h^{3N}}\int_0^\infty\Bigg[e^{-\beta PV}\int\!\!\int e^{-\beta H(\vec p^N,\vec r^N)}\,d\vec p^N\,d\vec r^N\Bigg]dV
=\frac{1}{V_0\,N!\,\Lambda^{3N}}\int_0^\infty\Bigg[e^{-\beta PV}\int_Ve^{-\beta U(\vec r^N)}\,d\vec r^N\Bigg]dV$$
**Scaled coordinates** ($\vec s=\vec r/L$, so $d\vec r^N=V^Nd\vec s^N$):
$$\boxed{\Delta=\frac{1}{V_0\,N!\,\Lambda^{3N}}\int_0^\infty\Bigg[V^N e^{-\beta PV}\underbrace{\int e^{-\beta U(\vec s^N;\,L)}\,d\vec s^N}_{\text{depends on }V,\ L=V^{1/3}}\Bigg]dV}$$

**The two integrals are nested, not separate.** The position integral sits *inside* the volume integral:
```
for each volume V:                        ← outer integral (dV)
    L = V^(1/3)
    Z(V) = ∫ e^{-βU(s;L)} ds^N             ← inner integral, done at this V
    add  V^N e^{-βPV} Z(V) dV
```
- They cannot be split into a product of two separate integrals. The real distances are $r_{ij}=L\,s_{ij}$, so changing $V$ changes $U$ and hence the inner integral. (In unscaled form, even the limits $0\to L$ depend on $V$.)
- The bracket is just $V^N\int e^{-\beta U}d\vec s^N=\int_Ve^{-\beta U}d\vec r^N\propto Q(N,V,T)$. So: compute $Q$ at each $V$, weight it by $e^{-\beta PV}$, and add over all $V$.
- **The only case where they separate is an ideal gas:** $U=0$, so the inner integral $=1$ and $\Delta=\dfrac{1}{V_0N!\Lambda^{3N}}\displaystyle\int_0^\infty V^Ne^{-\beta PV}\,dV$.
- This is why NPT MC samples $V$ and $\vec s^N$ **together**. A volume move keeps $\vec s$ fixed but changes $L$, so $U$ must be recomputed.
- Probability of a state: $\ p_{Vj}=\dfrac{e^{-\beta E_j(V)}\,e^{-\beta PV}}{\Delta}$
- Link to thermodynamics: $\ G=-kT\ln\Delta$
- As written in your notes: IMS lec 1 has $\Delta=\frac{C}{N!}\int_0^\infty e^{-\beta PV}\int e^{-\beta H}d\vec r^Nd\vec p^N\,dV$; IMS lec 10 has $\frac{V^N}{f(V)}$ with $f(V)=V$, giving $V^{N-1}$.

The rest of this note derives these results.

## What problem are we solving?
Experiments are done at fixed **pressure**, not fixed volume. The density may be unknown, or may change (phase transitions). In NPT, $V$ fluctuates.

## Construction and constraints
Each member has fixed $N$. The walls are diathermal, **movable** and impermeable. $n_{Vj}$ is the number of members with volume $V$ in state $E_j(V)$. (The energy levels depend on $V$.)
$$\sum_V\sum_jn_{Vj}=\eta,\qquad \sum_V\sum_jn_{Vj}E_j(V)=E_T,\qquad \sum_V\sum_jn_{Vj}\,V=V_T$$

## Derivation of the distribution
Lagrange with multipliers $\alpha$, $\beta$, $\gamma$:
$$-\ln n_{Vj}-1-\alpha-\beta E_j(V)-\gamma V=0\ \Rightarrow\ n_{Vj}\propto e^{-\beta E_j(V)}e^{-\gamma V}$$
- Slicing at one volume recovers NVT, so $\beta=1/kT$.
- **Finding $\gamma$ (ideal gas):** $P(V)\propto Q(V)e^{-\gamma V}\propto V^Ne^{-\gamma V}$, so $\langle V\rangle=\dfrac{\int V^{N+1}e^{-\gamma V}dV}{\int V^Ne^{-\gamma V}dV}=\dfrac{N+1}{\gamma}\approx\dfrac N\gamma$. Matching $\langle V\rangle=NkT/P$ gives $\boxed{\gamma=\beta P}$.

$$\boxed{p_{Vj}=\frac{e^{-\beta E_j(V)}e^{-\beta PV}}{\Delta},\qquad \Delta(N,P,T)=\sum_V\sum_je^{-\beta E_j(V)}e^{-\beta PV}=\frac{1}{V_0}\int_0^\infty e^{-\beta PV}Q(N,V,T)\,dV}$$
$\Delta$ is a Laplace transform of $Q$. $V_0$ is a volume unit that makes $\Delta$ dimensionless.

## Connection to thermodynamics: $G=-kT\ln\Delta$
Gibbs entropy with $\ln p_{Vj}=-\beta E_j-\beta PV-\ln\Delta$:
$$S=-k\sum p\ln p=\frac{\langle E\rangle}{T}+\frac{P\langle V\rangle}{T}+k\ln\Delta$$
$$\Rightarrow\ \boxed{G=E+PV-TS=-kT\ln\Delta}$$
From $dG=-S\,dT+V\,dP+\mu\,dN$:
$$\langle V\rangle=-kT\Big(\frac{\partial\ln\Delta}{\partial P}\Big)_{N,T},\quad S=k\ln\Delta+kT\Big(\frac{\partial\ln\Delta}{\partial T}\Big)_{N,P},\quad \mu=-kT\Big(\frac{\partial\ln\Delta}{\partial N}\Big)_{P,T},\quad \langle H\rangle=\langle E\rangle+P\langle V\rangle=-\Big(\frac{\partial\ln\Delta}{\partial\beta}\Big)_{N,P}$$

**Volume fluctuations → compressibility:**
$$\frac{\partial^2\ln\Delta}{\partial P^2}=\beta^2\big(\langle V^2\rangle-\langle V\rangle^2\big)=-\beta\frac{\partial\langle V\rangle}{\partial P}\ \Rightarrow\ \boxed{\langle\delta V^2\rangle=kT\langle V\rangle\kappa_T}$$
with $\kappa_T=-\frac1V\big(\frac{\partial V}{\partial P}\big)_T$. Similarly, $\langle\delta H^2\rangle=kT^2C_P$.

## Worked check: ideal gas
Using $\int_0^\infty V^Ne^{-aV}dV=N!/a^{N+1}$:
$$\Delta=\frac{1}{V_0}\int_0^\infty e^{-\beta PV}\frac{V^N}{N!\Lambda^{3N}}dV=\frac{1}{V_0\Lambda^{3N}}\Big(\frac{kT}{P}\Big)^{N+1}$$
- $G\approx NkT\ln\dfrac{P\Lambda^3}{kT}$, so $\mu=kT\ln\dfrac{P\Lambda^3}{kT}$ ✓ (the same as NVT)
- $\langle V\rangle=\dfrac{(N+1)kT}{P}\approx\dfrac{NkT}{P}$ ✓

## Classical form (scaled coordinates)
With $\vec s=\vec r/L$ we have $d\vec r^N=V^Nd\vec s^N$, so
$$\Delta=\frac{1}{V_0\,N!\,\Lambda^{3N}}\int_0^\infty\Bigg[V^Ne^{-\beta PV}\int e^{-\beta U(\vec s^N;L)}\,d\vec s^N\Bigg]dV$$
The probability density is $\propto V^Ne^{-\beta PV}e^{-\beta U}$. This is the basis of NPT MC volume moves.
(IMS lec 10 uses $V^{N-1}$, i.e. $f(V)=V$ for periodic systems. This is a convention; see IMS note 09.)

## Why no μPT ensemble?
$\mu$, $P$ and $T$ are all intensive and tied by Gibbs–Duhem ($S\,dT-V\,dP+N\,d\mu=0$). Fixing all three fixes no size, and the corresponding potential is $E-TS+PV-\mu N=0$.

## Exam points
- Constraints; derive $p_{Vj}$; $\gamma=\beta P$ via the ideal gas.
- $\Delta$ as a Laplace transform of $Q$; derive $G=-kT\ln\Delta$; $\langle V\rangle$; $\langle\delta V^2\rangle=kT\langle V\rangle\kappa_T$.
- Ideal-gas check; $V^N$ from scaled coordinates.
