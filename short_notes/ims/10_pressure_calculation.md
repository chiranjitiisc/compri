# 10 · Pressure Calculation (Virial Route)

*Sources: Lec 6 "Pressure" (NVT MC), Berendsen-barostat notes (MD form), Ewald slides (g(r) form).*

## Symbols in this note
| Symbol | Meaning |
|---|---|
| $A=-k_BT\ln Q$ | Helmholtz free energy |
| $Q$ | canonical partition function; $C=\dfrac{1}{N!\Lambda^{3N}}$ is its constant prefactor |
| $\vec s=\vec r/L$ | scaled coordinates (each from 0 to 1) |
| $I(V)=\int_0^1e^{-\beta U(\vec s^N;V)}d\vec s^N$ | configurational integral in scaled coordinates |
| $u(r)$, $U=\sum_{i<j}u(r_{ij})$ | pair potential; total potential energy |
| $w(r)=\frac r3\frac{du}{dr}$ | virial function (not the importance-sampling $w$) |
| $\vec f_{ij}$ | force on $i$ due to $j$ |
| $\rho=N/V$ | number density |

## What problem are we solving?
Pressure is not a function of a single configuration the way energy is. It is a **derivative of the free energy**. We need an expression that can be averaged during a simulation.

## Derivation, step by step

**Step 0: pressure from $Q$.**
$$A=-k_BT\ln Q,\qquad P=-\Big(\frac{\partial A}{\partial V}\Big)_{N,T}=k_BT\,\frac{\partial\ln Q}{\partial V}=\frac{k_BT}{Q}\,\frac{\partial Q}{\partial V}$$
(The last step uses $\frac{d}{dV}\ln Q=\frac1Q\frac{dQ}{dV}$.) So we only need $\partial Q/\partial V$.

**Step 1: switch to scaled coordinates.**
$$Q=\frac{1}{N!\Lambda^{3N}}\int_0^L\!\!\cdots\!\int_0^Le^{-\beta U(\vec r^N)}\,d\vec r^N$$
Here $V$ hides in the **integration limits** ($0$ to $L$), which makes the derivative messy. Substitute $\vec r=L\vec s$:
- each coordinate gives $dx=L\,ds_x$, so $d\vec r^N=L^{3N}d\vec s^N=V^Nd\vec s^N$
- the limits become $0$ to $1$, which is fixed
$$Q=\underbrace{\frac{1}{N!\Lambda^{3N}}}_{C\ (\text{constant})}\;V^N\;\underbrace{\int_0^1e^{-\beta U(\vec s^N;V)}\,d\vec s^N}_{I(V)}=C\,V^N\,I(V)$$
Now $V$ appears in only two places: the factor $V^N$, and inside $U$ (because the real distances are $r_{ij}=L\,s_{ij}$).

**Step 2: product rule.**
$$\frac{\partial Q}{\partial V}=C\Big[\underbrace{NV^{N-1}}_{\partial(V^N)/\partial V}\,I+V^N\,\frac{\partial I}{\partial V}\Big]$$
The limits are fixed, so the derivative goes inside the integral (chain rule on $e^{-\beta U}$):
$$\frac{\partial I}{\partial V}=\int\frac{\partial}{\partial V}e^{-\beta U}\,d\vec s^N=\int(-\beta)\frac{\partial U}{\partial V}\,e^{-\beta U}\,d\vec s^N$$
$$\frac{\partial Q}{\partial V}=\frac{1}{N!\Lambda^{3N}}\Big\{NV^{N-1}\!\int e^{-\beta U}d\vec s^N+V^N\!\int(-\beta)\frac{\partial U}{\partial V}e^{-\beta U}d\vec s^N\Big\}$$

**Step 3: divide by $Q=C\,V^N I$, term by term.**
- First term: $\dfrac{C\,NV^{N-1}\,I}{C\,V^N\,I}=\dfrac NV$
- Second term: $C$ and $V^N$ cancel, leaving $-\beta\,\dfrac{\int\frac{\partial U}{\partial V}e^{-\beta U}d\vec s^N}{\int e^{-\beta U}d\vec s^N}$
$$\frac1Q\frac{\partial Q}{\partial V}=\frac NV-\beta\,\frac{\int\frac{\partial U}{\partial V}\,e^{-\beta U}\,d\vec s^N}{\int e^{-\beta U}\,d\vec s^N}$$

**Step 4: recognise the average.** $\dfrac{e^{-\beta U}}{\int e^{-\beta U}d\vec s^N}$ is the **probability density of a configuration** in NVT (weight ÷ total). So the fraction is the ensemble average:
$$\frac{\int\frac{\partial U}{\partial V}\,e^{-\beta U}\,d\vec s^N}{\int e^{-\beta U}\,d\vec s^N}=\Big\langle\frac{\partial U}{\partial V}\Big\rangle_{N,T}$$

**Step 5: multiply by $k_BT$** (and use $k_BT\cdot\beta=1$):
$$\boxed{P=\underbrace{\frac{Nk_BT}{V}}_{\text{ideal}}-\underbrace{\Big\langle\frac{\partial U}{\partial V}\Big\rangle_{N,T}}_{\text{non-ideal (virial)}}}$$
- The ideal term comes from $V^N$, i.e. the room available to the atoms.
- Check: no interactions ($U=0$) gives $P=Nk_BT/V$ ✓

**Step 6: pairwise additive $U$, written with forces.** With $U=\sum_{i<j}u(r_{ij})$ and $r_{ij}=V^{1/3}s_{ij}$:
$$\frac{\partial r_{ij}}{\partial V}=\frac13V^{-2/3}s_{ij}=\frac{r_{ij}}{3V}
\quad\Rightarrow\quad
\frac{\partial U}{\partial V}=\sum_{i<j}\frac{du}{dr_{ij}}\,\frac{r_{ij}}{3V}=\frac1V\sum_{i<j}w(r_{ij})$$
$$\boxed{P=\frac{Nk_BT}{V}-\frac{1}{V}\Big\langle\sum_{i<j}w(r_{ij})\Big\rangle,\qquad w(r)=\frac r3\frac{du}{dr}\ \ (\text{virial function})}$$
Equivalently, since $\vec r_{ij}\cdot\vec f_{ij}=-r\,u'(r)=-3w$:
$$P=\rho k_BT+\frac{1}{3V}\Big\langle\sum_{i<j}\vec r_{ij}\cdot\vec f_{ij}\Big\rangle$$

**Why the two tricks matter:**
- $C=1/(N!\Lambda^{3N})$ is the same in the numerator and denominator, so it cancels completely. That is why $\Lambda$ never appears in the pressure.
- Without scaled coordinates, $V$ would sit in the limits of a $3N$-dimensional integral, and differentiating those limits is very awkward. Scaling moves all the $V$-dependence into $V^N$ and $U$.

**LJ:**
$$w(r)=\frac r3\cdot4\varepsilon\left[-\frac{12\sigma^{12}}{r^{13}}+\frac{6\sigma^6}{r^7}\right]=\boxed{-8\varepsilon\left[2\left(\frac\sigma r\right)^{12}-\left(\frac\sigma r\right)^6\right]}$$

## In MD (instantaneous pressure)
Replace $Nk_BT$ by the instantaneous kinetic energy, $2K/3$:
$$\mathcal P=\frac{2K+\sum_{i<j}\vec r_{ij}\cdot\vec f_{ij}}{3V}$$
- It fluctuates strongly. Only $\langle\mathcal P\rangle$ is meaningful.
- In MC there are no velocities, so use the set $T$ in the ideal term.

## Corrections and alternatives
- Add the tail correction: $P=P_{\text{cut}}+P_{lrc}$, with $P_{lrc}=-\frac{2\pi}{3}\rho^2\int_{r_c}^{\infty}r^3u'\,dr$ (see note 04).
- **From $g(r)$:** $P=\rho k_BT-\dfrac{2\pi}{3}\rho^2\displaystyle\int_0^\infty r^3u'(r)\,g(r)\,dr$ (derived in note 11).
- **Pressure tensor** (Lec 12 notes; for surfaces and viscosity): $P_{\alpha\beta}=\frac1V\Big(\sum_i\frac{p_{i\alpha}p_{i\beta}}{m}+\sum_{i<j}r_{ij,\alpha}f_{ij,\beta}\Big)$, and $P=\frac13\mathrm{Tr}\,P_{\alpha\beta}$.

## Sign intuition
| Pair | $\vec r\cdot\vec f$ | Effect on $P$ |
|---|---|---|
| squeezed (repulsive) | $>0$ | raises it |
| stretched (attractive) | $<0$ | lowers it |

## Exam points
- Full derivation: $P=k_BT\,\partial\ln Q/\partial V$ → scaled coordinates → product rule → divide by $Q$ → recognise the average → $P=Nk_BT/V-\langle\partial U/\partial V\rangle$ → $\partial r/\partial V=r/3V$ gives the virial.
- Why $\Lambda$ and $N!$ cancel; why scaled coordinates are needed.
- Use **pair** distances with MIC. Don't use $\sum\vec r_i\cdot\vec F_i$ with absolute positions in a periodic box.
- LJ $w(r)$; ideal-gas limit $P=Nk_BT/V$.
