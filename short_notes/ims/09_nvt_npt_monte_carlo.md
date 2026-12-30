# 09 · Monte Carlo in NVT, NPT and μVT (GCMC)

*Sources: Lec 6 "NVT Monte Carlo", Lec 10 "NPT Simulation", Lec 8 "GCMC Simulation".*

## The recipe (the same for every ensemble)
1. **Partition function**: taken as known, not derived here.
2. **Probability of a microstate** $f(o)$: read it off as the integrand of the partition function.
3. **Detailed balance:** $\ f(o)\,\alpha(o\to n)\,\text{acc}(o\to n)=f(n)\,\alpha(n\to o)\,\text{acc}(n\to o)$
4. **Metropolis:**
$$\boxed{\text{acc}(o\to n)=\min\left\{1,\ \frac{f(n)\,\alpha(n\to o)}{f(o)\,\alpha(o\to n)}\right\}}$$
Constants ($N!$, $\Lambda^{3N}$, the normaliser) cancel in the ratio, unless the move changes $N$ (GCMC) or $V$ (NPT).

## Symbols in this note ⚠ ($f$ has three meanings here)
| Symbol | Meaning |
|---|---|
| $f(o)$, $f(n)$, $f(V,\vec s^N)$, $f(\vec s^N;N)$ | **probability density** of a state (old, new, or written out). Only the ratio $f(n)/f(o)$ is used |
| $f(V)$ in $\dfrac{V^N}{f(V)}$ | **volume-counting function** in the NPT partition function (lecture choice $f(V)=V$). **Not** a probability |
| $f$ (GCMC section) | **fugacity** (a pressure), with $\beta f=e^{\beta\mu}/\Lambda^3$ |
| $\alpha(o\to n)$, acc$(o\to n)$ | probability of proposing / accepting the move |
| $o$, $n$ | old and new state |
| $\vec s=\vec r/L$ | scaled coordinates (fixed during a volume move) |
| $\Lambda$, $\beta$, $\mu$, $z$ | thermal wavelength; $1/kT$; chemical potential; activity $z=e^{\beta\mu}/\Lambda^3$ |
| $\Delta r_{\max}$ ($\Delta r_m$), $\Delta V_{\max}$ | largest trial displacement; largest trial volume change |
| $u$ | uniform random number in (0,1) |
| $\Delta U$, $\Delta V$ | $U_n-U_o$, $V_n-V_o$ |

---
## A. NVT (canonical) MC

**1. Partition function**
$$Q=\frac{1}{N!\,\Lambda^{3N}}\int_0^L\!\!\cdots\!\int_0^Le^{-\beta U(\vec r^N)}\,d\vec r_1\cdots d\vec r_N$$
**2. Probability of a microstate** ($3N$ positions):
$$f(\vec r^N)\propto e^{-\beta U(\vec r^N)}\quad\Rightarrow\quad\frac{f(n)}{f(o)}=e^{-\beta(U_n-U_o)}=e^{-\beta\Delta U}$$
**3. Detailed balance with a translation move.** $x_n=x_o+(2u_x-1)\Delta r_m$, and the same for $y$ and $z$. The trial point is uniform in a cube of side $2\Delta r_m$, so
$$\alpha(o\to n)=\alpha(n\to o)=\frac{1}{8\Delta r_m^3}\quad(\text{cancels})$$
**4. Acceptance:**
$$\boxed{\text{acc}(o\to n)=\min\{1,\ e^{-\beta\Delta U}\}}$$
- If $\Delta U\le0$: always accept. Otherwise accept if $u<e^{-\beta\Delta U}$; if not, keep the old configuration **and count it again**.
- $\Delta U=\sum_{j\ne i}[u(r'_{ij})-u(r_{ij})]$ involves only the moved atom: $O(N)$ per move.
- Molecules also need rotation and internal moves (bond length, bond angle, dihedral), e.g. n-butane.
- **Tuning $\Delta r_m$:** aim for about 50 % acceptance. If the acceptance ratio is above 0.5, set $\Delta r_m\leftarrow1.05\,\Delta r_m$, otherwise $\Delta r_m\leftarrow0.95\,\Delta r_m$. Do this **during equilibration only**.

**Algorithm:** specify $N$, $T$, $V$ → initial configuration → $U$ ($U^{SR}+U^{LR}$) → choose $\Delta r_m$ and seed → cycles of $N$ moves: pick $i=\text{INT}(uN)+1$, move, accept or reject, update $U$, sample properties, save configurations → averages.

---
## B. NPT (isothermal–isobaric) MC

**Moves in each ensemble**

| Ensemble | Moves |
|---|---|
| NVT | translation |
| μVT | translation, **insertion, deletion** ($N$ changes) |
| NPT | translation, **volume change** ($V$ changes) |

**1. Partition function** (scaled coordinates $\vec s=\vec r/L$, so $d\vec r^N=V^Nd\vec s^N$):
$$\Delta=\frac{1}{N!\,\Lambda^{3N}}\int_0^\infty\Bigg[e^{-\beta PV}\,\frac{V^N}{f(V)}\int e^{-\beta U(\vec s^N;L)}\,d\vec s^N\Bigg]dV,\qquad f(V)=V\ \text{for a periodic system}$$
The position integral is **inside** the volume integral, because $U$ depends on $V$ through $L=V^{1/3}$.

**2. From the partition function to the probability of one state**

*The idea (toy example):* three states with weights 2, 5 and 3. The partition function is the sum of the weights, $2+5+3=10$. The probability of a state is its weight divided by that sum, e.g. $5/10$.
```
 Δ  =  [weight of state 1] + [weight of state 2] + [weight of state 3] + ...
 probability of one state = (its weight) / Δ
```
- Discrete NPT: $\ \Delta=\sum_V\sum_je^{-\beta E_j(V)}e^{-\beta PV}$, so $\ p_{Vj}=\dfrac{e^{-\beta E_j(V)}e^{-\beta PV}}{\Delta}$
- Classical NPT: the probability density is **everything inside the integrals (without $dV$ and $d\vec s^N$), divided by $\Delta$**:
$$f(V,\vec s^N)=\frac{1}{\Delta}\cdot\frac{1}{N!\,\Lambda^{3N}}\cdot\frac{V^N}{f(V)}\,e^{-\beta PV}\,e^{-\beta U(\vec s^N;L)}$$
- **Drop the constants.** $\Delta$, $N!$ and $\Lambda^{3N}$ are the same for every state. MC only ever uses the **ratio** $f(n)/f(o)$, so they cancel. With $f(V)=V$:
$$\boxed{f(V,\vec s^N)\;\propto\;V^{N-1}\,e^{-\beta PV}\,e^{-\beta U(\vec s^N;L)}}$$

| Factor | What it does |
|---|---|
| $V^{N-1}$ | bigger box, more room for the atoms: favours large $V$ |
| $e^{-\beta PV}$ | outside pressure pushes the box smaller: penalises large $V$ |
| $e^{-\beta U}$ | the usual Boltzmann factor for the arrangement of the atoms |

**3. Put $f$ into detailed balance**
$$f(o)\,\alpha(o\to n)\,\text{acc}(o\to n)=f(n)\,\alpha(n\to o)\,\text{acc}(n\to o)
\ \Rightarrow\ 
\frac{\text{acc}(o\to n)}{\text{acc}(n\to o)}=\frac{f(n)\,\alpha(n\to o)}{f(o)\,\alpha(o\to n)}$$
($f$ = probability of the state, $\alpha$ = probability of proposing the move, acc = probability of accepting it.) For a symmetric proposal the $\alpha$'s cancel, so $\text{acc}(o\to n)=\min\{1,f(n)/f(o)\}$. So for each move we only need $f(n)/f(o)$.

**Move 1: translation (displacement).** Move one atom with the box unchanged: $x_n=x_o+(2u-1)\Delta r_{\max}$ (same for $y$, $z$), so $\alpha=\frac{1}{8\Delta r_{\max}^3}$ both ways and it cancels. $V$ is the same, so $V^{N-1}$ and $e^{-\beta PV}$ cancel:
$$\frac{f(n)}{f(o)}=\frac{\cancel{V^{N-1}}\,\cancel{e^{-\beta PV}}\,e^{-\beta U_n}}{\cancel{V^{N-1}}\,\cancel{e^{-\beta PV}}\,e^{-\beta U_o}}=e^{-\beta\Delta U}
\qquad\Rightarrow\qquad\boxed{\text{acc}=\min\{1,\ e^{-\beta\Delta U}\}}\quad(\text{the same as NVT})$$

**Move 2: volume change.** Change the box and **scale every atom with it**: $\vec s$ is fixed and $\vec r_i\to(L_n/L_o)\,\vec r_i$.
```
 old box (V_o)          new box (V_n > V_o)
 +--------+             +-----------+
 | •   •  |    scale    | •     •   |    same s for every atom,
 |   •    |   ──────►   |    •      |    but all distances r_ij
 | •    • |             | •      •  |    change → U changes
 +--------+             +-----------+
```
Proposal: $V_n=V_o+(2u-1)\Delta V_{\max}$, uniform in $V$, so $\alpha=\frac{1}{2\Delta V_{\max}}$ both ways and it cancels. All three factors depend on $V$, so **nothing cancels** in $f$:
$$\frac{f(n)}{f(o)}=\frac{V_n^{N-1}\,e^{-\beta PV_n}\,e^{-\beta U_n}}{V_o^{N-1}\,e^{-\beta PV_o}\,e^{-\beta U_o}}=\left(\frac{V_n}{V_o}\right)^{N-1}e^{-\beta P(V_n-V_o)}\,e^{-\beta(U_n-U_o)}$$
$$\boxed{\text{acc}(o\to n)=\min\left\{1,\ \left(\frac{V_n}{V_o}\right)^{N-1}e^{-\beta P\Delta V}\,e^{-\beta\Delta U}\right\}}$$
Even though no atom moves relative to the box, $U$ must be recomputed, because the real distances $r_{ij}=L\,s_{ij}$ change.
(For molecules, rotation and internal moves behave like translation: $V$ is fixed, so $\min\{1,e^{-\beta\Delta U}\}$.)

**Other ways to step the volume (Jacobian).** You can step uniformly in $V$, $\ln V$ or $L$. The proposal must be symmetric **in the variable you step in**, and $f$ must be written as a density in that same variable:

| Step in | Proposal | Density in that variable | $\dfrac{\text{acc}(o\to n)}{\text{acc}(n\to o)}=\dfrac{f(n)}{f(o)}$ |
|---|---|---|---|
| (a) $V$ | $V_n=V_o+(2u-1)\Delta V_{\max}$ | $V^{N-1}e^{-\beta PV}e^{-\beta U}$ | $\left(\dfrac{V_n}{V_o}\right)^{N-1}e^{-\beta P\Delta V}e^{-\beta\Delta U}$ |
| (b) $\ln V$ | $\ln V_n=\ln V_o+(2u-1)\Delta\ln V_{\max}$ | $dV=V\,d\ln V$: $V^{N}e^{\dots}$ | $\left(\dfrac{V_n}{V_o}\right)^{N}e^{-\beta P\Delta V}e^{-\beta\Delta U}$ |
| (c) $L$ | $L_n=L_o+(2u-1)\Delta L_{\max}$ | $dV=3L^2dL$: $L^{3N-1}e^{\dots}$ | $\left(\dfrac{L_n}{L_o}\right)^{3N-1}e^{-\beta P\Delta V}e^{-\beta\Delta U}$ |

**Acceptance** $=\min\{1,\text{ratio}\}$ for whichever row you use. For (a), in one exponential:
$$\boxed{\text{acc}=\min\left\{1,\ \exp\!\Big[-\beta(\Delta U+P\Delta V)+(N-1)\ln\tfrac{V_n}{V_o}\Big]\right\}}$$
> ⚠ Most textbooks (Frenkel–Smit) use $V^N$, not $V^{N-1}$. The exponents then become $N$, $N+1$ and $3N+2$. Never mix the two conventions.

- Volume move: scale **all positions** with the box ($\vec s$ fixed), then recompute the **whole** $U$ ($O(N^2)$) and $U_{lrc}$. Reject $V_n\le0$. Keep $r_c<L/2$.
- Each cycle has $N+1$ moves: translation with probability $\frac{N}{N+1}$ and volume with probability $\frac{1}{N+1}$, chosen **at random**.
- Outputs: $\langle\rho\rangle$, $H=\langle U+K\rangle+P\langle V\rangle$, and $\kappa_T=\dfrac{\langle V^2\rangle-\langle V\rangle^2}{kT\langle V\rangle}$.

---
## C. μVT: Grand Canonical MC (GCMC)

**Why (Lec 8): adsorption of a gas in a slit pore.**
With NVT you would have to simulate (1) the whole adsorbent, which is macroscopic, and (2) the external gas. With GCMC you simulate **only the pore**, held in equilibrium with a reservoir at fixed $\mu$ and $T$. This is computationally much cheaper. $N$ fluctuates.

**1. Partition function**
$$\Xi(\mu,V,T)=\sum_{N=0}^{\infty}\frac{e^{\beta\mu N}}{N!\,\Lambda^{3N}}\int e^{-\beta U(\vec r^N)}\,d\vec r^N=\sum_{N=0}^{\infty}\frac{V^N\,e^{\beta\mu N}}{N!\,\Lambda^{3N}}\int e^{-\beta U}\,d\vec s^N$$
**2. Probability of a microstate** $(\vec s^N;N)$:
$$\boxed{f(\vec s^N;N)\propto\frac{V^N\,e^{\beta\mu N}}{N!\,\Lambda^{3N}}\,e^{-\beta U(\vec s^N)}}$$

**3. Detailed balance for the three moves.** Insertion and deletion are attempted with **equal probability**, so $\alpha(o\to n)=\alpha(n\to o)$ (as in the notes) and the ratio is just $f(n)/f(o)$.

**(i) Displacement** ($N$ fixed): every prefactor cancels:
$$\text{acc}=\min\{1,\ e^{-\beta\Delta U}\}$$

**(ii) Insertion** $N\to N+1$:
$$f(o)\propto\frac{V^Ne^{\beta\mu N}}{N!\,\Lambda^{3N}}e^{-\beta U(o)},\qquad f(n)\propto\frac{V^{N+1}e^{\beta\mu(N+1)}}{(N+1)!\,\Lambda^{3(N+1)}}e^{-\beta U(n)}$$
$$\frac{\text{acc}(o\to n)}{\text{acc}(n\to o)}=\frac{f(n)}{f(o)}=\frac{V\,e^{\beta\mu}}{(N+1)\Lambda^3}\,e^{-\beta\Delta U}
\quad\Rightarrow\quad
\boxed{\text{acc}_{\text{ins}}=\min\left\{1,\ \frac{V\,e^{\beta\mu}}{(N+1)\,\Lambda^3}\,e^{-\beta\Delta U}\right\}}$$

**(iii) Deletion** $N\to N-1$:
$$f(n)\propto\frac{V^{N-1}e^{\beta\mu(N-1)}}{(N-1)!\,\Lambda^{3(N-1)}}e^{-\beta U(n)}
\quad\Rightarrow\quad
\frac{f(n)}{f(o)}=\frac{N\Lambda^3}{V\,e^{\beta\mu}}\,e^{-\beta\Delta U}$$
$$\boxed{\text{acc}_{\text{del}}=\min\left\{1,\ \frac{N\,\Lambda^3}{V\,e^{\beta\mu}}\,e^{-\beta\Delta U}\right\}}$$

**4. The same rules in terms of activity or fugacity**
- **Activity:** from $\beta\mu=\ln\rho\Lambda^3+\beta\mu^{ex}$, we get $\dfrac{e^{\beta\mu}}{\Lambda^3}=\rho\,e^{\beta\mu^{ex}}\equiv z$
- **Fugacity:** $kT\ln\dfrac fP=\mu(T,P)-\mu^{ig}(T,P)$ with $\mu^{ig}=kT\ln\dfrac{P\Lambda^3}{kT}$. This gives $\ln\dfrac fP=\beta\mu-\ln\dfrac{P\Lambda^3}{kT}$, so $\dfrac{e^{\beta\mu}}{\Lambda^3}=\beta f$.
$$\boxed{\text{acc}_{\text{ins}}=\min\left\{1,\ \frac{zV}{N+1}e^{-\beta\Delta U}\right\}=\min\left\{1,\ \frac{\beta fV}{N+1}e^{-\beta\Delta U}\right\}}$$
$$\boxed{\text{acc}_{\text{del}}=\min\left\{1,\ \frac{N}{zV}e^{-\beta\Delta U}\right\}=\min\left\{1,\ \frac{N}{\beta fV}e^{-\beta\Delta U}\right\}}$$
> ⚠ In your handwritten notes the activity $z$ looks like a "3", e.g. "$3V/(N+1)$". It is $zV/(N+1)$.

*Sanity check:* for an ideal-gas reservoir, $f=P$, so $\beta fV=PV/kT$ is the number of ideal-gas molecules that would fill $V$.

**Algorithms (Lec 8)**
- **Insertion:** choose a point uniformly in the box. Compute $\Delta U$ (the new molecule interacting with all the others). If accepted, store it at index $N+1$ and set $N\leftarrow N+1$.
- **Deletion:** choose molecule $j$ at random. $\Delta U=-(\text{energy of }j\text{ with all others})$. If accepted, copy the coordinates of molecule $N$ into slot $j$ ($\vec r_j\leftarrow\vec r_N$) and set $N\leftarrow N-1$.
- Each step: choose displacement, insertion or deletion at random (insertion and deletion equally likely).
- **Output:** $\langle N\rangle$ at each $\mu$ (or $f$). Converting to pressure through the bulk equation of state gives the **adsorption isotherm**.
- **Limitation:** in dense fluids, insertions almost always overlap ($e^{-\beta\Delta U}\approx0$), so the acceptance is very low.

---
## D. Comparison: all moves in all ensembles

### 1. What each ensemble allows to change
| Ensemble | Fixed | Fluctuates | Partition function | $f(\text{microstate})\propto$ |
|---|---|---|---|---|
| NVT | $N,V,T$ | positions | $Q=\dfrac{1}{N!\Lambda^{3N}}\displaystyle\int e^{-\beta U}d\vec r^N$ | $e^{-\beta U}$ |
| NPT | $N,P,T$ | positions, $V$ | $\Delta=\dfrac{1}{N!\Lambda^{3N}}\displaystyle\int_0^\infty\Big[\dfrac{V^N}{f(V)}e^{-\beta PV}\int e^{-\beta U}d\vec s^N\Big]dV$ | $V^{N-1}e^{-\beta PV}e^{-\beta U}$ |
| μVT | $\mu,V,T$ | positions, $N$ | $\Xi=\displaystyle\sum_{N=0}^\infty\dfrac{V^Ne^{\beta\mu N}}{N!\Lambda^{3N}}\int e^{-\beta U}d\vec s^N$ | $\dfrac{V^Ne^{\beta\mu N}}{N!\Lambda^{3N}}e^{-\beta U}$ |

(NVE is normally sampled with MD, not MC.)

### 2. Every move: what changes, how it is proposed, and its acceptance
All proposals below are symmetric, so $\alpha$ cancels and $\text{acc}(o\to n)=\min\{1,f(n)/f(o)\}$. Here $\Delta U=U_n-U_o$, $\Delta V=V_n-V_o$, and $z=\dfrac{e^{\beta\mu}}{\Lambda^3}=\beta f$.

| Ensemble | Move | What changes | How it is proposed | $\text{acc}(o\to n)$ |
|---|---|---|---|---|
| NVT | translation | one atom's position | $x_n=x_o+(2u-1)\Delta r_{\max}$ (same for $y$, $z$) | $\min\{1,\ e^{-\beta\Delta U}\}$ |
| NVT | rotation / internal (molecules) | orientation, bond, angle, dihedral | symmetric random change | $\min\{1,\ e^{-\beta\Delta U}\}$ |
| NPT | translation | one atom ($V$ fixed) | as in NVT | $\min\{1,\ e^{-\beta\Delta U}\}$ |
| NPT | volume, step in $V$ | $V$; all $\vec r$ scaled, $\vec s$ fixed | $V_n=V_o+(2u-1)\Delta V_{\max}$ | $\min\Big\{1,\ \Big(\dfrac{V_n}{V_o}\Big)^{N-1}e^{-\beta P\Delta V}e^{-\beta\Delta U}\Big\}$ |
| NPT | volume, step in $\ln V$ | same | $\ln V_n=\ln V_o+(2u-1)\Delta\ln V_{\max}$ | $\min\Big\{1,\ \Big(\dfrac{V_n}{V_o}\Big)^{N}e^{-\beta P\Delta V}e^{-\beta\Delta U}\Big\}$ |
| NPT | volume, step in $L$ | same | $L_n=L_o+(2u-1)\Delta L_{\max}$ | $\min\Big\{1,\ \Big(\dfrac{L_n}{L_o}\Big)^{3N-1}e^{-\beta P\Delta V}e^{-\beta\Delta U}\Big\}$ |
| μVT | translation | one atom ($N$ fixed) | as in NVT | $\min\{1,\ e^{-\beta\Delta U}\}$ |
| μVT | insertion $N\to N+1$ | a new atom at a random point | uniform point in the box | $\min\Big\{1,\ \dfrac{V e^{\beta\mu}}{(N+1)\Lambda^3}e^{-\beta\Delta U}\Big\}=\min\Big\{1,\ \dfrac{zV}{N+1}e^{-\beta\Delta U}\Big\}$ |
| μVT | deletion $N\to N-1$ | remove a random atom $j$ | pick $j$ uniformly from $N$ | $\min\Big\{1,\ \dfrac{N\Lambda^3}{V e^{\beta\mu}}e^{-\beta\Delta U}\Big\}=\min\Big\{1,\ \dfrac{N}{zV}e^{-\beta\Delta U}\Big\}$ |

> Textbook convention ($V^N$ instead of $V^{N-1}$): the NPT exponents become $N$ (step in $V$), $N+1$ (step in $\ln V$) and $3N+2$ (step in $L$).

### 3. The pattern: one rule for every move
$$\boxed{\text{acc}(o\to n)=\min\Big\{1,\ \big[\text{factor from the variable that changed}\big]\times e^{-\beta\Delta U}\Big\}}$$

| What changed | Extra factor | Where it comes from in $f$ |
|---|---|---|
| only positions | $1$ | nothing else in $f$ changes |
| volume (step in $V$) | $\Big(\dfrac{V_n}{V_o}\Big)^{N-1}e^{-\beta P\Delta V}$ | $V^{N-1}$ and $e^{-\beta PV}$ |
| $N\to N+1$ | $\dfrac{zV}{N+1}$ | $V^N$, $e^{\beta\mu N}$, $\Lambda^{3N}$, $N!$ |
| $N\to N-1$ | $\dfrac{N}{zV}$ | the same factors, the other way |

*Consistency check:* insert a molecule into a system of $N$, then delete it from the $N+1$ system. The factors are $\dfrac{zV}{N+1}\times\dfrac{N+1}{zV}=1$. Forward and reverse moves balance, as detailed balance requires.

### 4. Practical comparison
| Move | Cost of $\Delta U$ | How often | Tuning knob | Watch out for |
|---|---|---|---|---|
| translation | $O(N)$ (one atom) | NVT: $N$ per cycle; NPT: probability $\frac{N}{N+1}$ | $\Delta r_{\max}$, aiming for about 50 % acceptance | too small is slow; too large gives many rejections |
| volume | $O(N^2)$ (whole $U$ plus $U_{lrc}$) | probability $\frac{1}{N+1}$ | $\Delta V_{\max}$ (equilibration only) | reject $V_n\le0$; keep $r_c<L/2$ |
| insertion | $O(N)$ (new atom) | equal to deletion | none ($\mu$ and $T$ fix it) | dense fluids: almost never accepted |
| deletion | $O(N)$ (atom $j$) | equal to insertion | none | after acceptance, move atom $N$ into slot $j$ |

## Exam points
- For each ensemble: write the partition function → $f(\text{microstate})$ → detailed balance → acceptance.
- NVT: why $\alpha$ cancels; tuning $\Delta r_m$. NPT: the Jacobian for $V$, $\ln V$ and $L$ moves; the $N-1$ vs $N$ convention.
- GCMC: insertion and deletion rules; conversion to activity and fugacity; the insertion and deletion algorithms.
- Comparison: every acceptance is $\min\{1,[\text{factor from what changed}]\times e^{-\beta\Delta U}\}$ (section D).
