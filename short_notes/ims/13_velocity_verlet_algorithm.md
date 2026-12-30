# 13 · Velocity-Verlet Algorithm

*Sources: Lec 11 (algorithm, forces, initial velocities), Lec 13 (Liouville/Trotter derivation).*

## Symbols in this note
| Symbol | Meaning |
|---|---|
| $\vec r$, $\vec v$, $\vec p=m\vec v$ | position, velocity, momentum |
| $\vec F$ | force (written $\vec f$ in the lecture) |
| $x_n$, $v_n$, $F_n$ | values after $n$ steps (1D examples) |
| $\Delta t$ | time step |
| $G(x)=\dfrac{dF}{dx}$ | force gradient |
| $a$, $b$ | shorthands $\frac{\Delta t^2}{2m}G(x_n)$ and $\frac{\Delta t^2}{2m}G(x_{n+1})$ (area proof) |
| $J$, $\det J$ | Jacobian of one step; area scale factor |
| $iL$ | Liouville operator |
| $f(v_x)$, $F(v)$ | Maxwell–Boltzmann pdfs of one velocity component and of the speed |
| $N_f$ | number of degrees of freedom |

## Why we need it
Position Verlet (note 12) has two practical problems:
- it needs $\vec r(t-\Delta t)$ to start;
- it gives $\vec v(t)=\dfrac{\vec r(t+\Delta t)-\vec r(t-\Delta t)}{2\Delta t}$ one step **late**, so $\vec v(t+\Delta t)$ would need $\vec r(t+2\Delta t)$.

Velocity Verlet keeps the same accuracy, gives $\vec r$ and $\vec v$ at the **same** time, and starts from $\vec r(0)$ and $\vec v(0)$ alone.

## The algorithm

$$
\boxed{\;\vec r(t+\Delta t)=\vec r(t)+\vec v(t)\,\Delta t+\frac{\vec F(t)}{2m}\,\Delta t^2\;}\quad(1)
$$

$$
\boxed{\;\vec v(t+\Delta t)=\vec v(t)+\frac{\vec F(t)+\vec F(t+\Delta t)}{2m}\,\Delta t\;}\quad(2)
$$

**Order in each step:**
1. Update the position with (1).
2. Compute the new force $\vec F(t+\Delta t)$ from the new position (the only force call).
3. Update the velocity with (2).

The velocity uses the **average of the old and new forces**. Euler uses only the old force.

## Derivation from Taylor series

**Position (1):** the forward Taylor series of $\vec r$, kept up to $\Delta t^2$.

**Velocity (2):** apply the Taylor series to $\vec v$ instead of $\vec r$:

$$
\vec v(t+\Delta t)=\vec v(t)+\frac{d\vec v}{dt}\,\Delta t+\frac12\,\frac{d^2\vec v}{dt^2}\,\Delta t^2+\cdots
$$

Here $\dfrac{d\vec v}{dt}=\vec a(t)=\dfrac{\vec F(t)}{m}$. The second derivative $\dfrac{d^2\vec v}{dt^2}=\dfrac{d\vec a}{dt}$ is unknown, so estimate it from the accelerations at both ends of the step:

$$
\frac{d\vec a}{dt}\approx\frac{\vec a(t+\Delta t)-\vec a(t)}{\Delta t}
$$

Substitute:

$$
\vec v(t+\Delta t)=\vec v(t)+\vec a(t)\,\Delta t+\frac12\big[\vec a(t+\Delta t)-\vec a(t)\big]\Delta t
$$

$$
\vec v(t+\Delta t)=\vec v(t)+\frac{\vec a(t)+\vec a(t+\Delta t)}{2}\,\Delta t
$$

With $\vec a=\vec F/m$ this is (2).

## Worked examples

**Spring** ($m=k=1$, $F=-x$, $x_0=1$, $v_0=0$, $\Delta t=0.1$):

$$
x_1=1+0+\frac{(-1)(0.01)}{2}=0.995,\qquad F_1=-0.995
$$

$$
v_1=0+\frac{-1-0.995}{2}(0.1)=-0.09975
$$

Exact values: $\cos0.1=0.99500$ and $-\sin0.1=-0.09983$. The energy goes from $0.5$ to $0.49999$: it fluctuates slightly but does not drift.

**Board example** ($m=1$, $F=-2x$, $x_0=0$, $v_0=1$, $\Delta t=0.1$):

$$
x_1=0+1(0.1)+0=0.1,\qquad F_1=-0.2
$$

$$
v_1=1+\frac{0+(-0.2)}{2}(0.1)=0.99
$$

$$
x_2=0.1+0.99(0.1)+\frac{-0.2}{2}(0.01)=0.198,\qquad F_2=-0.396
$$

$$
v_2=0.99+\frac{-0.2-0.396}{2}(0.1)=0.9602
$$

Exact velocities: $\cos(\sqrt2\times0.1)=0.990$ and $\cos(\sqrt2\times0.2)=0.9603$.

## Same trajectory as Verlet (equivalence)

**Velocity Verlet → Verlet.** Write velocity Verlet for two steps in a row:

$$
x_{n+1}=x_n+v_n\,\Delta t+\frac{F_n}{2m}\,\Delta t^2 \tag{a}
$$

$$
x_n=x_{n-1}+v_{n-1}\,\Delta t+\frac{F_{n-1}}{2m}\,\Delta t^2 \tag{b}
$$

$$
v_n=v_{n-1}+\frac{F_{n-1}+F_n}{2m}\,\Delta t \tag{c}
$$

Subtract (b) from (a):

$$
x_{n+1}-x_n=x_n-x_{n-1}+(v_n-v_{n-1})\,\Delta t+\frac{F_n-F_{n-1}}{2m}\,\Delta t^2
$$

Use (c):

$$
(v_n-v_{n-1})\,\Delta t=\frac{F_{n-1}+F_n}{2m}\,\Delta t^2
$$

$$
x_{n+1}-x_n=x_n-x_{n-1}+\frac{F_{n-1}+F_n+F_n-F_{n-1}}{2m}\,\Delta t^2
$$

The $F_{n-1}$ terms cancel:

$$
\boxed{\;x_{n+1}=2x_n-x_{n-1}+\frac{F_n}{m}\,\Delta t^2\;}
$$

This is position Verlet.

**Verlet → velocity Verlet.** Start from Verlet and the central-difference velocity:

$$
v_n=\frac{x_{n+1}-x_{n-1}}{2\Delta t}\quad\Rightarrow\quad x_{n-1}=x_{n+1}-2\Delta t\,v_n
$$

Put this into Verlet:

$$
x_{n+1}=2x_n-x_{n+1}+2\Delta t\,v_n+\frac{F_n}{m}\,\Delta t^2
$$

$$
2x_{n+1}=2x_n+2\Delta t\,v_n+\frac{F_n}{m}\,\Delta t^2
$$

$$
x_{n+1}=x_n+v_n\,\Delta t+\frac{F_n}{2m}\,\Delta t^2
$$

This is equation (1).

**Number check:** in the board example velocity Verlet gives $x_2=0.198$, and position Verlet with the same start gives $x(0.2)=0.198$. The central difference $\frac{0.198-0}{0.2}=0.99$ equals $v_1$.

## How it is coded: kick–drift–kick
```
v(t+Δt/2) = v(t) + F(t)/m · Δt/2          # half kick
r(t+Δt)   = r(t) + v(t+Δt/2) · Δt          # drift
F(t+Δt)   = force(r(t+Δt))                 # ONE force call per step
v(t+Δt)   = v(t+Δt/2) + F(t+Δt)/m · Δt/2   # half kick
```
Substituting the first line into the second gives (1). The first and last lines together give (2). Only $\vec r$, $\vec v$ and $\vec F$ need to be stored.

## Derivation from the Liouville operator (Trotter splitting; Lec 13)

**What we want.** Start from the **exact** time evolution and approximate it in a controlled way. This shows why velocity Verlet is reversible and area-preserving.

**1. The Liouville operator.** For any quantity $f(r,p)$, the chain rule gives

$$
\frac{df}{dt}=\dot r\,\frac{\partial f}{\partial r}+\dot p\,\frac{\partial f}{\partial p}
$$

$$
iL=\dot r\,\frac{\partial}{\partial r}+\dot p\,\frac{\partial}{\partial p},\qquad \frac{df}{dt}=iL\,f
$$

From Hamilton's equations:

$$
\dot r=\frac{p}{m},\qquad \dot p=F(r)
$$

**2. The formal solution.** Like $\frac{dy}{dt}=ay\Rightarrow y(t)=e^{at}y(0)$:

$$
f(t)=e^{iLt}f(0),\qquad f(t+\Delta t)=e^{iL\Delta t}f(t)
$$

This is exact, but the exponential of the full operator cannot be evaluated.

**3. Split into two easy pieces.**

$$
iL=iL_r+iL_p,\qquad iL_r=\frac{p}{m}\frac{\partial}{\partial r},\qquad iL_p=F(r)\frac{\partial}{\partial p}
$$

The exponential of a derivative is a **shift**. By Taylor series:

$$
e^{c\,\frac{d}{dr}}f(r)=f+c\,f'+\frac{c^2}{2!}f''+\cdots=f(r+c)
$$

Example with $f=r^2$:

$$
\Big(1+c\frac{d}{dr}+\frac{c^2}{2}\frac{d^2}{dr^2}\Big)r^2=r^2+2cr+c^2=(r+c)^2
$$

In $iL_r$ the coefficient $p/m$ does not depend on $r$, so it is a constant shift of $r$, a **drift**:

$$
e^{iL_r\Delta t}f(r,p)=f\Big(r+\frac{p}{m}\Delta t,\;p\Big)
$$

In $iL_p$ the coefficient $F(r)$ does not depend on $p$, so it is a constant shift of $p$, a **kick**:

$$
e^{iL_p\Delta t}f(r,p)=f\big(r,\;p+F(r)\,\Delta t\big)
$$

**4. The order matters.** $L_r$ and $L_p$ do not commute:

$$
e^{(iL_r+iL_p)\Delta t}\neq e^{iL_r\Delta t}\,e^{iL_p\Delta t}
$$

Example: $F=-r$, $m=1$, $\Delta t=0.5$, start $(r,p)=(1,\,0.4)$.

$$
\text{drift then kick:}\quad(1,\,0.4)\to(1.2,\,0.4)\to(1.2,\,-0.2)
$$

$$
\text{kick then drift:}\quad(1,\,0.4)\to(1,\,-0.1)\to(0.95,\,-0.1)
$$

**5. Trotter splitting (symmetric).** The lecture form is

$$
e^{A+B}=\lim_{P\to\infty}\Big(e^{B/2P}\,e^{A/P}\,e^{B/2P}\Big)^P
$$

For one finite step:

$$
e^{(A+B)\Delta t}=e^{B\Delta t/2}\,e^{A\Delta t}\,e^{B\Delta t/2}+O(\Delta t^3)
$$

With $B=iL_p$ (kick) and $A=iL_r$ (drift):

$$
\boxed{\;e^{iL\Delta t}\approx e^{iL_p\Delta t/2}\;e^{iL_r\Delta t}\;e^{iL_p\Delta t/2}\;}
$$

Read it as **half kick → drift → half kick**. The product is symmetric, so it reads the same from either end.

**6. The three moves give velocity Verlet.**

$$
p_{n+\frac12}=p_n+F(r_n)\,\frac{\Delta t}{2}
$$

$$
r_{n+1}=r_n+\frac{p_{n+\frac12}}{m}\,\Delta t
$$

$$
p_{n+1}=p_{n+\frac12}+F(r_{n+1})\,\frac{\Delta t}{2}
$$

Put the first move into the second:

$$
r_{n+1}=r_n+\frac{p_n}{m}\,\Delta t+\frac{F(r_n)}{2m}\,\Delta t^2
$$

Add the first and third moves:

$$
p_{n+1}=p_n+\frac{F(r_n)+F(r_{n+1})}{2}\,\Delta t
$$

Divide by $m$ to get (2). **This is velocity Verlet.**

**Worked step** (same start as in 4): half kick $p=0.4-0.25=0.15$; drift $r=1+0.15(0.5)=1.075$; half kick $p=0.15-1.075(0.25)=-0.11875$.

| Order | End point $(r,\,p)$ |
|---|---|
| Exact | $(1.0694,\,-0.1284)$ |
| Half kick → drift → half kick | $(1.075,\,-0.1188)$ |
| Drift then kick | $(1.2,\,-0.2)$ |
| Kick then drift | $(0.95,\,-0.1)$ |

**7. What we get for free.**
- **Reversible:** the product is symmetric, so its inverse is the same product with $-\Delta t$.
- **Area-preserving:** each factor is a shear with $\det=1$.
- **Error:** $O(\Delta t^3)$ per step, from the Trotter formula.

## Area preservation: $\det J=1$ for any force

**Step 1: velocity Verlet in normal form.**

$$
x_{n+1}=x_n+v_n\,\Delta t+\frac{F(x_n)}{2m}\,\Delta t^2
$$

$$
v_{n+1}=v_n+\frac{F(x_n)+F(x_{n+1})}{2m}\,\Delta t
$$

**Step 2: rewrite so the new values use only the old $(x_n,\,v_n)$.** The first equation already does. The second contains $F(x_{n+1})$, so put the first equation inside it:

$$
v_{n+1}=v_n+\frac{\Delta t}{2m}\Big[F(x_n)+F\Big(x_n+v_n\,\Delta t+\frac{F(x_n)}{2m}\Delta t^2\Big)\Big]
$$

Now velocity Verlet is a map:

$$
(x_n,\,v_n)\;\longrightarrow\;(x_{n+1},\,v_{n+1})
$$

**Step 3: the Jacobian.** Use the shorthands

$$
a=\frac{\Delta t^2}{2m}\,G(x_n),\qquad b=\frac{\Delta t^2}{2m}\,G(x_{n+1})
$$

Row 1 (from the $x_{n+1}$ equation):

$$
\frac{\partial x_{n+1}}{\partial x_n}=1+a,\qquad \frac{\partial x_{n+1}}{\partial v_n}=\Delta t
$$

Row 2 (from the $v_{n+1}$ equation). The chain rule gives

$$
\frac{\partial F(x_{n+1})}{\partial x_n}=G(x_{n+1})\,\frac{\partial x_{n+1}}{\partial x_n}
$$

so:

$$
\frac{\partial v_{n+1}}{\partial x_n}=\frac{\Delta t}{2m}\Big[G(x_n)+G(x_{n+1})(1+a)\Big]=\frac{a+b(1+a)}{\Delta t}
$$

$$
\frac{\partial v_{n+1}}{\partial v_n}=1+\frac{\Delta t}{2m}\,G(x_{n+1})\,\Delta t=1+b
$$

$$
J=\begin{pmatrix}
1+a & \Delta t\\[1ex]
\dfrac{a+b(1+a)}{\Delta t} & 1+b
\end{pmatrix}
$$

**Step 4: the determinant.**

$$
\det J=(1+a)(1+b)-\Delta t\cdot\frac{a+b(1+a)}{\Delta t}
$$

$$
\det J=(1+a)(1+b)-a-b(1+a)
$$

$$
\det J=(1+a)\big[(1+b)-b\big]-a=(1+a)-a
$$

$$
\boxed{\;\det J=1\;}
$$

**Spring check** ($F=-x$, $m=1$): $G=-1$, so $a=b=-\frac{\Delta t^2}{2}$:

$$
x_{n+1}=\Big(1-\frac{\Delta t^2}{2}\Big)x_n+\Delta t\,v_n
$$

$$
v_{n+1}=-\Delta t\Big(1-\frac{\Delta t^2}{4}\Big)x_n+\Big(1-\frac{\Delta t^2}{2}\Big)v_n
$$

$$
\det J=\Big(1-\frac{\Delta t^2}{2}\Big)^2+\Delta t^2\Big(1-\frac{\Delta t^2}{4}\Big)=1-\Delta t^2+\frac{\Delta t^4}{4}+\Delta t^2-\frac{\Delta t^4}{4}=1
$$

For $\Delta t=0.1$: $J=\begin{pmatrix}0.995&0.1\\-0.09975&0.995\end{pmatrix}$ and $\det J=0.990025+0.009975=1$.

**Same result as three shears.** In $(r,p)$ variables:

$$
\text{half kick: }\begin{pmatrix}1&0\\ \tfrac{\Delta t}{2}G(r)&1\end{pmatrix},\qquad \text{drift: }\begin{pmatrix}1&\tfrac{\Delta t}{m}\\0&1\end{pmatrix}
$$

Each sub-step changes only one coordinate, by an amount that depends only on the other coordinate. That is a shear: it slants the cell but keeps its area. Each has $\det=1$, so the product has $\det=1$, also with $3N$ positions and $3N$ momenta. Together with time reversibility, this is why the energy shows no long-term drift.

**Euler for comparison** (same general force):

$$
\det J_{\text{Euler}}=1-\frac{\Delta t^2}{m}\,G(x_n)\neq1
$$

## Forces (Lec 11)

The force is minus the slope of the pair potential:

$$
f(r)=-\frac{du}{dr}
$$

It acts along the line joining the atoms. With $\vec r_{ij}=\vec r_i-\vec r_j$:

$$
\vec F_i=\sum_{j\neq i}f(r_{ij})\,\frac{\vec r_{ij}}{r_{ij}}
$$

If $f>0$, atom $i$ is pushed away from $j$ (repulsion). If $f<0$, it is pulled towards $j$ (attraction).

**Lennard-Jones:**

$$
u(r)=4\varepsilon\Big[\Big(\frac{\sigma}{r}\Big)^{12}-\Big(\frac{\sigma}{r}\Big)^{6}\Big]
$$

$$
\frac{du}{dr}=4\varepsilon\Big[-\frac{12\,\sigma^{12}}{r^{13}}+\frac{6\,\sigma^{6}}{r^{7}}\Big]
$$

$$
\boxed{\;f(r)=\frac{24\varepsilon}{r}\Big[2\Big(\frac{\sigma}{r}\Big)^{12}-\Big(\frac{\sigma}{r}\Big)^{6}\Big]\;}
$$

The force is zero at $r=2^{1/6}\sigma=1.122\,\sigma$, the bottom of the well.

Examples:

$$
r=\sigma:\quad f=\frac{24\varepsilon}{\sigma}\big[2-1\big]=+24\,\frac{\varepsilon}{\sigma}\quad\text{(repulsive)}
$$

$$
r=1.5\sigma:\quad f=\frac{24\varepsilon}{1.5\sigma}\big[2(0.00771)-0.08779\big]=-1.158\,\frac{\varepsilon}{\sigma}\quad\text{(attractive)}
$$

In practice: by Newton's third law $\vec F_{ji}=-\vec F_{ij}$, so each pair is computed once. Use minimum-image distances and the cutoff.

## Maxwell–Boltzmann distribution

**What it answers.** At temperature $T$, atoms move at different velocities. The MB distribution gives the **fraction** of atoms with a velocity near any given value.

**A. One component $v_x$.** Start from the Boltzmann factor with $E=\frac12mv_x^2$:

$$
f(v_x)=C\,e^{-m v_x^2/2k_BT}
$$

Normalise, $\int_{-\infty}^{\infty}f(v_x)\,dv_x=1$, using the Gaussian integral:

$$
\int_{-\infty}^{\infty}e^{-a x^2}dx=\sqrt{\frac{\pi}{a}},\qquad a=\frac{m}{2k_BT}\quad\Rightarrow\quad C=\sqrt{\frac{m}{2\pi k_BT}}
$$

$$
\boxed{\;f(v_x)=\sqrt{\frac{m}{2\pi k_BT}}\;\exp\!\Big(-\frac{m v_x^2}{2k_BT}\Big)\;}
$$

It is a **pdf**: $f(v_x)\,dv_x$ is the probability that $v_x$ lies between $v_x$ and $v_x+dv_x$. Comparing with the normal distribution $\frac{1}{\sqrt{2\pi\sigma^2}}e^{-x^2/2\sigma^2}$ shows it is a Gaussian with

$$
\text{mean}=0,\qquad \sigma^2=\frac{k_BT}{m}
$$

**B. Three components.** $v_x$, $v_y$, $v_z$ are independent, so multiply:

$$
\boxed{\;f(v_x,v_y,v_z)=\Big(\frac{m}{2\pi k_BT}\Big)^{3/2}\exp\!\Big(-\frac{m(v_x^2+v_y^2+v_z^2)}{2k_BT}\Big)\;}
$$

**C. Speed $v=\lvert\vec v\rvert$.** All velocity vectors with speed between $v$ and $v+dv$ lie in a spherical shell of volume $4\pi v^2\,dv$:

$$
\boxed{\;F(v)=4\pi v^2\Big(\frac{m}{2\pi k_BT}\Big)^{3/2}\exp\!\Big(-\frac{m v^2}{2k_BT}\Big)\;}
$$

This is not a Gaussian: the $v^2$ factor makes it zero at $v=0$.

**D. Key results.**

$$
\langle v_x\rangle=0,\qquad \langle v_x^2\rangle=\frac{k_BT}{m},\qquad \Big\langle\tfrac12mv_x^2\Big\rangle=\tfrac12k_BT\ \text{per component (equipartition)}
$$

For $N$ atoms in 3D, $K=\frac32Nk_BT$, which gives $T_{\text{inst}}=\frac{2K}{N_fk_B}$.

Most probable speed: set $\frac{d}{dv}\big[v^2e^{-mv^2/2k_BT}\big]=0$:

$$
2v\,e^{-mv^2/2k_BT}-\frac{m v^3}{k_BT}\,e^{-mv^2/2k_BT}=0\quad\Rightarrow\quad v_p^2=\frac{2k_BT}{m}
$$

$$
v_p=\sqrt{\frac{2k_BT}{m}},\qquad \langle v\rangle=\sqrt{\frac{8k_BT}{\pi m}},\qquad v_{\text{rms}}=\sqrt{\frac{3k_BT}{m}},\qquad v_p<\langle v\rangle<v_{\text{rms}}
$$

**Example: argon at 300 K** ($m=6.63\times10^{-26}$ kg):

$$
\sqrt{\frac{k_BT}{m}}=250\ \text{m/s},\quad v_p=353\ \text{m/s},\quad \langle v\rangle=399\ \text{m/s},\quad v_{\text{rms}}=433\ \text{m/s}
$$

## Initial velocities (Lec 11)

At equilibrium each component follows the Gaussian in part A, with $\langle v_\alpha\rangle=0$ and $\langle v_\alpha^2\rangle=k_BT/m$.

**Recipe:**
1. **Random:** draw each $v_\alpha$ at random (Gaussian with $\sigma=\sqrt{k_BT/m}$, or even uniform).
2. **Remove drift:** subtract the centre-of-mass velocity so the box does not fly away:

$$
\vec v_i\;\leftarrow\;\vec v_i-\frac1N\sum_j\vec v_j
$$

3. **Rescale to the target temperature:**

$$
T_{\text{inst}}=\frac{2K}{N_f\,k_B},\qquad \lambda=\sqrt{\frac{T_{\text{target}}}{T_{\text{inst}}}},\qquad \vec v_i\;\leftarrow\;\lambda\,\vec v_i
$$

The factor is a square root because $T\propto K\propto v^2$. Even a uniform start is fine: collisions turn it into Maxwell–Boltzmann within a few hundred steps.

**Degrees of freedom.** With the centre-of-mass velocity at zero, total momentum stays fixed, which removes one degree of freedom per direction:

$$
N_f=3N-3\ \text{(3D)},\qquad N_f=N-1\ \text{(1D)}
$$

**Example:** 3 atoms in 1D, $m=k_B=1$, target $T=1$, random start $v=(1.0,\ 2.0,\ -0.6)$.

$$
v_{\text{cm}}=\frac{1.0+2.0-0.6}{3}=0.8\quad\Rightarrow\quad v=(0.2,\ 1.2,\ -1.4)
$$

$$
K=\tfrac12(0.04+1.44+1.96)=1.72,\qquad T_{\text{inst}}=\frac{2(1.72)}{2}=1.72
$$

$$
\lambda=\sqrt{\frac{1}{1.72}}=0.7625\quad\Rightarrow\quad v=(0.15,\ 0.92,\ -1.07)
$$

Check: the sum is $0$ and $K=\frac12(0.7625)^2(3.44)=1.00$, so $T=1$.

## Exam points
- Why it is needed: position Verlet gives $v(t)$ late and needs $\vec r(-\Delta t)$.
- Write (1) and (2) and the order of operations; derive (2) from the Taylor series of $\vec v$; give the kick–drift–kick form.
- Equivalence with Verlet in both directions.
- Trotter derivation: Liouville operator, shift operators, order matters, symmetric split → velocity Verlet.
- Area: normal form → write $v_{n+1}$ in terms of $(x_n,v_n)$ → $J$ → $\det J=1$; shears picture; Euler $\det J\neq1$.
- LJ force from $-du/dr$; zero at $2^{1/6}\sigma$.
- Maxwell–Boltzmann: normalise the Gaussian, 3D form, speed distribution, $v_p$, $\langle v\rangle$, $v_{\text{rms}}$.
- Initial velocities: random → remove drift → rescale with $\lambda$; $N_f=3N-3$.
