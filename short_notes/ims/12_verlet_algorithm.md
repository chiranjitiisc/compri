# 12 · Verlet Algorithm (and Leap-frog)

*Source: Lec 11 "Molecular dynamics".*

## Symbols in this note
| Symbol | Meaning |
|---|---|
| $\vec r(t)$, $\vec v(t)$ | position and velocity at time $t$ |
| $\vec F(t)$, $m$ | force on the atom at time $t$; its mass |
| $\Delta t$ | time step |
| $\vec r^{\,(n)}$ | $n$-th time derivative of $\vec r$: $\vec r^{\,(1)}=\vec v$, $\vec r^{\,(2)}=\vec F/m$ |
| $O(\Delta t^k)$ | "error of order $\Delta t^k$": halving $\Delta t$ cuts the error by $2^k$ |
| $x_n$ | position after $n$ steps (in the worked examples) |
| $v_{n\pm\frac12}$ | half-step velocity: average velocity over the step that ends or starts at $x_n$ |
| $G(x)=\dfrac{dF}{dx}$ | force gradient (slope of the force) |
| $J$ | Jacobian of one step: how the new state depends on the old state |
| $\det J$ | factor by which a small phase-space area is multiplied in one step |

## What problem are we solving?
MD evolves positions and momenta with Newton's 2nd law, $\vec F_i=m_i\ddot{\vec r}_i$:
$$
\frac{d^2\vec r_i}{dt^2}=\frac{\vec F_i(\vec r_1,\dots,\vec r_N)}{m_i}
$$
That is $3N$ second-order ODEs (or $6N$ first-order ones). The force on each atom depends on **all** the others, so they cannot be solved on paper. We **step forward in time**: from the state at $t$, predict the state at $t+\Delta t$, and repeat. The rule for one step is the **integrator**.

**Why the obvious rule (Euler) fails.** Euler's method is
$$
x(t+\Delta t)=x+v\,\Delta t,\qquad v(t+\Delta t)=v+\frac Fm\,\Delta t
$$
On a spring ($m=k=1$, $F=-x$, $x_0=1$, $v_0=0$, $\Delta t=0.1$):

$$
x_1=1,\quad v_1=-0.1,\quad E_1=\tfrac12(0.01)+\tfrac12(1)=0.505
$$

The energy started at $0.5$, so it grew by **1 % in one step**. Each Euler step multiplies $E$ by $(1+\Delta t^2)$, so the phase-space orbit spirals outwards and the system heats up.

**A good integrator** must be:
1. **time-reversible** (running it with $-\Delta t$ retraces the path)
2. **area-preserving** (phase-space area is conserved, as in Liouville's theorem)
3. free of **long-term energy drift**
4. cheap: **one force evaluation per step** (the force calculation is the most expensive step)

Euler fails 1–3. The Verlet family passes all four.

## MD vs MC (Lec 11)
- MD gives **dynamics**: time correlation functions and transport ($D$, $\eta$, $\lambda$).
- MD parallelises easily.
- MD cannot change $N$, so it cannot do $\mu VT$ or Gibbs-ensemble simulations.
- MC is simpler for discontinuous potentials (hard spheres, square wells).

## Intuition
To guess the next position: **repeat the last step, then correct the guess with the force.**
$$
\vec r(t+\Delta t)=\underbrace{\vec r(t)+\big[\vec r(t)-\vec r(t-\Delta t)\big]}_{\text{repeat the last step}}+\underbrace{\frac{\vec F(t)}{m}\,\Delta t^2}_{\text{force correction}}
$$

## Derivation from the general Taylor series

**Step 1: the general Taylor series.** For a smooth function $f(x)$ expanded around a point $a$:

$$
f(x)=\sum_{n=0}^{\infty}\frac{f^{(n)}(a)}{n!}\,(x-a)^n
$$

$$
f(x)=f(a)+f'(a)\,(x-a)+\frac{f''(a)}{2!}\,(x-a)^2+\frac{f'''(a)}{3!}\,(x-a)^3+\frac{f''''(a)}{4!}\,(x-a)^4+\cdots
$$

**Step 2: apply it to the position.** Replace

$$
f\;\to\;\vec r,\qquad x\;\to\;t+\Delta t,\qquad a\;\to\;t,\qquad\text{so}\qquad x-a=\Delta t
$$

$$
\vec r(t+\Delta t)=\sum_{n=0}^{\infty}\frac{\vec r^{\,(n)}(t)}{n!}\,\Delta t^{\,n}
$$

**Step 3: name the derivatives.**

$$
\vec r^{\,(0)}=\vec r,\qquad\vec r^{\,(1)}=\vec v,\qquad\vec r^{\,(2)}=\vec a=\frac{\vec F}{m}\ \ (\text{Newton}),\qquad\vec r^{\,(3)}=\frac{d^3\vec r}{dt^3},\qquad\vec r^{\,(4)}=\frac{d^4\vec r}{dt^4}
$$

Forward expansion:

$$
\vec r(t+\Delta t)=\vec r+\vec v\,\Delta t+\frac{1}{2!}\frac{\vec F}{m}\,\Delta t^2+\frac{1}{3!}\,\vec r^{\,(3)}\,\Delta t^3+\frac{1}{4!}\,\vec r^{\,(4)}\,\Delta t^4+\cdots
$$

**Step 4: the backward expansion.** Evaluate at $x=t-\Delta t$, so $x-a=-\Delta t$:

$$
\vec r(t-\Delta t)=\sum_{n=0}^{\infty}\frac{\vec r^{\,(n)}(t)}{n!}\,(-\Delta t)^n=\sum_{n=0}^{\infty}(-1)^n\,\frac{\vec r^{\,(n)}(t)}{n!}\,\Delta t^{\,n}
$$

The factor $(-1)^n$ flips the sign of every **odd** term:

$$
\vec r(t-\Delta t)=\vec r-\vec v\,\Delta t+\frac{1}{2!}\frac{\vec F}{m}\,\Delta t^2-\frac{1}{3!}\,\vec r^{\,(3)}\,\Delta t^3+\frac{1}{4!}\,\vec r^{\,(4)}\,\Delta t^4-\cdots
$$

**Step 5: add the two series.**

$$
\vec r(t+\Delta t)+\vec r(t-\Delta t)=\sum_{n=0}^{\infty}\big[1+(-1)^n\big]\,\frac{\vec r^{\,(n)}(t)}{n!}\,\Delta t^{\,n}
$$

$$
1+(-1)^n=\begin{cases}2&n\text{ even}\\0&n\text{ odd}\end{cases}
$$

So **every odd term cancels exactly**, not just the $\Delta t^3$ one:

$$
\vec r(t+\Delta t)+\vec r(t-\Delta t)=2\left[\vec r+\frac{1}{2!}\frac{\vec F}{m}\,\Delta t^2+\frac{1}{4!}\,\vec r^{\,(4)}\,\Delta t^4+\cdots\right]
$$

$$
\vec r(t+\Delta t)+\vec r(t-\Delta t)=2\,\vec r(t)+\frac{\vec F(t)}{m}\,\Delta t^2+\frac{1}{12}\,\vec r^{\,(4)}\,\Delta t^4+\cdots
$$

**Step 6: rearrange and drop the small terms** (keep up to $\Delta t^2$):

$$
\boxed{\;\vec r(t+\Delta t)=2\,\vec r(t)-\vec r(t-\Delta t)+\frac{\vec F(t)}{m}\,\Delta t^2\;}
$$

The first term dropped is $\frac{1}{12}\,\vec r^{\,(4)}\,\Delta t^4$, so

$$
\text{local error per step}=O(\Delta t^4),\qquad\text{global error over a fixed time}=O(\Delta t^2)
$$

**Velocity: subtract instead of add.**

$$
\vec r(t+\Delta t)-\vec r(t-\Delta t)=\sum_{n=0}^{\infty}\big[1-(-1)^n\big]\,\frac{\vec r^{\,(n)}(t)}{n!}\,\Delta t^{\,n}
$$

Now only the **odd** terms survive ($1-(-1)^n=2$ for odd $n$, $0$ for even $n$):

$$
\vec r(t+\Delta t)-\vec r(t-\Delta t)=2\,\vec v\,\Delta t+\frac{2}{3!}\,\vec r^{\,(3)}\,\Delta t^3+\cdots
$$

Divide by $2\Delta t$:

$$
\boxed{\;\vec v(t)=\frac{\vec r(t+\Delta t)-\vec r(t-\Delta t)}{2\,\Delta t}\;}\qquad\text{error}=O(\Delta t^2)
$$

**The pattern to remember:**

$$
\text{forward}+\text{backward}\;\Rightarrow\;\text{even terms}\;\Rightarrow\;\text{position (Verlet)}
$$

$$
\text{forward}-\text{backward}\;\Rightarrow\;\text{odd terms}\;\Rightarrow\;\text{velocity}
$$

## How to start Verlet: getting $\vec r(-\Delta t)$

To get $\vec r(t+\Delta t)$, Verlet needs $\vec r(t-\Delta t)$. At the very first step ($t=0$) we only know $\vec r(0)$ and $\vec v(0)$, so there is no earlier position.

**Fix:** use the backward Taylor expansion from Step 4, truncated after $\Delta t^2$:

$$
\vec r(-\Delta t)=\vec r(0)-\vec v(0)\,\Delta t+\frac{\vec F(0)}{2m}\,\Delta t^2
$$

This is used once. After that, every step reuses the two most recent positions.

## Worked example: spring ($m=k=1$, $F=-x$, $\Delta t=0.1$)

Starting values:

$$
x_0=1,\qquad v_0=0,\qquad F_0=-1
$$

Verlet needs one earlier position. Get it from the backward expansion:

$$
x_{-1}=x_0-v_0\,\Delta t+\frac{F_0}{2m}\,\Delta t^2=1-0-\tfrac12(0.01)=0.995
$$

First step:

$$
x_1=2x_0-x_{-1}+F_0\,\Delta t^2=2(1)-0.995+(-1)(0.01)=0.995\qquad(\text{exact: }\cos0.1=0.99500)
$$

Second step, with $F_1=-x_1=-0.995$:

$$
x_2=2x_1-x_0+F_1\,\Delta t^2=2(0.995)-1+(-0.995)(0.01)=0.98005\qquad(\text{exact: }\cos0.2=0.98007)
$$

That is correct to four decimals, with the same $\Delta t$ that made Euler gain 1 % energy per step.

**Derivation in your notes (from velocity-Verlet):** write VV eq. (1) from $t-\Delta t$ to $t$ and rearrange: $\vec r(t-\Delta t)=\vec r(t)-\vec v(t-\Delta t)\Delta t-\frac{\vec F(t-\Delta t)}{2m}\Delta t^2$. Add this to eq. (1) to get eq. (4), then remove $\vec v(t)-\vec v(t-\Delta t)$ using VV eq. (2). The result is the same boxed equation.

## Why Verlet beats Euler: three reasons

| | Euler | Verlet |
|---|---|---|
| 1. Local error per step | $O(\Delta t^2)$ | $O(\Delta t^4)$ |
| Global error over a fixed time | $O(\Delta t)$ | $O(\Delta t^2)$ |
| 2. Time-reversible | no | yes |
| 3. Phase-space area, $\det J$ | $1-\frac{\Delta t^2}{m}G$ (spring: $1+\Delta t^2$) | exactly $1$ |
| Long-run energy | grows; the orbit spirals out | fluctuates, no drift |
| Force calls per step | 1 | 1 |

Euler's error: it keeps only $x+v\,\Delta t$ and drops the $\frac{F}{2m}\Delta t^2$ term, so its error per step is already $O(\Delta t^2)$. Reasons 2 and 3 are shown below.

## Time reversibility: worked test

**The test.** Take $n$ steps forward from $(x_0,\,v_0)$, then $n$ steps with $-\Delta t$. A reversible integrator lands back on **both** $x_0$ and $v_0$. Recovering only the position is not enough: the full state $(x,\,v)$ must come back.

Setup: $m=k=1$, $F=-x$, $x_0=0$, $v_0=1$, $\Delta t=0.1$.

**Euler.** One step with $-\Delta t$ is:

$$
x\;\to\;x-v\,\Delta t,\qquad v\;\to\;v+x\,\Delta t
$$

| Direction | Steps |
|---|---|
| Forward | $(0,\,1)\to(0.1,\,1)\to(0.2,\,0.99)$ |
| Backward | $(0.2,\,0.99)\to(0.101,\,1.01)\to(0,\,1.0201)$ |

The position returns to $0$ but the velocity is $1.0201\neq1$, so Euler is **not reversible**. The energy went from $0.5$ to $\tfrac12(1.0201)^2=0.5203$. After 3 steps each way the velocity is $1.0303$. With $f=-2x$ (two steps each way) Euler returns to $(0,\,1.0404)$ and the energy goes from $0.500$ to $0.541$.

**Verlet.** To run it backwards, solve the same equation for the older position:

$$
x_{n-1}=2x_n-x_{n+1}+\frac{F_n}{m}\,\Delta t^2
$$

Forward, starting from $x_{-1}=-0.1$:

$$
x_{-1}=-0.1,\quad x_0=0,\quad x_1=0.1,\quad x_2=0.199,\quad x_3=0.29601
$$

Backward, starting from $x_3$ and $x_2$:

$$
x_1=2(0.199)-0.29601+(-0.199)(0.01)=0.1
$$

$$
x_0=2(0.1)-0.199+(-0.1)(0.01)=0
$$

$$
x_{-1}=2(0)-0.1+0=-0.1
$$

The same numbers come back in reverse. The velocity is built from the same positions, so it comes back too:

$$
v_0=\frac{x_1-x_{-1}}{2\Delta t}=\frac{0.1-(-0.1)}{0.2}=1\ \checkmark
$$

**Why:** the Verlet equation does not change when $t+\Delta t$ and $t-\Delta t$ are swapped.

## Area preservation (phase-space area)

**What it means.** Take a small patch of starting points in the $(x,\,v)$ plane. One step moves every point, so the patch moves and changes shape. The exact dynamics keeps its **area** fixed (Liouville's theorem). A good integrator should do the same.

**The tool: the Jacobian.** One step is a map from the old point to the new point:

$$
(x_n,\,v_n)\;\longrightarrow\;(x_{n+1},\,v_{n+1})
$$

$$
J=\begin{pmatrix}
\dfrac{\partial x_{n+1}}{\partial x_n} & \dfrac{\partial x_{n+1}}{\partial v_n}\\[2ex]
\dfrac{\partial v_{n+1}}{\partial x_n} & \dfrac{\partial v_{n+1}}{\partial v_n}
\end{pmatrix}
$$

$$
\text{new area}=\lvert\det J\rvert\times\text{old area}
$$

So the method is area-preserving exactly when $\det J=1$.

**Reference: the exact motion** (spring, $m=k=1$):

$$
x_{n+1}=x_n\cos\Delta t+v_n\sin\Delta t
$$

$$
v_{n+1}=-x_n\sin\Delta t+v_n\cos\Delta t
$$

$$
J=\begin{pmatrix}\cos\Delta t&\sin\Delta t\\-\sin\Delta t&\cos\Delta t\end{pmatrix},\qquad \det J=\cos^2\Delta t+\sin^2\Delta t=1
$$

**Euler (any force):**

$$
x_{n+1}=x_n+v_n\,\Delta t
$$

$$
v_{n+1}=v_n+\frac{F(x_n)}{m}\,\Delta t
$$

$$
J=\begin{pmatrix}1&\Delta t\\[1ex] \dfrac{\Delta t}{m}G(x_n)&1\end{pmatrix}
$$

$$
\det J=1-\frac{\Delta t^2}{m}\,G(x_n)\neq1
$$

For the spring ($G=-1$, $m=1$):

$$
\det J=1+\Delta t^2
$$

With $\Delta t=0.5$ a patch of area $0.160$ becomes $0.200$ in one step. Euler moves $x$ and $v$ **at the same time** using old values, and that is why the area changes.

### Verlet preserves area: proof in four steps

**Step 1: Verlet in normal form.**

$$
x_{n+1}=2x_n-x_{n-1}+\frac{F(x_n)}{m}\,\Delta t^2
$$

It uses only positions: two old positions give the next one.

**Step 2: rewrite it with a position and a velocity.** Phase space needs a position and a velocity. Move $x_n$ to the left:

$$
x_{n+1}-x_n=x_n-x_{n-1}+\frac{F(x_n)}{m}\,\Delta t^2
$$

Divide by $\Delta t$:

$$
\frac{x_{n+1}-x_n}{\Delta t}=\frac{x_n-x_{n-1}}{\Delta t}+\frac{F(x_n)}{m}\,\Delta t
$$

Each fraction is the average velocity over one step, which belongs to the middle of that step:

$$
v_{n+\frac12}=\frac{x_{n+1}-x_n}{\Delta t},\qquad v_{n-\frac12}=\frac{x_n-x_{n-1}}{\Delta t}
$$

So Verlet becomes:

$$
v_{n+\frac12}=v_{n-\frac12}+\frac{F(x_n)}{m}\,\Delta t
$$

$$
x_{n+1}=x_n+v_{n+\frac12}\,\Delta t
$$

Put the first equation into the second, so the new values use only the old ones:

$$
x_{n+1}=x_n+v_{n-\frac12}\,\Delta t+\frac{F(x_n)}{m}\,\Delta t^2
$$

$$
v_{n+\frac12}=v_{n-\frac12}+\frac{F(x_n)}{m}\,\Delta t
$$

Now Verlet is a map between phase-space points:

$$
\big(x_n,\;v_{n-\frac12}\big)\;\longrightarrow\;\big(x_{n+1},\;v_{n+\frac12}\big)
$$

This is the same algorithm with the same trajectory, written with velocities (the leap-frog form, below).

**Step 3: the Jacobian.** Use one shorthand:

$$
c=\frac{\Delta t^2}{m}\,G(x_n)
$$

The four derivatives:

$$
\frac{\partial x_{n+1}}{\partial x_n}=1+c,\qquad \frac{\partial x_{n+1}}{\partial v_{n-\frac12}}=\Delta t
$$

$$
\frac{\partial v_{n+\frac12}}{\partial x_n}=\frac{\Delta t}{m}G(x_n)=\frac{c}{\Delta t},\qquad \frac{\partial v_{n+\frac12}}{\partial v_{n-\frac12}}=1
$$

$$
J=\begin{pmatrix}
1+c & \Delta t\\[1ex]
\dfrac{c}{\Delta t} & 1
\end{pmatrix}
$$

**Step 4: the determinant.**

$$
\det J=(1+c)(1)-\Delta t\cdot\frac{c}{\Delta t}
$$

$$
\det J=1+c-c
$$

$$
\boxed{\;\det J=1\;}
$$

Verlet preserves phase-space area for **any** force $F(x)$ and **any** $\Delta t$.

**Spring check** ($F=-x$, $m=1$): $G=-1$, so $c=-\Delta t^2$:

$$
J=\begin{pmatrix}1-\Delta t^2&\Delta t\\-\Delta t&1\end{pmatrix},\qquad \det J=(1-\Delta t^2)+\Delta t^2=1
$$

**Shorter route using positions only.** Take the state as two positions:

$$
\big(x_n,\;x_{n-1}\big)\;\longrightarrow\;\big(x_{n+1},\;x_n\big)
$$

$$
J=\begin{pmatrix}
2+c & -1\\
1 & 0
\end{pmatrix}
$$

$$
\det J=(2+c)(0)-(-1)(1)=1
$$

The $(x,\,v)$ version is the one that is clearly about phase space.

## Properties
- Needs positions at the **current and previous** steps. Start with $\vec r(-\Delta t)=\vec r(0)-\vec v(0)\Delta t+\frac{\vec F(0)}{2m}\Delta t^2$.
- **Time-reversible:** swapping $t+\Delta t\leftrightarrow t-\Delta t$ leaves the equation unchanged.
- Generates the **same trajectory** as velocity-Verlet.
- **Area-preserving:** $\det J=1$ (proof above).
- Drawbacks: $\vec v(t)$ (and hence $K$ and $T$) is known only after $\vec r(t+\Delta t)$ is computed, so $\vec v(t+\Delta t)$ would need $\vec r(t+2\Delta t)$. Adding a small $\Delta t^2$ term to a difference of large numbers causes round-off. Velocity Verlet (note 13) fixes both.

## Leap-frog (from Verlet)
Define half-step velocities:

$$
\vec v(t-\tfrac{\Delta t}{2})=\frac{\vec r(t)-\vec r(t-\Delta t)}{\Delta t}\quad\Longleftrightarrow\quad\vec r(t-\Delta t)=\vec r(t)-\vec v(t-\tfrac{\Delta t}2)\,\Delta t
$$

Substitute into Verlet:

$$
\vec r(t+\Delta t)=\vec r(t)+\vec v(t-\tfrac{\Delta t}2)\,\Delta t+\frac{\vec F(t)}{m}\,\Delta t^2
$$

$$
\boxed{\vec v(t+\tfrac{\Delta t}{2})=\vec v(t-\tfrac{\Delta t}{2})+\frac{\vec F(t)}{m}\,\Delta t,\qquad \vec r(t+\Delta t)=\vec r(t)+\vec v(t+\tfrac{\Delta t}{2})\,\Delta t}
$$

```
 v:      t-Δt/2 ───────► t+Δt/2 ───────► t+3Δt/2
 r:  t ───────► t+Δt ───────► t+2Δt        (they "leap" over each other)
```

If needed: $\vec v(t)\approx\tfrac12\big[\vec v(t-\tfrac{\Delta t}2)+\vec v(t+\tfrac{\Delta t}2)\big]$.

## Basic MD algorithm (Lec 11)
1. Specify conditions ($\rho$, $T$, ...). 2. Initial positions. 3. Initial velocities. 4. **Compute forces** (most expensive). 5. Update positions (integrator). 6. Repeat steps 4–5. 7. Save configurations for post-processing.

## Exam points
- Why Euler fails (energy grows by a factor $1+\Delta t^2$ per step for a spring); the four properties of a good integrator.
- Derive Verlet from the general Taylor series: forward + backward keeps only even terms; local error $O(\Delta t^4)$.
- Derive the velocity by subtracting: only odd terms survive; error $O(\Delta t^2)$.
- Starting value $\vec r(-\Delta t)$ from the backward Taylor series; derive leap-frog from Verlet.
- Three reasons Verlet beats Euler: smaller error, time reversibility, area preservation.
- Reversibility test: forward then backward must recover **both** $x$ and $v$ (Euler: $(0,1)\to(0,\,1.0201)$; Verlet: exact).
- Area: define $J$; Euler $\det J=1-\frac{\Delta t^2}{m}G$; Verlet normal form → half-step velocities → $J$ → $\det J=1$.
