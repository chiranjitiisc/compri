# 01 · Lagrangian and Hamiltonian Forms

*Sources: Stat_Thermo lec_01 (Topic 1, classical mechanics); IMS lec 13 handwritten ("Formulations of classical mechanics").*

## What problem are we solving?
Statistical thermodynamics counts **microstates**, and a classical microstate is a set of positions **and momenta**. Newton's $\vec F=m\vec a$ works in Cartesian coordinates and needs the constraint forces (tension, bond forces). The Lagrangian and Hamiltonian forms:
- work in **any** convenient coordinates (angles, bond lengths)
- never need constraint forces
- produce the momenta $p$ and the Hamiltonian $H(q,p)$ that appear in $e^{-\beta H}$ and in $\int dq\,dp$

## Generalized coordinates and degrees of freedom
$q_1,\dots,q_s$ are any independent coordinates that fix the configuration.
$$s=\text{(number of Cartesian coordinates)}-\text{(number of constraints)}$$
| System | $s$ |
|---|---|
| pendulum (bob on a rod) | $3-2=1$ ($\theta$) |
| rigid N₂ | $6-1=5$ ($X,Y,Z,\theta,\phi$) |
| rigid water | $9-3=6$ (2 bonds + 1 angle fixed) |
| $N$ atoms | $3N$ |

## The Lagrangian
$$\boxed{\mathcal L(q,\dot q)=K-U}\qquad(\text{minus, not plus})$$
**Euler–Lagrange equation** (one per coordinate):
$$\boxed{\frac{d}{dt}\left(\frac{\partial\mathcal L}{\partial\dot q_i}\right)-\frac{\partial\mathcal L}{\partial q_i}=0}$$
Inside $\mathcal L$, $q$ and $\dot q$ are treated as **independent** variables.

**Check: it reproduces Newton** (IMS lec 13). $\mathcal L=\sum_i\tfrac12m_i|\dot{\vec r}_i|^2-U(\vec r^N)$:
- $\partial\mathcal L/\partial\dot x_i=m_i\dot x_i$ (momentum), so $\frac{d}{dt}(\cdot)=m_i\ddot x_i$
- $\partial\mathcal L/\partial x_i=-\partial U/\partial x_i=f_{x,i}$ (force)
- Result: $m_i\ddot x_i=f_{x,i}$ ✓

**Pendulum** ($q=\theta$, length $\ell$): $K=\tfrac12m\ell^2\dot\theta^2$, $U=-mg\ell\cos\theta$
$$\frac{d}{dt}(m\ell^2\dot\theta)+mg\ell\sin\theta=0\ \Rightarrow\ \boxed{\ddot\theta=-\frac g\ell\sin\theta}$$
The tension never appears.

## Generalized (conjugate) momentum
$$\boxed{p_i=\frac{\partial\mathcal L}{\partial\dot q_i}}$$
| $q$ | $p$ | meaning |
|---|---|---|
| $x$ | $m\dot x$ | linear momentum |
| pendulum $\theta$ | $m\ell^2\dot\theta$ | angular momentum |
| polar $r$, $\phi$ | $m\dot r$, $\ mr^2\dot\phi$ | radial, angular |

$p$ is not always mass × velocity: its units follow the units of $q$.

## The Hamiltonian (Legendre transform)
$$\boxed{H(q,p)=\sum_ip_i\dot q_i-\mathcal L}\qquad\text{then write every }\dot q\text{ in terms of }p$$

**Why $H=K+U$** (when $K$ is quadratic in the $\dot q$ and $U$ does not depend on $\dot q$): for a quadratic function, Euler's theorem gives $\sum_i\dot q_i\,\partial K/\partial\dot q_i=2K$. So
$$H=\sum_i\dot q_i\frac{\partial K}{\partial\dot q_i}-(K-U)=2K-K+U=\boxed{K+U}$$

**Examples**
- Ball: $p=m\dot x$, so $H=\frac{p^2}{m}-\Big[\frac{p^2}{2m}-mgx\Big]=\frac{p^2}{2m}+mgx$
- Pendulum: $H=\dfrac{p_\theta^2}{2m\ell^2}-mg\ell\cos\theta$
- $N$ atoms (the $H$ inside every partition function):
$$\boxed{H(\vec p^N,\vec r^N)=\sum_{i=1}^N\frac{|\vec p_i|^2}{2m_i}+U(\vec r_1,\dots,\vec r_N)}$$

> ⚠ IMS lec 13 notes write $H=\tfrac12\sum\frac{p_i^2}{2m_i}+U$. There is an extra ½: the correct form is $\sum p_i^2/2m_i$.

## Recipe for any problem
1. Choose the $q$'s. 2. Write $K(\dot q)$ and $U(q)$. 3. $\mathcal L=K-U$.
4. $p_i=\partial\mathcal L/\partial\dot q_i$, inverted to give $\dot q_i(p)$. 5. $H=\sum p\dot q-\mathcal L$ in $(q,p)$; check that it equals $K+U$.
6. Hamilton's equations (next note). 7. Look for conserved quantities (note 03).

## Exam points
- Definitions of $\mathcal L$, $p$ and $H$; the Euler–Lagrange equation; show that it gives Newton.
- Legendre transform and the proof that $H=K+U$.
- Count degrees of freedom; pendulum example.
