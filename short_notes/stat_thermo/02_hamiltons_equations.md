# 02 · Hamilton's Equations, Phase Space and Liouville

*Sources: Stat_Thermo lec_01 (Topic 1 §5–§9); IMS lec 13.*

## Derivation of Hamilton's equations
Start from $H(q,p,t)=\sum_ip_i\dot q_i-\mathcal L(q,\dot q,t)$ and take the differential:
$$dH=\sum_i\Big[\dot q_i\,dp_i+p_i\,d\dot q_i-\frac{\partial\mathcal L}{\partial q_i}dq_i-\frac{\partial\mathcal L}{\partial\dot q_i}d\dot q_i\Big]-\frac{\partial\mathcal L}{\partial t}dt$$
- $\partial\mathcal L/\partial\dot q_i=p_i$, so the $d\dot q_i$ terms cancel
- Euler–Lagrange: $\partial\mathcal L/\partial q_i=\frac{d}{dt}p_i=\dot p_i$

$$dH=\sum_i\big[\dot q_i\,dp_i-\dot p_i\,dq_i\big]-\frac{\partial\mathcal L}{\partial t}dt$$
Compare with $dH=\sum_i\Big[\dfrac{\partial H}{\partial q_i}dq_i+\dfrac{\partial H}{\partial p_i}dp_i\Big]+\dfrac{\partial H}{\partial t}dt$:
$$\boxed{\dot q_i=\frac{\partial H}{\partial p_i},\qquad \dot p_i=-\frac{\partial H}{\partial q_i}}\qquad\left(\text{and }\frac{\partial H}{\partial t}=-\frac{\partial\mathcal L}{\partial t}\right)$$
Lagrange gives $s$ **second-order** equations; Hamilton gives $2s$ **first-order** equations. The physics is the same.

## Examples
- **$N$ atoms:** $\dot{\vec r}_i=\vec p_i/m_i$ and $\dot{\vec p}_i=-\nabla_iU=\vec f_i$. This is exactly the loop MD integrates (velocity-Verlet: positions move with the momenta, momenta change with the forces).
- **Spring:** $H=\frac{p^2}{2m}+\frac12kx^2$ gives $\dot x=p/m$ and $\dot p=-kx$, so $\ddot x=-\frac kmx$.
- **Pendulum:** $\dot\theta=\frac{p_\theta}{m\ell^2}$ and $\dot p_\theta=-mg\ell\sin\theta$. Differentiating the first and substituting the second gives $\ddot\theta=-\frac g\ell\sin\theta$ ✓

## Phase space
- The state is $(q_1..q_s,p_1..p_s)$, a single **point** in a $2s$-dimensional phase space ($6N$ for $N$ atoms).
- Over time the point traces a **trajectory**. Trajectories never cross, because the state at one instant fixes the future uniquely.
- **Spring:** a constant $H=E$ gives the ellipse $\frac{p^2}{2mE}+\frac{x^2}{2E/k}=1$, with area $2\pi E\sqrt{m/k}$.

```
   p
   |   . - ~ - .
   | '           '      one trajectory = one energy
 --+------•------+-- x  (bigger E → bigger ellipse,
   | .           .       extents ∝ √E)
   |   ' - ~ - '
```

## Liouville's theorem
Follow a **cloud of copies** of the system (an ensemble), each one moving by Hamilton's equations. The phase-space volume the cloud occupies **never changes**: the flow is incompressible.

**Derivation** (one degree of freedom): a small patch $\Delta q\,\Delta p$ grows at the relative rate
$$\frac{1}{\Delta q\Delta p}\frac{d(\Delta q\Delta p)}{dt}=\frac{\partial\dot q}{\partial q}+\frac{\partial\dot p}{\partial p}=\frac{\partial^2H}{\partial q\,\partial p}-\frac{\partial^2H}{\partial p\,\partial q}=\boxed{0}$$
The **minus sign** in $\dot p=-\partial H/\partial q$ is what makes this cancel. It holds even if $H$ depends on time.
- **Friction** breaks it: with $\dot p=-kx-\gamma p$, the area shrinks as $\text{Area}(0)\,e^{-\gamma t}$, and no Hamiltonian exists.
- **Liouville equation:** $\dfrac{\partial\rho}{\partial t}=-\sum_i\Big(\dfrac{\partial\rho}{\partial q_i}\dfrac{\partial H}{\partial p_i}-\dfrac{\partial\rho}{\partial p_i}\dfrac{\partial H}{\partial q_i}\Big)=-\{\rho,H\}$

**Why statistical mechanics needs it:** any density that depends only on $H$, $\rho=\rho(H)$, gives $\{\rho,H\}=\rho'(H)\{H,H\}=0$, so it is **stationary** (an equilibrium). Hence:
- $\rho\propto e^{-\beta H}$ (canonical) is a valid equilibrium distribution
- a uniform density on the surface $H=E$ (microcanonical) stays uniform, which is consistent with equal *a priori* probabilities

## Phase-space volume and Planck's constant
- The measure $dq\,dp$ is the same in any coordinates (Jacobian = 1). Example in the plane: $dx\,dy\,dp_x\,dp_y=(r\,dr\,d\phi)\big(\frac{dp_r\,dp_\phi}{r}\big)=dr\,d\phi\,dp_r\,dp_\phi$. This works with **momenta**; with velocities it would not.
- Each quantum state occupies about $h$ per $(q,p)$ pair. So
$$\text{number of states}=\frac{\text{phase-space volume}}{h^{s}}\quad\Rightarrow\quad Q=\frac{1}{N!\,h^{3N}}\int e^{-\beta H}\,d\vec p^Nd\vec q^N$$

## Exam points
- Derive Hamilton's equations from $dH$. Apply them to $N$ atoms, a spring and a pendulum.
- What a phase-space point and a trajectory are.
- Liouville: the derivation and the consequence that $\rho(H)$ is stationary.
