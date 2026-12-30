# 14 · Mean-Squared Displacement and the Einstein Relation

*Sources: IMS lec 12 handwritten ("Diffusion") and MolSim12 notes Parts I–IV.*

## What problem are we solving?
How do we get the **self-diffusion coefficient** $D$ from a trajectory? We follow how far atoms wander on average.

## Diffusion equation (continuum picture)
- Conservation: $\dfrac{\partial c}{\partial t}=-\nabla\cdot\vec j$
- Fick's law: $\vec j=-D\nabla c$
$$\Rightarrow\ \boxed{\frac{\partial c}{\partial t}=D\nabla^2c}$$
Start from a point, $c(\vec r,0)=\delta(\vec r)$. The solution is a spreading Gaussian:
$$c(\vec r,t)=\frac{1}{(4\pi Dt)^{3/2}}\,e^{-r^2/4Dt}$$
In MD, $c$ is the probability density for the displacement of a tagged atom.

## Definition of the MSD
$$\text{MSD}(t)=\langle|\vec r(t)-\vec r(0)|^2\rangle=\int r^2\,c(\vec r,t)\,d\vec r$$
We square because $\langle\Delta\vec r\rangle=0$ (there is no preferred direction).

## Derivation of $d\langle r^2\rangle/dt=6D$ (lecture's integration by parts)
$$\frac{d}{dt}\langle r^2\rangle=\int r^2\frac{\partial c}{\partial t}d\vec r=D\int r^2\nabla^2c\,d\vec r$$
Use $\nabla\cdot(r^2\nabla c)=r^2\nabla^2c+\nabla r^2\cdot\nabla c$ and the divergence theorem:
$$=D\underbrace{\oint r^2\nabla c\cdot d\vec S}_{0\ (\nabla c=0\text{ far away})}-D\int\nabla r^2\cdot\nabla c\,d\vec r,\qquad \nabla r^2=2\vec r$$
$$=-2D\int\vec r\cdot\nabla c\,d\vec r=-2D\underbrace{\oint c\,\vec r\cdot d\vec S}_{0\ (c=0\text{ far away})}+2D\int c\,\underbrace{\nabla\cdot\vec r}_{=3}\,d\vec r=6D\underbrace{\int c\,d\vec r}_{=1}$$
$$\boxed{\frac{d}{dt}\langle r^2(t)\rangle=6D}\qquad\Rightarrow\qquad\langle r^2\rangle=6Dt\ \ (2dDt\text{ in }d\text{ dimensions})$$
Quick check from the Gaussian: each Cartesian direction has variance $2Dt$, so $3\times2Dt=6Dt$ ✓

## Einstein relation
$$\boxed{D=\lim_{t\to\infty}\frac{1}{6t}\big\langle|\vec r_i(t)-\vec r_i(0)|^2\big\rangle}\qquad(\text{slope of MSD vs }t\text{, divided by 6})$$

## Reading the MSD curve
```
 MSD                                  /  slope = 6D  (diffusive, MSD ∝ t)
  |                                /
  |                             /
  |                      ___ /          crystal: rises, then PLATEAU (= 2⟨u²⟩)
  |                 __ /‾‾‾‾‾‾‾‾‾‾‾‾‾‾
  |             /                       supercooled: plateau (cage), then escape
  |  ballistic ‾  (MSD ∝ t²)
  +----------------------------------- t
```
- **Ballistic** (short $t$, before collisions): $\Delta\vec r\approx\vec v\,t$, so $\boxed{\text{MSD}=\langle v^2\rangle t^2=\dfrac{3kT}{m}t^2}$
- **Diffusive** (long $t$): a random walk. $\vec R=\sum_k\vec\ell_k$, and the cross terms average to zero, so $\langle R^2\rangle=n\ell^2\propto t$
- **Log–log slope** $\alpha$: 2 (ballistic), 1 (diffusive), $<1$ (caged / sub-diffusive)
- **Crystal:** the MSD stays bounded (plateau $=2\langle u^2\rangle$, where $u$ is the vibration amplitude), so $D=0$

## Computing it in MD
1. Use **unwrapped** coordinates. Never use PBC-wrapped positions: a jump across the box would add $L^2$.
2. Average over all atoms and **many time origins**.
3. Remove centre-of-mass drift if present.
4. Fit only the **linear** (diffusive) region, after the ballistic regime and before the noisy tail.
5. Finite-size effects: $D$ depends weakly on box size (hydrodynamic correction $\propto1/L$).

## Exam points
- Diffusion equation and its Gaussian solution.
- The integration-by-parts derivation of $d\langle r^2\rangle/dt=6D$.
- Einstein relation; ballistic vs diffusive regimes (derive both); unwrapping.
