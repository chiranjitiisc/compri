# 13 · Velocity Autocorrelation Function (VACF)

*Sources: IMS lec 12 handwritten (Green–Kubo) and MolSim12 notes Part V.*

## Definition
$$\boxed{C_v(t)=\langle\vec v_i(t)\cdot\vec v_i(0)\rangle}\qquad(\text{averaged over atoms }i\text{ and time origins})$$
It asks: **if an atom moves one way now, how much is it still moving that way a time $t$ later?**

| $C_v(t)$ | Meaning |
|---|---|
| $>0$ | still moving the same way |
| $0$ | direction forgotten |
| $<0$ | bounced back |

**Start value** (equipartition): $C_v(0)=\langle v^2\rangle=\dfrac{3kT}{m}$.
Normalised: $c_v(t)=C_v(t)/C_v(0)$.

**Short times:** using the ACF expansion with $\dot{\vec v}=\vec F/m$,
$$c_v(t)\approx1-\frac{\Omega_0^2t^2}{2},\qquad \Omega_0^2=\frac{\langle F^2\rangle}{3mkT}\ \ (\text{Einstein frequency})$$

## Shape in different phases
```
 c_v(t)
 1 |\·.._                      gas    : slow, smooth decay (long free flights)
   | \    ''·..___             liquid : fast drop, NEGATIVE dip (backscattering
   |  \               ‾‾--__            off the neighbour "cage"), then → 0
 0 |---\------_------------    crystal: deep negative minimum + oscillations
   |    \_.-‾  ‾-._.-          (atom rattles about its lattice site)
   +--------------------------- t
```
Numbers from the notes (LJ): liquid minimum about $-0.13$; crystal minimum about $-0.51$.

## Link to diffusion
$$\boxed{D=\frac13\int_0^\infty\langle\vec v(t)\cdot\vec v(0)\rangle\,dt}=\frac13\Big[\int\langle v_xv_x\rangle+\int\langle v_yv_y\rangle+\int\langle v_zv_z\rangle\Big]$$
(Derived in note 15.) Define the **velocity memory time** $\tau_v=\frac{1}{C_v(0)}\int_0^\infty C_v\,dt$. Then
$$D=\frac{C_v(0)}{3}\tau_v=\frac{kT}{m}\,\tau_v\qquad(\text{size of the velocity}\times\text{how long it is remembered})$$
- Liquid: the negative lobe **reduces** $D$ (by about 40 % in the notes' LJ example).
- Crystal: the positive and negative lobes cancel, so $\int C_v=0$ and $D=0$.

## Exponential model (Langevin / dilute gas)
Langevin equation: $m\dot{\vec v}=-m\gamma\vec v+\vec R(t)$, where the random force is uncorrelated with the past velocity, $\langle\vec R(t)\cdot\vec v(0)\rangle=0$ for $t>0$. Take the dot product with $\vec v(0)$ and average:
$$\frac{dC_v}{dt}=-\gamma C_v\ \Rightarrow\ C_v(t)=\frac{3kT}{m}e^{-\gamma t}\ \Rightarrow\ D=\frac13\cdot\frac{3kT}{m}\cdot\frac1\gamma=\boxed{\frac{kT}{m\gamma}}$$
(This is the Einstein relation for Brownian motion. With Stokes friction $m\gamma=6\pi\eta a$ it gives Stokes–Einstein.)

## Other uses
The Fourier transform of the VACF gives the **vibrational density of states** (the phonon spectrum of solids).

## Practical points
- Velocities need no unwrapping (unlike the MSD).
- Average over all atoms and many origins. Integrate until the running integral reaches a plateau.
- Long-time tail $\sim t^{-3/2}$ (hydrodynamics): the integral converges slowly, so watch for noise.

## Exam points
- Definition; $C_v(0)=3kT/m$; shapes for gas, liquid and crystal and what they mean.
- $D=\frac13\int C_v$ and $D=(kT/m)\tau_v$; the exponential/Langevin example.
