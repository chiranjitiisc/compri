# Symbols and Terms used in the IMS Short Notes

Read the first two sections before anything else. They clear up the most common confusions.

---
## 1. Probability vs probability density
| | **Probability** $p$ or $P$ | **Probability density** $f$ (pdf) |
|---|---|---|
| Used for | **discrete** states you can count: state A, state B, energy level $j$ | **continuous** variables: a position $x$, all positions $\vec r^N$, a volume $V$ |
| Meaning | chance of being in that state | chance **per unit** of the variable: probability of a value in $[x,x+dx]$ is $f(x)\,dx$ |
| Units | none (pure number) | 1/(units of $x$) |
| Range | $0\le p\le1$ | $f\ge0$, **can be larger than 1** |
| Normalisation | $\sum_ip_i=1$ | $\int f(x)\,dx=1$ |

**Example:** $x$ uniform on $(0,\,0.5)$ gives $f(x)=2$ (larger than 1, which is fine). The probability that $x$ lies in $[0.1,0.2]$ is $f\times\Delta x=2\times0.1=0.2$.

**Why MC does not care which one you use:** detailed balance only needs the **ratio** $f(n)/f(o)$. The small element $dx$ (or $d\vec r^N$) is the same for the old and new states, so it cancels. In the notes:
- note 07 uses $p(o)$, the probability of state $o$ (discrete)
- notes 05, 06, 08 and 09 use $f(o)$ or $f(x)$, the probability density

They play the same role.

Classical NVT example: $f(\vec r^N)=e^{-\beta U}/Z$ is a pdf in $3N$ dimensions. The probability of a tiny region is $f\,d\vec r^N$.

---
## 2. Symbols with more than one meaning ⚠
| Symbol | Meanings (and where) |
|---|---|
| $\rho$ | **number density** $N/V$ (notes 01–04, 10, 11, 15) · Gaussian charge density $\rho_G$ (16) · *older notation for the stationary probability in Markov chains, now $p$ (07)* |
| $f$ | **probability density** $f(x)$, $f(o)$, $f(n)$ (05, 06, 08, 09) · **pair force** $f_{ij}$, force on an atom $\vec f_i$ (01, 10, 12–15) · **volume-counting function** $f(V)=V$ in the NPT partition function (09) · **fugacity** $f$ (09, GCMC) |
| $\alpha$ | **proposal probability** $\alpha(o\to n)$ (07–09) · **Ewald splitting parameter** (16) |
| $P$ | **pressure** · probability $P(x_i)$ of a discrete value (05) |
| $Q$ | **canonical partition function** · **thermostat "mass"** in Nosé–Hoover (14) |
| $\mu$ | **chemical potential** · **mean** of a distribution (05) · **Berendsen barostat scaling factor** (15) |
| $\sigma$ | **LJ size parameter** · **standard deviation** (05, 06) |
| $u$ | **pair potential** $u(r)$ · **uniform random number** $u\in(0,1)$ (05–09) |
| $w$ | **importance-sampling pdf** $w(x)$ (06) · **virial function** $w(r)=\frac r3\frac{du}{dr}$ (10) · **potential of mean force** $w(r)$ (11) |
| $z$ | **coordinate** $z$ · **activity** $z=e^{\beta\mu}/\Lambda^3$ (09, GCMC) |
| $\pi$ | 3.14159… · **transition probability** $\pi(o\to n)$ (07) |
| $\Delta$ | **NPT partition function** · "change in", e.g. $\Delta U=U_n-U_o$ |
| $r$ | **distance** · **acceptance ratio** $r=f(n)/f(o)$ in the Metropolis derivation (08) |
| $H$ | **Hamiltonian** $K+U$ (13, 14) · **enthalpy** $U+K+PV$ (09, 15) |
| $k$ | **Boltzmann constant** $k=k_B$ · **wave vector** $\vec k$ (16) · **histogram bin index** (11) · **spring constant** (13) |
| $n$ | **new state** (07–09) · **image vector** $\vec n$ (02, 16) |
| $r_{\min}$ | **LJ minimum** $2^{1/6}\sigma$ (01) · **first minimum of $g(r)$** (11) |
| $L$ | **box length** · the constant $L=3N$ in the Nosé Lagrangian (14) |

---
## 3. Box, positions and PBC (notes 02, 03)
| Symbol / term | Meaning |
|---|---|
| $L$, $V=L^3$ | box side length and volume |
| $\vec r_i=(x_i,y_i,z_i)$ | position of atom $i$ |
| $\vec r_{ij}=\vec r_i-\vec r_j$, $r_{ij}$ | separation vector and distance between $i$ and $j$ |
| $\vec s=\vec r/L$ | scaled (fractional) coordinates, each in $[-\tfrac12,\tfrac12)$ |
| ANINT$(x)$ | nearest integer: ANINT(2.3) = 2, ANINT(−0.83) = −1 |
| PBC | periodic boundary conditions: the box is copied in all directions |
| MIC | minimum image convention: use only the nearest image of each atom |
| $r_c$ | cutoff distance; must satisfy $r_c\le L/2$ |
| $r_v$ | neighbour-list (Verlet list) radius, $r_v>r_c$ |

## 4. Potentials and forces (notes 01, 04)
| Symbol | Meaning |
|---|---|
| $u(r)$ | pair potential between two atoms at distance $r$ |
| $U$, $U^{SR}$, $U^{LR}$ | total potential energy; part inside $r_c$; part beyond $r_c$ |
| $U_{lrc}$, $P_{lrc}$ | long-range (tail) corrections to energy and pressure |
| $\varepsilon$, $\sigma$ | LJ well depth and size ($u(\sigma)=0$, $u_{\min}=-\varepsilon$) |
| $f_{ij}=-du/dr$ | magnitude of the pair force (positive means repulsive) |
| $\vec f_i$, $\hat r_{ij}$ | total force on atom $i$; unit vector $\vec r_{ij}/r_{ij}$ |
| $k_b,\ k_\theta,\ V_n$ | bond, angle and torsion force constants |
| $q_i$ | charge of atom $i$ |
| $^*$ (e.g. $T^*$, $\rho^*$) | reduced (LJ) units: $T^*=kT/\varepsilon$, $\rho^*=\rho\sigma^3$, $P^*=P\sigma^3/\varepsilon$ |

## 5. Statistical thermodynamics
| Symbol | Meaning |
|---|---|
| $k$ or $k_B$ | Boltzmann constant |
| $T$, $\beta=1/kT$ | temperature; inverse temperature |
| $N$, $V$, $E$, $P$, $\mu$ | number of atoms, volume, energy, pressure, chemical potential |
| $\mu^{ex}$ | excess (non-ideal) chemical potential: $\beta\mu=\ln\rho\Lambda^3+\beta\mu^{ex}$ |
| $\Lambda=h/\sqrt{2\pi mkT}$ | thermal de Broglie wavelength (from integrating out the momenta) |
| $Q$, $\Delta$, $\Xi$ | partition functions: NVT, NPT, μVT |
| $Z=\int e^{-\beta U}d\vec r^N$ | configurational integral |
| $A$, $G$ | Helmholtz and Gibbs free energies |
| $K$ | kinetic energy |
| $\kappa_T$ | isothermal compressibility $-\frac1V(\partial V/\partial P)_T$ |
| $z$, $f$ | activity $e^{\beta\mu}/\Lambda^3$; fugacity (both satisfy $z=\beta f$) |
| microstate | one complete specification: all positions (and momenta) |
| macrostate | a few thermodynamic variables, e.g. $(N,V,T)$ |

## 6. Probability and Monte Carlo (notes 05–09)
| Symbol / term | Meaning |
|---|---|
| $P(x_i)$ | probability of a discrete value $x_i$ |
| $f(x)$ | probability density (pdf) of $x$ |
| $F(x)=\int^xf\,dx'$ | cumulative distribution (CDF); $F$(top of range) = 1 |
| $\langle g\rangle$ | average of $g$ |
| $\sigma^2=\langle x^2\rangle-\langle x\rangle^2$ | variance |
| $M$ | number of samples / MC moves |
| $u$ | uniform random number in (0,1) from a PRNG (pseudo-random number generator) |
| $w(x)$ | sampling pdf in importance sampling |
| simple sampling | random points uniform over the whole range |
| importance sampling | random points drawn more often where the integrand is large |
| $o$, $n$ | **old** (current) state and **new** (trial) state |
| $p(o)$ / $f(o)$ | probability (discrete) / density (continuous) of state $o$ in the target distribution |
| $\pi(o\to n)$ | transition probability: chance of being in $n$ at the next step if in $o$ now |
| $\alpha(o\to n)$ | proposal probability: chance of **suggesting** the move $o\to n$ |
| acc$(o\to n)$ | acceptance probability: chance of **accepting** the suggested move |
| $\pi=\alpha\times$acc | how the three are related (for $n\ne o$) |
| $r$ | ratio $\dfrac{f(n)\alpha(n\to o)}{f(o)\alpha(o\to n)}$; Metropolis uses acc $=\min\{1,r\}$ |
| $\Delta r_{\max}$ ($\Delta r_m$) | largest trial displacement in one coordinate |
| $\Delta V_{\max}$, $\Delta\ln V_{\max}$, $\Delta L_{\max}$ | largest trial change of $V$, $\ln V$ or $L$ (NPT) |
| acceptance ratio | fraction of proposed moves accepted (target about 50 %) |
| cycle | $N$ moves (NVT) or $N+1$ moves (NPT): on average one move per atom |
| Markov chain | random sequence where the next state depends only on the current one |
| stationary distribution | the distribution $p$ that stops changing: $p=p\,\pi$ |
| global balance | $p(n)=\sum_op(o)\pi(o\to n)$ (what is required) |
| detailed balance | $p(o)\pi(o\to n)=p(n)\pi(n\to o)$ for every pair (stronger, sufficient) |
| ergodic | every state can be reached, so the chain forgets its start |
| equilibration / production | early steps thrown away / steps used for averages |
| insertion, deletion | GCMC moves that add or remove one atom |

## 7. Molecular dynamics (notes 12–15)
| Symbol | Meaning |
|---|---|
| $\vec v_i$, $\vec p_i=m\vec v_i$ | velocity and momentum of atom $i$ |
| $\Delta t$ | time step |
| $T_{\text{inst}}=2K/(N_fk)$ | instantaneous temperature; $N_f$ = number of degrees of freedom ($3N$ or $3N-3$) |
| $\lambda$ | velocity-rescaling factor |
| $\tau_T$, $\tau_P$ | thermostat / barostat relaxation times |
| $\nu$ | Andersen collision frequency |
| $s$, $Q$, $\xi=\ln s$, $v_\xi$ | Nosé–Hoover bath variable, its "mass", and the friction variable |
| $\gamma$, $\vec R(t)$ | Langevin friction and random force |
| $\mathcal P$ | instantaneous pressure (virial) |
| $\mu$ (barostat), $W$ | Berendsen box-scaling factor; Andersen piston mass |
| $iL$ | Liouville operator (generates time evolution) |

## 8. Radial distribution function (note 11)
| Symbol | Meaning |
|---|---|
| $g(r)$ | local density at distance $r$ divided by the bulk density |
| $\rho\,g(r)$ | local number density around an atom |
| $h[k]$, $\Delta r$ | histogram count in bin $k$; bin width |
| $V_{\text{shell}}$ | volume of a spherical shell, $\frac{4\pi}{3}[(r+\Delta r)^3-r^3]$ |
| $n_c$ | coordination number (neighbours in the first shell) |

## 9. Ewald summation (note 16)
| Symbol | Meaning |
|---|---|
| $\phi(\vec r)$ | electrostatic potential |
| $\rho_G$, $\alpha$ | Gaussian screening charge and its width parameter |
| erf, erfc $=1-$erf | error function and complementary error function |
| $\vec k=\frac{2\pi}{L}(l_x,l_y,l_z)$ | reciprocal-space (wave) vector |
| $S(\vec k)=\sum_jq_je^{i\vec k\cdot\vec r_j}$ | structure factor of the charges |
| $R$, $K$, $p$ | real-space cutoff, reciprocal cutoff, accuracy ($e^{-p}$) |
| PME | particle-mesh Ewald (FFT on a grid, $N\log N$) |
