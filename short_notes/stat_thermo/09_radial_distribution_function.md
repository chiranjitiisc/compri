# 09 · Radial Distribution Function $g(r)$

*Source: Stat_Thermo lec_03 (Topic 3 §1–§7). The simulation algorithm is in IMS note 11.*

## What problem are we solving?
A liquid has no lattice, so how do we describe its structure? We ask: **sitting on one atom, how does the density of other atoms vary with distance $r$?** If we know $g(r)$, we can get $E$ and $P$ for any pair potential (note 11), and compare with X-ray/neutron scattering.

## Working (counting) definition
$$\boxed{g(r)=\frac{\langle n(r)\rangle}{\rho\,4\pi r^2\Delta r}=\frac{\text{average number of atoms in the shell }r\to r+\Delta r}{\text{number expected for an ideal gas at the same }\rho}}$$
So the **local density** at distance $r$ is $\rho\,g(r)$, and $dn=\rho\,g(r)\,4\pi r^2dr$.

```
 g(r)
  |      /\            g = 0      : r < σ  (no overlap)
  |     /  \    _      first peak : nearest-neighbour shell
 1|----/----\__/ \__── g → 1     : r → ∞ (no correlation)
  |___/
  0    σ               r
```
- Gas: a single peak (≈ $e^{-\beta u}$). Liquid: decaying oscillations. Crystal: sharp, separate peaks.
- Raising $T$ lowers and broadens the peaks. Raising $\rho$ raises them and adds shells.

## Derivation from the canonical ensemble
**1. Probability of a full configuration:** $P(\vec r^N)=\dfrac{e^{-\beta U(\vec r^N)}}{Z_N}$, with $Z_N=\int e^{-\beta U}d\vec r^N$.

**2. Keep only two labelled particles** by integrating out the rest:
$$P^{(2)}(\vec r_1,\vec r_2)=\int P(\vec r^N)\,d\vec r_3\cdots d\vec r_N$$
(The other particles still act through $U$; only their positions are dropped.)

**3. Any pair**, since the particles are identical: there are $N(N-1)$ ordered pairs, so
$$\rho^{(2)}(\vec r_1,\vec r_2)=N(N-1)\,P^{(2)}=\frac{N(N-1)}{Z_N}\int e^{-\beta U}d\vec r_3\cdots d\vec r_N$$
Ideal gas: $P^{(2)}=1/V^2$, so $\rho^{(2)}_{id}=\rho^2(1-\tfrac1N)\approx\rho^2$.

**4. Normalise by the random value:**
$$\boxed{g^{(2)}(\vec r_1,\vec r_2)=\frac{\rho^{(2)}(\vec r_1,\vec r_2)}{\rho^2}}$$

**5. Homogeneous and isotropic fluid:** $g^{(2)}$ depends only on $r=|\vec r_1-\vec r_2|$, so $g^{(2)}\to g(r)$.

**Form an MD code evaluates:**
$$g(r)=\frac{1}{\rho N\,4\pi r^2}\Big\langle\sum_i\sum_{j\ne i}\delta(r-r_{ij})\Big\rangle$$
**Normalisation check:** $\displaystyle\int_0^\infty\rho\,g(r)\,4\pi r^2dr=N-1$ (all the other atoms).

## Dilute gas: $g(r)=e^{-\beta u(r)}$ (solvable case)
Separate the pair term: $U=u(r_{12})+U'$. Then
$$g(r)=e^{-\beta u(r)}\,\frac{I(r)}{I(\infty)},\qquad I(r)=\int e^{-\beta U'}\,d\vec r_3\cdots d\vec r_N$$
In a dilute gas the other atoms are far away and do not care about $r_{12}$, so $I(r)=I(\infty)$:
$$\boxed{g(r)\approx e^{-\beta u(r)}}$$
The peak height at the LJ minimum is $e^{\varepsilon/kT}$. In a dense liquid, $I(r)/I(\infty)$ (the "crowd factor") creates the second and third shells.

## Potential of mean force
$$\boxed{w(r)=-kT\ln g(r)}\qquad\Longleftrightarrow\qquad g=e^{-\beta w}$$
**Why "mean force":** differentiate $\ln\int e^{-\beta U}d\vec r_3\cdots$ with respect to $\vec r_1$:
$$-\nabla_1w=kT\,\nabla_1\ln\rho^{(2)}=\frac{\int(-\nabla_1U)\,e^{-\beta U}\,d\vec r_3\cdots d\vec r_N}{\int e^{-\beta U}\,d\vec r_3\cdots d\vec r_N}=\langle\vec F_1\rangle_{\vec r_1,\vec r_2\ \text{fixed}}$$
$w$ is a **free energy**: it depends on $T$ and $\rho$, and in the dilute limit $w\to u$.

## Computing it (summary)
Histogram over pairs with MIC distances: add 2 per pair, go only up to $L/2$, and divide by $MN\rho V_{\text{shell}}$ (IMS note 11).

## Exam points
- Counting definition; limits $0$ and $1$; how $g(r)$ looks for a gas, liquid and crystal.
- Derivation: $P\to P^{(2)}\to\rho^{(2)}=N(N-1)P^{(2)}\to g=\rho^{(2)}/\rho^2$; normalisation to $N-1$.
- Dilute limit $g=e^{-\beta u}$; $w(r)=-kT\ln g$ and why it is a mean force.
