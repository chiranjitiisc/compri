# 16 · Ewald Summation

*Source: Lec 15 slides "Ewald, PME and Cell Multipole" (P. K. Maiti; Frenkel–Smit ch. 12).*

> **Convention used in this note:** the Gaussian cloud is $\propto e^{-\alpha^2r^2}$, so $\alpha$ is an **inverse length** and the real-space term is $\mathrm{erfc}(\alpha r)$. Some texts (Frenkel–Smit, some slides) write $e^{-\alpha r^2}$ and $\mathrm{erfc}(\sqrt\alpha\,r)$: to convert, replace $\alpha$ here by $\sqrt\alpha$. Energies are in Gaussian units: multiply by $1/4\pi\varepsilon_0$ for SI ($e^2/4\pi\varepsilon_0=14.40$ eV·Å).

| Quantity | This note ($e^{-\alpha^2r^2}$) | Other convention ($e^{-\alpha r^2}$) |
|---|---|---|
| Gaussian cloud | $q\,\dfrac{\alpha^3}{\pi^{3/2}}\,e^{-\alpha^2r^2}$ | $q\Big(\dfrac{\alpha}{\pi}\Big)^{3/2}e^{-\alpha r^2}$ |
| real-space term | $\mathrm{erfc}(\alpha r)/r$ | $\mathrm{erfc}(\sqrt\alpha\,r)/r$ |
| $k$-space damping | $e^{-k^2/4\alpha^2}$ | $e^{-k^2/4\alpha}$ |
| self term | $\dfrac{\alpha}{\sqrt\pi}\sum_iq_i^2$ | $\sqrt{\dfrac{\alpha}{\pi}}\sum_iq_i^2$ |

## What problem are we solving?
The Coulomb energy of a neutral periodic system ($\sum_iq_i=0$) is

$$
U_{\text{Coul}}=\frac12\sum_{\vec n}\sum_{i}\sum_{j}{}'\;\frac{q_i\,q_j}{\lvert\vec r_{ij}+\vec nL\rvert}
$$

The prime means: skip $j=i$ when $\vec n=0$ (a charge never interacts with itself in the home box; its images are real and kept).

**Reason 1: the tail correction diverges.** For $u\propto r^{-n}$, the energy beyond a cutoff is $\int_{r_c}^\infty4\pi r^2u(r)\,dr\propto\int r^{2-n}\,dr$, finite only for $n>3$:

| Potential | $n$ | Integrand | Tail |
|---|---|---|---|
| LJ attraction | 6 | $r^{-4}$ | finite ✓ |
| Coulomb | 1 | $r^{+1}$ | infinite ✗ |

Neighbours in a shell grow like $r^2$ but each one's energy falls only like $1/r$, so far shells contribute **more**. Only $+/-$ cancellation keeps the sum finite.

**Reason 2: the lattice sum is only conditionally convergent:** its value depends on the order of summation.

$$
1-\tfrac12+\tfrac13-\tfrac14+\cdots=\ln2=0.693,\qquad \Big(1-\tfrac12\Big)-\tfrac14+\Big(\tfrac13-\tfrac16\Big)-\tfrac18+\cdots=\tfrac12\ln2=0.347
$$

For a lattice, summing image boxes in growing spheres or growing cubes gives different energies (the difference is a surface-dipole term).

## The trick: split each point charge
Add a Gaussian cloud of $-q$ and an equal cloud of $+q$ on every point charge (together they add nothing):

$$
\underbrace{q\,\delta(\vec r-\vec r_i)}_{\text{point}}=\underbrace{\big[q\,\delta-q\,\rho_G\big]}_{\text{screened: short-ranged}}+\underbrace{q\,\rho_G}_{\text{smooth: Fourier}},\qquad \rho_G(r)=\frac{\alpha^3}{\pi^{3/2}}\,e^{-\alpha^2r^2}
$$

The same split for the potential, using $\mathrm{erfc}+\mathrm{erf}=1$:

$$
\frac{q}{r}=\underbrace{\frac{q\,\mathrm{erfc}(\alpha r)}{r}}_{\text{dies fast}}+\underbrace{\frac{q\,\mathrm{erf}(\alpha r)}{r}}_{\text{smooth, finite at }r=0}
$$

```
 point charge  =  ( point + opposite Gaussian )  +  ( Gaussian )
     |               |  \_/  → dies off fast        /‾\  → smooth & periodic
     +               +                              ‾‾‾  → few k-vectors
   (real space sum, erfc)                     (reciprocal space sum)
```

### Potential of one Gaussian cloud (derivation)
Gauss's law: the charge inside a sphere of radius $r$ is

$$
Q_{\text{enc}}(r)=\int_0^rq\,\frac{\alpha^3}{\pi^{3/2}}\,e^{-\alpha^2s^2}\,4\pi s^2\,ds=q\Big[\mathrm{erf}(\alpha r)-\frac{2\alpha r}{\sqrt\pi}\,e^{-\alpha^2r^2}\Big]
$$

The field is $E=Q_{\text{enc}}/r^2$, and integrating it in from infinity gives (check: $-\frac{d}{dr}\frac{\mathrm{erf}(\alpha r)}{r}=\frac{Q_{\text{enc}}}{q\,r^2}$)

$$
\phi_G(r)=\frac{q\,\mathrm{erf}(\alpha r)}{r},\qquad \mathrm{erf}(x)=\frac{2}{\sqrt\pi}\int_0^xe^{-u^2}\,du
$$

- $r\to\infty$: $\phi_G\to q/r$ (it looks like a point charge).
- $r\to0$: $\phi_G\to2q\alpha/\sqrt\pi$ (finite: no spike). Derived in Term 3.

## The three terms

**1. Real space** (point minus its own Gaussian = screened charge, short-ranged):

$$
U_{\text{real}}=\frac12\sum_{\vec n}\sum_{i}\sum_{j}{}'\;q_iq_j\,\frac{\mathrm{erfc}(\alpha\,\lvert\vec r_{ij}+\vec nL\rvert)}{\lvert\vec r_{ij}+\vec nL\rvert}
$$

Seen from outside its cloud the screened charge is neutral, so with a suitable $\alpha$ only $\vec n=0$ (minimum image) within a cutoff $R$ matters. A normal pair loop that skips $i=j$.

**2. Reciprocal space** (the smooth Gaussians are periodic, so use a Fourier series with $\vec k=\frac{2\pi}{L}(l_x,l_y,l_z)$).
A normalised Gaussian has Fourier transform $e^{-k^2/4\alpha^2}$, so the smooth charge density has coefficients

$$
\tilde\rho(\vec k)=\sum_jq_j\,e^{-i\vec k\cdot\vec r_j}\,e^{-k^2/4\alpha^2}
$$

Poisson in $k$-space, $k^2\tilde\phi(\vec k)=4\pi\tilde\rho(\vec k)$, gives

$$
\phi_B(\vec r)=\frac1V\sum_{\vec k\ne0}\frac{4\pi}{k^2}\,e^{-k^2/4\alpha^2}\sum_jq_j\,e^{i\vec k\cdot(\vec r-\vec r_j)}
$$

Then $U_{\text{recip}}=\tfrac12\sum_iq_i\,\phi_B(\vec r_i)$, and the double sum over $i,j$ factorises as $\lvert S(\vec k)\rvert^2$:

$$
\boxed{\;U_{\text{recip}}=\frac{2\pi}{V}\sum_{\vec k\ne0}\frac{e^{-k^2/4\alpha^2}}{k^2}\,\lvert S(\vec k)\rvert^2,\qquad S(\vec k)=\sum_{j=1}^Nq_j\,e^{i\vec k\cdot\vec r_j}\;}
$$

$\vec k=0$ is dropped: for a neutral box $S(0)=\sum_jq_j=0$ (and "tin-foil" boundary conditions are assumed).

**3. Self term.** $\phi_B$ is the potential of **all** smooth clouds (every charge, every image, its own too), read at charge $i$. $\lvert S(\vec k)\rvert^2=\sum_i\sum_j$ cannot skip $i=j$, so the reciprocal sum also counts each charge **sitting in its own cloud** (distance 0, not physical). Subtract it:

$$
U_{\text{self}}=\frac12\sum_iq_i\,\phi_{\text{own},i},\qquad \phi_{\text{own},i}=\lim_{r\to0}\frac{q_i\,\mathrm{erf}(\alpha r)}{r}
$$

*Step 1: why a limit.* At $r=0$ the ratio is $0/0$.

*Step 2: $\mathrm{erf}$ for small $x$.* With $e^{-t^2}\approx1-t^2$:

$$
\mathrm{erf}(x)\approx\frac{2}{\sqrt\pi}\Big(x-\frac{x^3}{3}+\cdots\Big)
$$

*Step 3: the limit.*

$$
\frac{\mathrm{erf}(\alpha r)}{r}\approx\frac{2}{\sqrt\pi}\Big(\alpha-\frac{\alpha^3r^2}{3}\Big)\quad\Rightarrow\quad\lim_{r\to0}\frac{\mathrm{erf}(\alpha r)}{r}=\frac{2\alpha}{\sqrt\pi}
$$

*Step 4: potential of a charge's own cloud at its centre.*

$$
\phi_{\text{own},i}=\frac{2\alpha}{\sqrt\pi}\,q_i
$$

*Step 5: the self energy* (the same $\frac12$ as in $U_{\text{recip}}$; it cancels the 2):

$$
\boxed{\;U_{\text{self}}=\frac{\alpha}{\sqrt\pi}\sum_iq_i^2\;}\qquad(\text{SI: times }1/4\pi\varepsilon_0)
$$

*Check by direct integration* over spherical shells:

$$
\phi(0)=\int\frac{\rho}{r}\,d^3r=q\,\frac{\alpha^3}{\pi^{3/2}}\int_0^\infty4\pi r\,e^{-\alpha^2r^2}\,dr=q\,\frac{\alpha^3}{\pi^{3/2}}\cdot\frac{4\pi}{2\alpha^2}=\frac{2\alpha}{\sqrt\pi}\,q\ \checkmark
$$

*Example:* NaCl box with 8 ions ($q=\pm1\,e$, $\sum q_i^2=8$), $\alpha=0.3$ Å⁻¹:

$$
U_{\text{self}}=14.40\times\frac{0.3}{\sqrt\pi}\times8=19.5\text{ eV}\qquad(2.44\text{ eV per ion})
$$

- **Constant**: depends only on the charges and $\alpha$, not on positions, so it gives **no force** but must be in the **energy**.
- Needed for **any** number of charges (one fake term per charge), whenever Ewald is used.
- Not about periodic images: $i$ with its **images** is real and kept; $i$ with **its own cloud** is the fake part.

### The full equation

$$
\boxed{\;U_{\text{Coul}}=U_{\text{real}}+U_{\text{recip}}-U_{\text{self}}\;}
$$

In SI with the limit written out ($\phi_B$ then carries its own $1/4\pi\varepsilon_0$):

$$
U=\frac{1}{4\pi\varepsilon_0}\cdot\frac12\sum_{i,j,\vec n}{}'\,\frac{q_iq_j\,\mathrm{erfc}(\alpha r_{ij,\vec n})}{r_{ij,\vec n}}+\frac12\sum_iq_i\,\phi_B(\vec r_i)-\frac12\sum_iq_i\cdot\frac{1}{4\pi\varepsilon_0}\lim_{r\to0}\frac{q_i\,\mathrm{erf}(\alpha r)}{r}
$$

**Bookkeeping: every interaction counted exactly once.**

| Interaction | Real space | Reciprocal space | Self term | Total |
|---|---|---|---|---|
| $i$ with $j$ (or an image) | erfc (short) part ✓ | erf (smooth) part ✓ | none | erfc + erf = full $1/r$ ✓ |
| $i$ with **itself** | skipped ($i\neq j$) | counted by mistake ✗ | subtracts it | $0$ ✓ |

Each term depends on $\alpha$, but the **sum does not** (if enough $\vec n$ and $\vec k$ terms are kept): changing $\alpha$ only moves the boundary between "short range" and "long range".

**Assumptions:** the box is neutral ($\sum q_i=0$; otherwise add a neutralising-background correction) and "tin-foil" (conducting) boundaries. For a vacuum surrounding add the surface term $\dfrac{2\pi}{3V}\Big\lvert\sum_iq_i\vec r_i\Big\rvert^2$.

## Choosing the parameters (accuracy $e^{-p}$)
- Real space: $\mathrm{erfc}(\alpha R)\sim e^{-\alpha^2R^2}=e^{-p}$, so $\alpha=\sqrt p/R$. Example: $R=10$ Å, $\alpha=0.3$ Å⁻¹ gives $\alpha R=3$, $\mathrm{erfc}(3)\approx2\times10^{-5}$.
- Reciprocal: $e^{-K^2/4\alpha^2}=e^{-p}$, so $K=2\alpha\sqrt p=2p/R$.
- Larger $\alpha$ (narrower Gaussians): shorter real-space sum, but more $k$-vectors.

## Cost
| Method | Scaling |
|---|---|
| Direct pair sum | $O(N^2)$ |
| Ewald (optimised: $R_{\text{opt}}\propto N^{1/6}$, time split equally between real and reciprocal) | $O(N^{3/2})$ |
| PME / PPPM (charges on a mesh, FFT) | $O(N\log N)$ |
| Fast multipole | $O(N)$ |

## Exam points
- Why Coulomb needs Ewald: divergent tail ($r^{2-n}$ with $n=1$) and conditional convergence.
- The charge-splitting picture and the three terms; $\phi_G=q\,\mathrm{erf}(\alpha r)/r$ and $\phi_G(0)=2q\alpha/\sqrt\pi$.
- Why the self term appears (the $k$-space sum cannot skip $i=j$), its derivation $U_{\text{self}}=\frac{\alpha}{\sqrt\pi}\sum q_i^2$, and why it gives no force.
- $U_{\text{recip}}$ with $S(\vec k)$; why $\vec k=0$ is excluded; result independent of $\alpha$.
- Parameter choice and $N^{3/2}$ scaling vs PME.
- State your convention ($e^{-\alpha^2r^2}$ vs $e^{-\alpha r^2}$) and do not mix the two.
