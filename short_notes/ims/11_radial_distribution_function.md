# 11 · Radial Distribution Function $g(r)$

*Sources: Lec 2 (structural property), Ewald/RDF slides. The statistical-mechanics derivation is covered in Stat Thermo topic 3; this note is the simulation side.*

## What problem are we solving?
How are atoms arranged around a given atom? $g(r)$ measures local structure. It links to experiment (X-ray/neutron $S(k)$), and energy and pressure can be computed from it.

## Definition
$$
g(r)=\frac{\rho(r)}{\rho}=\frac{\text{number of atoms at distance }r\text{ in the real system}}{\text{number expected for an ideal gas at the same density}}
$$
Formal: $\ g(r)=\dfrac{V}{N^2}\Big\langle\sum_i\sum_{j\ne i}\delta(\vec r-\vec r_{ij})\Big\rangle$

The number of neighbours in a shell is $\ dn(r)=\rho\,g(r)\,4\pi r^2dr$.

```
 g(r)
  3|      /\               liquid: decaying oscillations
  2|     /  \     _        gas   : single bump ≈ e^{-βu(r)}
  1|----/----\__/  \__----  → 1  (no correlation at large r)
  0|___/                    crystal: sharp peaks
   0    σ   1st  2nd  shell        r
```
- $g\to0$ for $r<\sigma$ (overlap is forbidden)
- $g\to1$ as $r\to\infty$
- The peaks are coordination shells

## Algorithm (histogram)
1. Choose a bin width $\Delta r$ and $r_{\max}\le L/2$. Set `h[:] = 0`.
2. For each saved frame (M frames): loop over pairs $i<j$, compute the MIC distance $r_{ij}$; if $r_{ij}<r_{\max}$: `k = int(r/Δr); h[k] += 2` (counts $j$ around $i$ **and** $i$ around $j$).
3. Normalise:
$$
\boxed{g(r_k)=\frac{h[k]}{M\,N\,\rho\,V_{\text{shell},k}},\qquad V_{\text{shell},k}=\frac{4\pi}{3}\Big[(r_k+\Delta r)^3-r_k^3\Big],\ \rho=\frac NV}
$$
**Why this normalisation:** $h[k]/(MN)$ is the average number of neighbours per atom in shell $k$. An ideal gas would have $\rho V_{\text{shell}}$. Their ratio is $g$.

## Coordination number
$$
\boxed{n_c=4\pi\rho\int_0^{r_{\min}}g(r)\,r^2\,dr}\qquad r_{\min}=\text{first minimum of }g(r)
$$
Simple liquids: about 12; water: about 4.

## Thermodynamics from $g(r)$ (pairwise additive $u$)
Any pair average: $\langle\sum_{i<j}a(r_{ij})\rangle=\dfrac N2\displaystyle\int_0^\infty\rho\,g(r)\,a(r)\,4\pi r^2\,dr$.
(Each atom sees $\rho g\,4\pi r^2dr$ neighbours at $r$; $\tfrac12$ avoids double counting.)

**Energy.** Put $a=u$:
$$
\boxed{\frac{U}{N}=\frac32k_BT+2\pi\rho\int_0^\infty r^2\,u(r)\,g(r)\,dr}
$$
**Pressure.** Put $a=r\,u'$ into $P=\rho k_BT-\frac{1}{3V}\langle\sum_{i<j}r\,u'\rangle$:
$$
\boxed{P=\rho k_BT-\frac{2\pi}{3}\rho^2\int_0^\infty r^3\,u'(r)\,g(r)\,dr}
$$
Setting $g=1$ for $r>r_c$ in these gives the **tail corrections** of note 04.

**Potential of mean force:** $w(r)=-k_BT\ln g(r)$. In the dilute limit, $g(r)\approx e^{-\beta u(r)}$.

## Exam points
- Definition, and the limits $g\to0$ and $g\to1$.
- Histogram algorithm with the factor 2 and the shell-volume normalisation (derive it).
- Coordination number; energy and pressure integrals; link to the long-range corrections.
