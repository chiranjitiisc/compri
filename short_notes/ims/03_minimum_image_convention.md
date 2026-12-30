# 03 · Minimum Image Convention (MIC)

*Source: Lec 3; A&T slide "all distances used are based on the minimum image criterion".*

## What problem are we solving?
Under PBC, atom $j$ has infinitely many images. We store only the central-box coordinates, so for each pair we need the distance to the **closest image** of $j$.

**Minimum image convention:** in the short-range energy $u_i^{(SR)}$, include only the interaction with the **nearest image** of each $j$. Interactions with all other images go into $u_i^{(LR)}$.

## Algorithm
1. $\vec r_{ij}=\vec r_i-\vec r_j=(x_{ij},y_{ij},z_{ij})$
2. Fold each component:
$$
x_{ij}\leftarrow x_{ij}-L\cdot\text{ANINT}\!\left(\frac{x_{ij}}{L}\right),\quad\text{same for }y_{ij},z_{ij}
$$
   This gives the vector from $i$ to the closest image of $j$.
3. $r_{ij}=\sqrt{x_{ij}^2+y_{ij}^2+z_{ij}^2}$
4. If $r_{ij}\le r_c$, compute $u(r_{ij})$ and add it to $u_i^{(SR)}$.

> ⚠ In your handwritten notes the denominator looks like "2". It is $L$: ANINT$(x_{ij}/L)$.

```python
d = r[i] - r[j]
d -= L*np.round(d/L)          # MIC
rij = np.sqrt(d @ d)
if rij <= rc: U += u(rij); f = (-dudr(rij)/rij)*d   # force on i
```
Use the **same** folded vector for forces and for the virial (pressure).

## Why $r_c\le L/2$ (short proof)
After folding, every component satisfies $|x_{ij}|\le L/2$. Any **other** image of $j$ is shifted by at least $L$ in some component, so its distance is at least $L-|x_{ij}|\ge L/2$.
- If $r_c\le L/2$: at most **one** image is within the cutoff, and MIC finds it. ✓
- If $r_c>L/2$: a second image can also lie within $r_c$, but MIC counts only one, so the energy is wrong.

The cutoff sphere ($r_c\le L/2$) fits inside the cube. The largest possible MIC distance (corner) is $\sqrt3\,L/2$.

```
   |<------ L ------>|
   +-----------------+
   |     .--r_c--.   |
   |   /     i    \  |    sphere of radius r_c ≤ L/2
   |   \          /  |    never contains two images of j
   |     '-------'   |
   +-----------------+
```

## Cost note (Ewald slides)
All pairs cost $O(N^2)$. With a short-range cutoff, **neighbour lists** (Verlet lists with radius $r_v>r_c$, rebuilt only every few steps) or **cell/bin lists** reduce this to $O(N)$.

## Exam points
- MIC = nearest image only, in $U^{SR}$.
- Formula with ANINT$(x_{ij}/L)$, then compare $r_{ij}$ with $r_c$.
- Condition $r_c\le L/2$ and the reason for it.
