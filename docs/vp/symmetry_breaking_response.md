# Response Analysis with Fictitious Symmetry-Breaking Fields

This page develops a reproducible workflow for transverse responses near
saturation: specify the source and observable, check the occupation window,
characterize source dependence, and study size dependence with the appropriate
order of limits. It
includes exact response identities and a newly evaluated, independent
four-spin NumPy reference. The [native application comparison suite](native-application-reproduction.md)
executes the printed input and compares its spectrum and local magnetizations.

The original study's figures, per-point input decks, raw energy and
magnetization data, and fit scripts are not included in the repository.
Its quoted $L^4$ scaling and order-parameter estimate remain **unverified
historical claims**. The new small-system reference does not validate those
claims or constitute a native ED2 benchmark.

---

# Model

For spin $1/2$ on a square lattice, define

$$
\mathcal H_0=J\sum_{\langle i,j\rangle}\mathbf S_i\cdot\mathbf S_j
-H\sum_i S_i^z,\qquad
\mathcal H=\mathcal H_0-\delta h_u X_u-\delta h_s X_s,
$$

$$
X_u=\sum_i S_i^x,\qquad
X_s=\sum_i\eta_i S_i^x,\qquad
\eta_i=(-1)^{x_i+y_i}.
$$

Here $J>0$, and $H$, $\delta h_u$, and $\delta h_s$ have energy units
with the magnetic moment absorbed. Report fields in units of $J$.
Unless another cluster is explicitly specified, use an even periodic
$L_x\times L_y$ lattice with $L_x,L_y\ge4$, $N=L_xL_y$, four distinct
nearest neighbors at each site, and $2N$ undirected bonds counted once.
A length-two periodic direction needs a separate bond-multiplicity
convention and must not silently use the same coordination count.

Set the other transverse source to zero when measuring either response.
The magnetizations per site and the zero-source susceptibilities are

$$
m_a(N,\delta h_a)=\frac{\langle X_a\rangle}{N},\qquad
\chi_a(N,H)=\left.\frac{\partial m_a}{\partial\delta h_a}\right|_0,
\qquad a\in\{u,s\}.
$$

The dimensionless susceptibility is $J\chi_a$. In particular, the
staggered observable includes $\eta_i$; an unweighted sum measures the
uniform component.

ED2 adds input fields with a **plus** sign. The input coefficients are
$h_i^x=-(\delta h_u+\eta_i\delta h_s)$, $h_i^y=0$, and $h_i^z=-H$.
Use `Jx=Jy=Jz=J` with zero DM and Gamma coefficients. The supplied
[square-lattice example](../examples/square.md) illustrates file generation
but has more general couplings; regenerate its physical coefficients for
this isotropic model.

## Linear response and two numerical estimators

Suppose $\mathcal H_0$ has a nondegenerate ground state $|0\rangle$ at
the chosen finite size and longitudinal field. Ordinary perturbation
theory for $-\delta h_a X_a$ gives

$$
\chi_a=\frac{2}{N}\sum_{r\ne0}
\frac{|\langle r|X_a|0\rangle|^2}{E_r-E_0}.
$$

The energies in this formula include the longitudinal Zeeman term.
It applies to the full physical space, or to a projected space explicitly
identified as such. At a ground-state crossing, a vanishing denominator
requires degenerate perturbation theory or a stated one-sided analysis.

For a smooth nondegenerate ground-state branch, a rotation by $\pi$ about
$z$ maps a source to its negative. Thus $E(-\delta)=E(\delta)$ and
$m_a(-\delta)=-m_a(\delta)$. Two independently useful estimators are

$$
\begin{aligned}
\chi_a^{(m)}(\delta)&=
\frac{m_a(\delta)-m_a(-\delta)}{2\delta},\\
\chi_a^{(E)}(\delta)&=
-\frac{E(\delta)-2E(0)+E(-\delta)}{N\delta^2}.
\end{aligned}
$$

Both approach $\chi_a$ with $O(\delta^2)$ corrections. The familiar ratio
$m_a(\delta)/\delta$ has the same interpretation only after checking
oddness and a stable linear interval. Reduce $\delta$ over several values
while also tightening solver tolerances. Smaller fields are not always
more accurate: if each energy has absolute error at most $\epsilon_E$,
the corresponding worst-case error in the energy estimator is
$4\epsilon_E/(N\delta^2)$. An internal solver residual alone is not a
certified bound on every energy or observable error.

## Exact uniform-field control

Isotropic exchange is invariant under a global spin rotation. With only
the uniform transverse source present, its field magnitude is
$B=\sqrt{H^2+\delta h_u^2}$. Let $M$ be the total magnetization of the
unperturbed ground state at $H>0$. As long as changing $H$ to $B$ does not
cross a transition to another ground-state multiplet,

$$
E(\delta h_u)=E_{\rm ex}-MB,\qquad
m_u(\delta h_u)=\frac{M}{N}\frac{\delta h_u}{B},\qquad
\chi_u=\frac{M}{NH}.
$$

Here $M=S_{\rm tot}$ is the highest-weight member selected by a positive
field. This identity tests the field sign, the observable normalization,
and occupation convergence. A window in the original $S^z$ basis need
not contain the entire rotated state at finite source. This $xx$ response
is also different from the longitudinal derivative $\partial m_z/\partial H$;
the word *transverse* alone does not identify the measured susceptibility.

## Exact square-lattice reference above saturation

For the stated square-lattice bond convention, the energy of one flipped
spin with momentum $\mathbf k$ above the polarized state $|F\rangle$ is

$$
\epsilon(\mathbf k)=H-2J+J(\cos k_x+\cos k_y).
$$

The minimum at $(\pi,\pi)$ closes at $H_{\rm sat}=4J$.
This is the exact saturation threshold: at $H=4J$, distribute the field
among the four bonds incident on each site. Each bond operator
$J\mathbf S_i\cdot\mathbf S_j-J(S_i^z+S_j^z)$ has minimum eigenvalue
$-3J/4$, attained by the fully polarized state on every bond. Below
$4J$ the $(\pi,\pi)$ one-magnon state is already lower in energy.
The same saturation convention is used in
[Lüscher and Läuchli (2009)](https://doi.org/10.1103/PhysRevB.79.195102).

For $H>4J$, the source states are
$X_u|F\rangle=(\sqrt N/2)|\mathbf k=0\rangle$ and
$X_s|F\rangle=(\sqrt N/2)|\mathbf k=(\pi,\pi)\rangle$. Inserting their
weights and gaps into the spectral expression gives

$$
\chi_u=\frac{1}{2H},\qquad
\chi_s=\frac{1}{2(H-4J)}.
$$

For example, at $H/J=5$, $J\chi_u=0.1$ and $J\chi_s=0.5$.
The $n=0,1$ occupation sectors suffice for these zero-source derivatives.
They do not in general suffice for finite transverse fields. At
$H=4J$ the ground state is degenerate and these nondegenerate formulas
cannot be used; the divergence on approach from above does not validate
a finite-source fit below saturation.

---

# Hilbert‑Space Truncation Using the Number of Down Spins

For spin $1/2$, the lowering number is $n=N/2-S^z_{\rm tot}$.
The native controls `NODmin=nmin` and `NODmax=nmax` retain a window
$n_{\min}\le n\le n_{\max}$. With physical local caps, its raw dimension is

$$
D_P=\sum_{n=n_{\min}}^{n_{\max}}\binom{N}{n}.
$$

A transverse field changes $n$ and does not conserve total $S^z$.
An occupation window therefore computes $P\mathcal H P$, where $P$
is the projection onto the retained space. It is generally an
approximation to the full problem.

## Establish the unperturbed ground state first

At each size, find the global zero-source ground sector $n_0$ by comparing
$E_{\rm ex}(n)-H(N/2-n)$ over competing sectors and spatial characters.
The [mixed-spin discussion of sector crossings](mixed_spin_plateau.md#determining-the-plateau-width)
explains the general energy-envelope construction. A lowest state in an
arbitrarily chosen window is not sufficient evidence that $n_0$ is correct.

!!! note "Figure asset pending"

    The historical cutoff plot is absent. It discussed $H/J=3.7$, but
    that value does not identify a plateau center for every cluster.
    A quantitative replacement requires new input decks, sector energies,
    source scans, and archived output.

If the unperturbed ground state is nondegenerate and has fixed $n_0$,
a single $S_i^x=(S_i^++S_i^-)/2$ reaches $n_0-1$ and $n_0+1$.
Retaining the complete ground sector and both physical neighboring sectors,
including all spatial characters reached by the source, is sufficient
for the exact linear susceptibility. Thus the original upper-cutoff rule
$n_{\max}=n_0+1$ is sufficient for linear response **when the lower bound
also includes $n_0-1$**, as it does for $n_{\min}=0$.
The window $[n_0,n_0+1]$ generally misses part of the staggered response.
At saturation $n_0=0$, the lower neighbor is absent. For a uniform source
on a highest-weight state, total-spin raising also vanishes, so only the
upper neighbor contributes at first order.

This statement concerns the derivative at zero source. Finite sources
mix more distant sectors, and near a sector crossing the linear interval
can become very small. Increase the window until the actual energies
and observables being reported converge.

## Preserve the source's spatial symmetry

For finite $\delta h_s$, every pure site-permutation generator must obey
$\eta_{g(i)}=\eta_i$ and preserve the bonds and all local fields. Primitive
one-site translations exchange the two sublattices and fail this test.
Translations by an even-parity lattice vector preserve the pattern.
For a first small reference calculation, use identity-only symmetry
(`L1` through `L6` equal to 1) to retain all spatial characters.

At zero source, $X_s$ transfers momentum $(\pi,\pi)$, so a spectral
response calculation cannot keep only the ground state's original
momentum block. For a finite-source calculation, use the symmetry group
of the perturbed Hamiltonian. ED2 averages local observables over the
supplied site orbits; an invalid symmetry can therefore remove the
response one is trying to measure.

## Solver residual and truncation error

Let a normalized retained-space vector satisfy
$P\psi=\psi$ and let $Q=1-P$. Orthogonal projection gives

$$
\|\mathcal H\psi-E\psi\|^2
=\|P\mathcal H P\psi-E\psi\|^2+\|Q\mathcal H P\psi\|^2.
$$

The first term measures the solve inside the chosen window; the second
is leakage into omitted states. A well-converged projected eigenpair can
have a substantial full-space residual. For this Hamiltonian, only the
transverse source crosses the occupation boundaries, so the leakage can
be computed by applying the source into one additional sector at each
retained boundary. This is a diagnostic to calculate explicitly, not an
assertion that the native solver reports it automatically.

Ground-state energies decrease or stay equal as nested variational
windows expand, up to numerical error. Magnetizations and fitted
parameters have no corresponding monotonicity guarantee. Compare the
observables themselves, and do not identify a small boundary probability
with a complete observable-error bound.

## Independent four-spin reference

Use a four-site cycle with the four distinct bonds $(1,2),(2,3),(3,4),(4,1)$,
spin $1/2$ on every site, and $\eta=(1,-1,1,-1)$. This graph has
coordination **two** and $H_{\rm sat}=2J$; it is a small algebra and
truncation check, not a four-coordinated square-lattice benchmark.

At $H/J=1.5$, its unique unperturbed ground state has $n_0=1$, $M=1$,
and $E_0/J=-2.5$. The exact full-space susceptibilities are

$$
J\chi_u=\frac16,\qquad J\chi_s=\frac{33}{14}.
$$

The three nonzero staggered spectral contributions make the role of both
neighboring sectors explicit:

| Intermediate state | Gap / J | Squared source matrix element | Contribution to J chi_s |
| --- | ---: | ---: | ---: |
| n=0, fully polarized | 1/2 | 1 | 1 |
| n=2, singlet | 1/2 | 4/3 | 4/3 |
| n=2, total spin 2 and M=0 | 7/2 | 1/6 | 1/42 |

The following results were computed with the displayed independent NumPy
code. The finite-source columns use $\delta h_s/J=0.1$; the susceptibility
column is the derivative at zero source.

| Retained n | Dimension | J chi_s | E(delta) / J | m_s / (delta / J) | Leakage / J |
| --- | ---: | ---: | ---: | ---: | ---: |
| 0–1 | 5 | 1.000000000 | -2.519258240 | 0.928476691 | 0.120264605 |
| 1–2 | 10 | 1.357142857 | -2.525829465 | 1.231902791 | 0.100871839 |
| 0–2 | 11 | 2.357142857 | -2.543409150 | 2.011265513 | 0.024072287 |
| 0–3 | 15 | 2.357142857 | -2.543600990 | 2.028386417 | 0.000796905 |
| 0–4 (full) | 16 | 2.357142857 | -2.543601087 | 2.028399876 | 0 |

The $[0,2]$ window already has the exact linear susceptibility, while
its finite-source magnetization still changes when the window expands.
Even the full-space ratio at $\delta/J=0.1$ differs from $J\chi_s$
because that field is outside the strictly linear limit. All retained
residuals in this calculation were below $10^{-12}J$; the nonzero leakage
is a separate contribution to the full-space residual. The windows $[0,1]$
and $[1,2]$ are not nested,
so their mutual energy ordering is not a variational comparison.

Run this code with Python 3.10 or later and NumPy; a single BLAS worker
is sufficient. It constructs the full 16-dimensional spin basis directly,
then projects by occupation, independently of ED2's basis and cache code.

```python
"""Independent dense reference: four-site cycle, J=1, H=1.5.

Four distinct edges give coordination two and H_sat=2, not the bulk
square-lattice value 4. Bit one denotes a down spin. NumPy is required.
"""
import numpy as np

N, field, delta = 4, 1.5, 0.1
dimension = 1 << N
H0 = np.zeros((dimension, dimension))
Xu = np.zeros_like(H0)
Xs = np.zeros_like(H0)
for state in range(dimension):
    z = [.5 - ((state >> site) & 1) for site in range(N)]
    H0[state, state] = -field * sum(z)
    for site in range(N):
        other = (site + 1) % N
        H0[state, state] += z[site] * z[other]
        if ((state >> site) & 1) != ((state >> other) & 1):
            H0[state ^ (1 << site) ^ (1 << other), state] += .5
        Xu[state ^ (1 << site), state] += .5
        Xs[state ^ (1 << site), state] += .5 * (-1) ** site


def reference(nmin, nmax, source):
    selected = [s for s in range(dimension)
                if nmin <= s.bit_count() <= nmax]
    ix = np.ix_(selected, selected)
    h, x = H0[ix], source[ix]
    energies, vectors = np.linalg.eigh(h)
    gap = energies[1:] - energies[0]
    assert np.min(gap) > 1.e-10  # Nondegenerate unperturbed ground state.
    weights = np.abs(vectors[:, 1:].T @ x @ vectors[:, 0]) ** 2
    chi = 2 * np.sum(weights / gap) / N
    ep, vp = np.linalg.eigh(h - delta * x)
    psi = np.zeros(dimension)
    psi[selected] = vp[:, 0]
    magnetization = psi @ source @ psi / N
    residual = (H0 - delta * source) @ psi - ep[0] * psi
    internal = np.linalg.norm(residual[selected])
    outside = np.ones(dimension, dtype=bool)
    outside[selected] = False
    leakage = np.linalg.norm(residual[outside])
    np.testing.assert_allclose(np.linalg.norm(residual) ** 2,
                               internal ** 2 + leakage ** 2, atol=1.e-25)
    assert internal < 1.e-12
    return len(selected), chi, ep[0], magnetization / delta, leakage


print("nmin nmax dim chi_s*J E(delta)/J m_s/(delta/J) leakage/J")
windows = [(0, 1), (1, 2), (0, 2), (0, 3), (0, 4)]
expected = [1, 19 / 14, 33 / 14, 33 / 14, 33 / 14]
for window, exact in zip(windows, expected):
    dim, chi, energy, ratio, leakage = reference(*window, Xs)
    np.testing.assert_allclose(chi, exact, atol=1.e-12, rtol=0)
    print(f"{window[0]:4d} {window[1]:4d} {dim:3d} {chi:.12f} "
          f"{energy:.12f} {ratio:.12f} {leakage:.12f}")

# The full uniform-field answer follows from rotating the S_tot=1 multiplet.
dim, chi_u, energy_u, ratio_u, leakage_u = reference(0, N, Xu)
effective_field = np.hypot(field, delta)
np.testing.assert_allclose([chi_u, energy_u, ratio_u],
                           [1 / (N * field), -1 - effective_field,
                            1 / (N * effective_field)],
                           atol=1.e-12, rtol=0)
print(f"Uniform: chi_u*J={chi_u:.12f}, "
      f"E(delta)/J={energy_u:.12f}, m_u/(delta/J)={ratio_u:.12f}")
```

## Native input for the same finite-source check

Create a fresh directory for each window and source value. This
`input.dat` targets the $[0,2]$ row above with identity-only symmetry and
the dense solver:

```fortran
&input_parameters
 NOS=4, NODmin=0, NODmax=2,
 L1=1, L2=1, L3=1, L4=1, L5=1, L6=1,
 M1=0, M2=0, M3=0, M4=0, M5=0, M6=0,
 NO_one=4, NO_two=4, wk_dim=-1, MNTE=-1, ALG=3,
 wr_wf=0, re_wf=0, cal_lm=1, cal_cf=0, NO_two_cf=0,
 FILE_spin="list_spin.dat", FILE_NODmax="list_NODmax.dat",
 FILE_xyz_dm_gamma="list_xyz_dm_gamma.dat",
 FILE_hvec="list_hvec.dat", FILE_two_cf="list_ij_cf.dat",
 FILE_wf="./", OUTDIR="./"
/
```

`list_spin.dat`:

```text
0.5
0.5
0.5
0.5
```

`list_NODmax.dat`:

```text
1
1
1
1
```

`list_xyz_dm_gamma.dat`:

```text
1 2 1 1 1 0 0 0 0 0 0
2 3 1 1 1 0 0 0 0 0 0
3 4 1 1 1 0 0 0 0 0 0
4 1 1 1 1 0 0 0 0 0 0
```

`list_hvec.dat`:

```text
1 -0.1 0 -1.5
2  0.1 0 -1.5
3 -0.1 0 -1.5
4  0.1 0 -1.5
```

Create an empty `list_ij_cf.dat`. No permutation lists or additional
solver NAMELIST are required for this `L1=...=L6=1`, `ALG=3` input.
With a previously built executable, run in this directory:

```bash
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
/path/to/QS3ED2 < input.dat > output.dat
```

The expected raw and reduced dimensions are both 11. Compare the first
energy with $-2.543409150393J$. `local_mag.dat` contains site index,
$\langle S_i^x\rangle$, $\langle S_i^y\rangle$, and $\langle S_i^z\rangle$;
compute $m_s=(\langle S_1^x\rangle-\langle S_2^x\rangle+
\langle S_3^x\rangle-\langle S_4^x\rangle)/4$ and compare
$m_s/0.1$ with 2.011265513151. Use the other occupation bounds to
reproduce the remaining rows, and use sources $0,\pm\delta$ with smaller
$\delta$ for the susceptibility estimators. For the full-space uniform
control, set `NODmax=4` and all four $h_i^x=-\delta h_u$, then compare
with the rotation identity.

This recipe is an exact fixture in the
[native application comparison suite](native-application-reproduction.md).
The numbers above come from the independent dense reference; native
verification is recorded separately for each revision and compiler. Native output
files append records, so use fresh directories as described in the
[output guide](../user-guide/outputs.md).

---

# Extraction of the Order Parameter

At finite $N$, a nondegenerate zero-source state with definite total
$S^z$ has $m_s(N,0)=0$. The spontaneous staggered moment is defined by

$$
m_s^{\rm sp}(H)=\lim_{\delta h_s\to0^+}\lim_{N\to\infty}
m_s(N,\delta h_s;H).
$$

Taking the source to zero first in these finite symmetric states gives
zero and does not determine the spontaneous moment. The role of
low-lying states and this order of limits is explained in
[Tasaki (2019)](https://doi.org/10.1007/s10955-018-2193-8), under explicit
long-range-order assumptions. That general result does not establish
order for an unverified ED2 dataset at a particular field.

The occupation cutoff must also converge along the chosen size sequence.
A constant small cutoff is not a general thermodynamic prescription:
even the exactly rotated saturated product state in a uniform source has

$$
\langle n\rangle=\frac{N}{2}\left(1-\frac{H}{\sqrt{H^2+\delta h_u^2}}\right),
$$

which grows with $N$ at fixed nonzero source. Below saturation, the
unperturbed $n_0$ itself grows extensively if the down-spin density stays
nonzero. Near saturation is not equivalent to a fixed number of down
spins as the system size tends to infinity.

!!! note "Figure asset pending"

    The historical fitting-function plot is absent. The following forms
    specify the proposed empirical analysis, without supplying new fit
    coefficients or a thermodynamic extrapolation.

With $x=\delta h_s/J$ and $y=m_s$, the historical trial functions are

$$
y_1(x)=a\tanh(gx)+bx,\qquad y_2(x)=y_1(x)+cx^3.
$$

They are empirical interpolation forms. At fixed size they are odd and
vanish at $x=0$; their zero-source slope is

$$
J\chi_s=ag+b,
$$

not $a$. Compare this slope with an independently converged small-field
or spectral response. Data entirely within $|gx|\ll1$ primarily constrain
$ag+b$, so they generally cannot identify $a$ and $g$ separately.
Adding a cubic term does not by itself resolve that ambiguity.

The amplitude $a(N)$ can be considered as an order-parameter estimator
only after demonstrating stable source windows that resolve the nonlinear
crossover, convergence in occupation cutoff and solver settings, and
consistent size dependence. Vary the lower and upper source bounds,
compare both fit forms, report residuals and parameter correlations, and
show how the result changes when the smallest sizes are excluded.
Within this ansatz, a nonzero limiting amplitude alone is insufficient:
the crossover scale $J/|g(N)|$ must tend to zero, with a controlled limit
of the background terms. If $a(N)$ converges while $g(N)$ stays finite
and the backgrounds remain regular, the ordered-limit definition still
gives zero.
A fit confidence interval alone does not include these systematic
uncertainties. No new $a(N)$ or extrapolated moment is reported here.

---

# Finite‑Size Scaling

Define size explicitly: for square clusters $L_x=L_y=L$, $N=L^2$.
For other shapes, keep the aspect ratio and boundary conditions in the
analysis and do not silently identify $L$ with the site count. At a
fixed longitudinal field, record the ground sector and its crossing
interval at every size. A sequence of plateau centers instead has
size-dependent fields; if used, report the fields and the limit they
approach. The two sequences need not have the same finite-size corrections.

!!! note "Figure asset pending"

    The original finite-size scaling figure and raw points are absent.
    The claims below are retained as historical context, not fitted
    again from an image or presented as newly reproduced results.

The historical description reports $\chi_s\sim L^4$. There is a possible
spectral mechanism for such behavior: if a relevant low-lying state has

$$
\Delta_N=E_r-E_0\sim N^{-1},\qquad
|\langle r|X_s|0\rangle|\sim N,
$$

then its contribution to the susceptibility is
$\chi_s\sim N^{-1}N^2/\Delta_N\sim N^2=L^4$.
This is a conditional argument for a suitable ordered-phase tower of
states, not a universal exponent or a verification of the historical
fit. Low-energy upper bounds alone do not fix the asymptotic spectral
weight and gap. Proximity to magnetization crossings, nonlinear source
response, varying shape, or an unconverged cutoff can change the apparent
size dependence. Resolve the zero-source derivative at each size before
fitting its growth.

The same historical account quotes $m_x\approx0.19$ at
$H/J=3.79\pm0.03$. The raw data, size definition, source window,
extrapolation method, and meaning of this uncertainty are not archived.
Neither that estimate nor agreement with earlier literature is verified
here. A new comparison must match the exchange/field units, per-site spin
normalization, observable, and limiting procedure. Lüscher and Läuchli
provide a primary square-lattice study, with its own finite-size
extrapolation limitations; it is independent context, not attribution
of these missing ED2 results.

---

# Significance for QS³‑ED2

The native solver supplies finite-space energies and local observables;
cutoff studies, source derivatives, and physical extrapolations require
additional analysis. A reproducible campaign should proceed as follows:

1. **Define each finite model.** Archive site coordinates, boundary
   conditions, unique bond lists, spins, local caps, source weights,
   and symmetry permutations. Check every generator against the complete
   Hamiltonian. Use the [input format](../user-guide/input-format.md)
   for file columns and field conventions.
2. **Locate the zero-source ground state.** Record competing sector
   energies, the selected $n_0$, spatial characters, gaps, and field
   crossings. First reproduce the small reference with identity-only
   symmetry before enabling a valid reduced group.
3. **Converge each finite-source point.** Save raw/reduced dimensions,
   energies, local magnetizations, solver settings and residuals, and
   changes under enlarged occupation windows. Include boundary leakage
   when it is explicitly evaluated. Near-saturation savings must be
   measured for the required accuracy and source range.
4. **Resolve the response.** Run $0,\pm\delta$ over several source values,
   check energy evenness and magnetization oddness, compare the two
   susceptibility estimators, and check the uniform rotation identity.
   Keep the uniform and staggered observables distinct.
5. **Analyze size dependence.** Report $N$, shape, longitudinal field,
   occupation windows, source ranges, fit choices, and sensitivity to
   excluding data. Archive analysis scripts and machine-readable outputs
   with the source revision, build and execution metadata described in
   the [performance methodology](benchmark-methodology.md).

These steps distinguish an accurate eigensolve, an adequate Hilbert-space
window, a controlled source limit, and a justified physical extrapolation.
The independent four-spin calculation checks the response definitions
and illustrates why these are separate requirements.

## Related literature

- A. Lüscher and A. M. Läuchli, [Exact diagonalization study of the
  antiferromagnetic spin-1/2 Heisenberg model on the square lattice in a
  magnetic field](https://doi.org/10.1103/PhysRevB.79.195102),
  Phys. Rev. B **79**, 195102 (2009);
  [author manuscript](https://arxiv.org/abs/0812.3420).
  Its susceptibility denoted $\chi_\perp$ is transverse to the staggered
  order direction and is $\partial m_z/\partial H$, distinct from the
  uniform $xx$ probe derivative $\chi_u$ defined on this page.
- H. Tasaki, [Long-Range Order, "Tower" of States, and Symmetry Breaking
  in Lattice Quantum Systems](https://doi.org/10.1007/s10955-018-2193-8),
  J. Stat. Phys. **174**, 735–761 (2019);
  [expanded author manuscript](https://arxiv.org/abs/1807.05847).
  This gives the general connection under stated assumptions, including
  the volume-before-source limit; it does not supply the missing study
  data or establish the reported exponent.
