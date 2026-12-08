
# Magnetization Plateau in a Mixed-Spin Chain

This page describes a calculation workflow using **site-dependent spin magnitudes** and **magnetization-sector constraints** through

- `list_spin.dat`
- `list_NODmax.dat`

The figure below is an archived study illustration. The repository does not
currently provide its complete per-point input decks, raw energy table,
source commit, compiler settings, or analysis script; the plotted study has
therefore not been certified as reproducible from this page alone.

The archived illustration concerns the **spin-dependence of the magnetization plateau width** in a one-dimensional mixed-spin chain consisting of alternating spins

$$
(S,1/2).
$$

For the connected isotropic bipartite model below, with antiferromagnetic
couplings only between the two sublattices, the Lieb–Mattis ground-state
multiplet has total spin $L(S-1/2)$ for $S\ge 1/2$. A positive infinitesimal
longitudinal field selects its maximal magnetization. For $S>1/2$ the
corresponding ferrimagnetic plateau occurs at

$$
\frac{M}{M_s}=\frac{2S-1}{2S+1}.
$$

---

# Model Hamiltonian

We consider an antiferromagnetic mixed-spin chain described by

$$
\hat H =
J\sum_{j=1}^{L}
\hat{\mathbf s}_{2j}\cdot
(\hat{\mathbf S}_{2j-1}+\hat{\mathbf S}_{2j+1})
-h\sum_{j=1}^{L}(\hat S^z_{2j-1}+\hat s^z_{2j}),
$$

with periodic boundary conditions

$$
\hat{\mathbf S}_{2L+1}=\hat{\mathbf S}_1.
$$

Here

- $\hat{\mathbf S}_{2j-1}$ : spin-$S$ operator
- $\hat{\mathbf s}_{2j}$ : spin-$1/2$ operator

The coupling constant satisfies

$$
J>0
$$

and we set

$$
J=1
$$

as the unit of energy.

The field $h$ has units of energy (with the magnetic moment absorbed);
quote fields as $h/J$. This convention is distinct from a dimensionless
field written inside the overall factor $J$. The system contains $2L$
sites corresponding to $L$ unit cells. Use $L\ge 2$ so the periodic
nearest-neighbor ring contains $2L$ distinct undirected bonds.

The plateau height follows from the zero-field total spin, whereas a
nonzero plateau width in the thermodynamic limit is an additional
spectral property. In particular, $S=1/2$ is the uniform spin-half chain,
not a ferrimagnet. Its finite-ring singlet gap must not be interpreted
as a ferrimagnetic plateau of nonzero thermodynamic width.

![mixed_spin_chain.svg](mixed_spin_chain.svg){ width="450" }

---

# Symmetry

The Hamiltonian is invariant under

- two-site translation
- site inversion

For this connected, unfrustrated isotropic model in a fixed magnetization
sector with physical local caps, a sublattice sign transformation makes
the off-diagonal exchange elements nonpositive. The sector ground state
is unique (including the one-dimensional saturated sector), and both
permutations preserve the sublattices and the sign convention. The
positive-vector argument then selects the trivial character of these
spatial operations. The sector ground state appears in

- momentum $k=0$
- even inversion parity

corresponding to

```
M1 = 0
M2 = 0
```

in the ED2 input file when the generators are defined as below. This is
not a general rule for other mixed-spin Hamiltonians: frustration,
anisotropic interactions, or a different permutation can invalidate the
argument. On small instances compare with identity-only symmetry.

---

# Saturation magnetization

The saturation magnetization is

$$
M_s = \sum_{r=1}^{2L} S_r
$$

For the alternating chain

$$
(S,1/2)
$$

this becomes

$$
M_s = L(S+1/2) = \frac{L(2S+1)}{2}.
$$

---

# Magnetization sector

We denote the number of lowering operations from the fully polarized state by

$$
N_{\downarrow}.
$$

To select one conserved magnetization sector in QS³-ED2, set **both**
`NODmin` and `NODmax` to this integer. Setting only `NODmax` generally
retains several sectors.

At the plateau position

$$
\frac{M}{M_s}=\frac{2S-1}{2S+1},
$$

the lowering number is

$$
N_{\downarrow}=L.
$$

Its upper boundary involves comparing the sectors

$$
N_{\downarrow}=L
$$

and

$$
N_{\downarrow}=L-1.
$$

---

# QS³‑ED2 Input Configuration

The following is schematic: replace `2L`, `L`, and the selected lowering
number by actual integer values before putting them in a Fortran NAMELIST.
For a system with $2L$ sites

```
NOS    = 2L
L1     = L
L2     = 2
NO_one = 0
NO_two = 2L
NODmin = n
NODmax = n
```

Here `NO_one=0` computes the zero-field energy $E_0(n)$. To include a
physical Zeeman term $-hS^z$, use input field coefficients `hz=-h`,
because ED2 adds the supplied coefficients as $+\mathbf h_{\rm input}\cdot\mathbf S$.
Both Hamiltonian list files are opened even when their record count is zero:
provide an existing empty `list_hvec.dat` for this zero-field study.
Use `Jx=Jy=Jz=J` with all DM and Gamma coefficients zero. Do not reuse the
couplings from the [mixed-spin input example](../examples/mixed_spin_chain.md)
unchanged: that example has anisotropy and transverse fields and does not
conserve total $S^z$.

The symmetry sector is specified as

```
M1 = 0
M2 = 0
```

The local spins and lowering limits are defined using

```
list_spin.dat
list_NODmax.dat
```

while the symmetry permutations are specified using

```
list_p1.dat
list_p2.dat
```

---

# Table 1: Structure of the Input Files

The following table summarizes the structure of the input files used in the mixed-spin chain example.

| list_spin.dat | list_NODmax.dat | list_p1.dat | list_p2.dat |
|---|---|---|---|
| S   | min[2S, NODmax] | 3 | 1 |
| 0.5 | min[1, NODmax]  | 4 | 2L |
| S   | min[2S, NODmax] | 5 | 2L − 1 |
| 0.5 | min[1, NODmax]  | 6 | 2L − 2 |
| S   | min[2S, NODmax] | 7 | 2L − 3 |
| 0.5 | min[1, NODmax]  | 8 | 2L − 4 |
| …   | …               | … | … |
| S   | min[2S, NODmax] | 1 | 3 |
| 0.5 | min[1, NODmax]  | 2 | 2 |

### Column descriptions

**`list_spin.dat`**  
Specifies the local spin magnitude at each lattice site.

**`list_NODmax.dat`**  
Defines the maximum number of lowering operations allowed at each site.  
For a spin‑$S$ site the maximum possible number of lowering operations is $2S$, therefore the constraint is written as

```
min[2S, NODmax]
```

to ensure consistency with the physical Hilbert space. The same rule
applies to spin-half sites: use `min(1,n)` (in particular zero for the
fully polarized `n=0` sector). In a fixed total-$n$ sector this bound
removes no physical configurations.

**`list_p1.dat`, `list_p2.dat`**  
Define the two-site translation and site-centered inversion permutations,
respectively. They are one-column site maps, not interaction pairs. The
Hamiltonian bonds and their coefficients belong in `list_xyz_dm_gamma.dat`
(the path assigned to `FILE_xyz_dm_gamma`). For a one-based site index $i$
the maps are $T(i)=1+((i+1)\bmod 2L)$ and
$I(i)=1+((1-i)\bmod 2L)$, with residues in $0,\ldots,2L-1$.
They obey $T^L=I^2=1$ and $ITI=T^{-1}$. Their $2L$ ordered words cover
the dihedral action for $L\ge 2$; the trivial character is compatible.

The raw dimension of the fixed-$n$ space is the integer coefficient

$$
D_{\mathrm{raw}}(n)=[x^n]\left((1+x+\cdots+x^{2S})(1+x)\right)^L.
$$

It is a useful check of the printed `THS`; the reduced dimension `THS(k)`
counts allowed orbit representatives, not simply $D_{\mathrm{raw}}/(2L)$.

---

# Determining the Plateau Width

In a magnetic field $h$, the ground state minimizes

$$
E_0(N_{\downarrow}) - hM(N_{\downarrow}).
$$

The critical field between neighboring magnetization sectors is

$$
h_c(N_{\downarrow}) =
E_0(N_{\downarrow}-1)-E_0(N_{\downarrow}).
$$

This is the **upper** field boundary of the sector with lowering number
$n=N_{\downarrow}$, obtained by equating the two field-dependent energies.
The lower neighboring boundary is $E_0(n)-E_0(n+1)$, so the plateau width is

$$
\Delta h=E_0(n-1)+E_0(n+1)-2E_0(n).
$$

These neighboring formulas give the actual boundaries only if no more
distant sector crosses first. More generally, if $E_0(n)$ is the lowest
energy over the physical spatial sectors at each lowering number, the
sector $n$ minimizes the field-dependent energy exactly on the interval

$$
\begin{aligned}
h_-(n)&=\max_{m>n}\frac{E_0(n)-E_0(m)}{m-n},\\
h_+(n)&=\min_{m<n}\frac{E_0(m)-E_0(n)}{n-m}.
\end{aligned}
$$

An empty maximum/minimum represents an unbounded endpoint. A sector with
$h_-(n)>h_+(n)$ never minimizes the energy; a zero-width interval is only a
crossing. Restrict the interval to $h\ge 0$ if studying positive fields.
Equivalently construct the lower convex envelope of sector energies versus
magnetization. For the ferrimagnetic multiplet with $S>1/2$, $n=L$ is the
maximal-magnetization member; another member has the same zero-field
energy, so the lower field boundary is exactly zero. The upper boundary
is still the minimum of all higher-magnetization crossing fields. A
single neighboring energy difference gives the positive-field width
when this crossing is the first one. This argument does not assert a
nonzero width in the infinite chain.

---

## Exact four-site reference and input recipe

For $L=2$ the ring is the complete bipartite graph on two sites of each
sublattice. Define total sublattice operators $\mathbf A=\mathbf S_1+
\mathbf S_3$ and $\mathbf B=\mathbf s_2+\mathbf s_4$. At zero field,

$$
H=J\mathbf A\cdot\mathbf B
=\frac{J}{2}\left(\mathbf T^2-\mathbf A^2-\mathbf B^2\right),
\qquad \mathbf T=\mathbf A+\mathbf B.
$$

For $S=1$ and $J=1$ the lowest energies in all nonnegative-magnetization
sectors are:

| Lowering number n | M | Raw dimension | E0/J |
| ---: | ---: | ---: | ---: |
| 0 | 3 | 1 | 2 |
| 1 | 2 | 4 | -1 |
| 2 | 1 | 8 | -3 |
| 3 | 0 | 10 | -3 |

Thus the positive-field magnetization steps are $M/M_s=1/3$ for
$0<h/J<2$, $2/3$ for $2<h/J<3$ and $1$ for $h/J>3$.
At the crossing fields the respective sectors are degenerate; at zero
field the ferrimagnetic ground multiplet is degenerate. These are exact
finite-ring values, not a fit or an infinite-chain result.

The following complete input deck computes the $n=2$ sector with the
dense solver. Make a fresh working directory and create these text files.

```fortran
&input_parameters
 NOS=4, NODmin=2, NODmax=2,
 L1=2, L2=2, L3=1, L4=1, L5=1, L6=1,
 M1=0, M2=0, M3=0, M4=0, M5=0, M6=0,
 NO_one=0, NO_two=4, wk_dim=-1, MNTE=-1, ALG=3,
 wr_wf=0, re_wf=0, cal_lm=0, cal_cf=0, NO_two_cf=0,
 FILE_spin="list_spin.dat", FILE_NODmax="list_NODmax.dat",
 FILE_S1="list_p1.dat", FILE_S2="list_p2.dat",
 FILE_xyz_dm_gamma="list_xyz_dm_gamma.dat",
 FILE_hvec="list_hvec.dat", FILE_two_cf="list_ij_cf.dat",
 FILE_wf="./", OUTDIR="./"
/
```

The accompanying files are given one line per site or interaction.

`list_spin.dat`:

```text
1.0
0.5
1.0
0.5
```

`list_NODmax.dat`:

```text
2
1
2
1
```

`list_p1.dat`:

```text
3
4
1
2
```

`list_p2.dat`:

```text
1
4
3
2
```

`list_xyz_dm_gamma.dat`:

```text
1 2 1 1 1 0 0 0 0 0 0
2 3 1 1 1 0 0 0 0 0 0
3 4 1 1 1 0 0 0 0 0 0
4 1 1 1 1 0 0 0 0 0 0
```

Create empty `list_hvec.dat` and `list_ij_cf.dat`. Save the NAMELIST
as `input.dat`. With a previously built executable, run from that
directory using its absolute path:

```bash
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
/path/to/QS3ED2 < input.dat > output.dat
```

Compare the first energy in `eigenvalues.dat` with $-3$ and the raw
dimension with 8. Dense diagonalization returns the spectrum of the
selected sector. For a symmetry-disabled reference, set both `L1`
and `L2` to 1, preserving the physical input. For the other rows of the
table use new directories, set both occupation bounds to $n$, and
regenerate the local caps as $\min(2S_i,n)$. The tables above follow
from angular momentum addition. The [native application comparison suite](native-application-reproduction.md)
executes this exact recipe, compares the complete spectrum with an
independent operator, and retains the input and output hashes. Native
execution evidence belongs to the workflow artifact for a particular
revision and compiler; it is separate from the analytic table above.

## Independent finite-size check

The following NumPy reference constructs each nonnegative-magnetization
sector without any spatial projection, using explicit local ladder
matrix elements. It is deliberately small and is independent of ED2's
basis ordering and cache implementation. Run with Python 3 and NumPy
(for example, with a single BLAS worker). The positive-field boundary
is taken over all higher magnetizations, not assumed from the adjacent
sector. Negative magnetization need not be included for positive fields
because the zero-field isotropic Hamiltonian is invariant under spin
reversal.

```python
from itertools import product
from math import sqrt
import numpy as np

def sector_energy(L, twice_S, n):
    caps = [twice_S, 1] * L
    states = [a for a in product(*(range(c+1) for c in caps))
              if sum(a) == n]
    index = {a: i for i, a in enumerate(states)}
    H = np.zeros((len(states), len(states)))
    for k, a in enumerate(states):
        for i in range(2*L):
            j = (i+1) % (2*L)
            H[k, k] += (caps[i]/2-a[i])*(caps[j]/2-a[j])
            for u, v in ((i, j), (j, i)):
                if a[u] > 0 and a[v] < caps[v]:
                    b = list(a)
                    b[u] -= 1
                    b[v] += 1
                    H[index[tuple(b)], k] += 0.5*sqrt(
                        a[u]*(caps[u]-a[u]+1) *
                        (a[v]+1)*(caps[v]-a[v]))
    assert np.array_equal(H, H.T)
    return np.linalg.eigvalsh(H)[0]

for L in (2, 3, 4):
    for twice_S in (1, 2, 3):
        Ms_floor = L*(twice_S+1)//2
        E = [sector_energy(L, twice_S, n)
             for n in range(Ms_floor+1)]
        hc = min((E[m]-E[L])/(L-m) for m in range(L))
        assert abs(hc-(E[L-1]-E[L])) < 1e-9
        if L == 2:
            assert abs(E[L]+twice_S+1) < 1e-12
            assert abs(hc-twice_S) < 1e-12
        print(L, twice_S/2, E[L], hc)
```

The independently evaluated upper boundaries $h_c/J$ for these small
rings are shown below, rounded to nine decimals.

| Unit cells L | S=1/2 | S=1 | S=3/2 |
| ---: | ---: | ---: | ---: |
| 2 | 1.000000000 | 2.000000000 | 3.000000000 |
| 3 | 0.684741649 | 1.825955768 | 2.873264280 |
| 4 | 0.522674345 | 1.779735897 | 2.848839475 |

All nine cases have the adjacent-sector crossing as their upper
boundary. These reference numbers are calculated by the displayed
dense NumPy code, not timing or accuracy claims for the native solver.
The uniform-spin column is a finite-size gap check, not evidence
of ferrimagnetism. Larger sizes and spins require additional numerical
work and finite-size analysis.

# Finite‑Size Behaviour

The archived illustration considered

$$
L = 2,3,\dots,8.
$$

The raw size-dependent energies are not archived with this page, so its
finite-size error cannot be independently assessed here. Recompute and
report the size dependence for the chosen spin values and tolerance.
Use $L$ as the number of unit cells and $2L$ as the site count. Store
all computed sector energies, raw and reduced dimensions, solver settings
and residuals. At each size compare the neighboring boundary with the
minimum over competing sectors, or label it as a neighboring-sector
estimate if only those energies were computed. Use sufficiently strict
energy accuracy to resolve the difference of extensive energies, and
report changes under stricter solver settings. Check sensitivity to the
finite-size fitting window and functional form; do not infer the
thermodynamic width or uncertainty from a small set of finite gaps alone.

---

# Benchmark Result

![hc_vs_S_for_web.svg](hc_vs_S_for_web.svg){ width="450" }

The archived axes use $h_c/(JS)$ versus $1/S$. The finite-ring table
above reports $h_c/J$, so divide its values by $S$ before comparing the
vertical normalization.

The original figure was presented as a comparison with DMRG and nonlinear
spin-wave calculations. The exact sources of the plotted comparison points,
raw numerical data and error estimates remain unestablished. The following
literature provides independent physical context and a target for a new
comparison, not retrospective attribution of that archived figure.

## Related literature

- E. Lieb and D. Mattis, [Ordering Energy Levels of Interacting Spin Systems](https://doi.org/10.1063/1.1724276), J. Math. Phys. **3**, 749–751 (1962).
- S. Yamamoto and T. Sakai, [Breakdown of a magnetization plateau due to anisotropy in Heisenberg mixed-spin chains](https://doi.org/10.1088/0953-8984/11/26/318), J. Phys.: Condens. Matter **11**, 5175 (1999).
- T. Sakai and S. Yamamoto, [Coexistent quantum and classical aspects of magnetization plateaux in alternating-spin chains](https://doi.org/10.1088/0953-8984/12/47/306), J. Phys.: Condens. Matter **12**, 9787 (2000).
- J. Strečka, [Breakdown of a Magnetization Plateau in Ferrimagnetic Mixed Spin-(1/2,S) Heisenberg Chains due to a Quantum Phase Transition towards the Luttinger Spin Liquid](https://doi.org/10.12693/APhysPolA.131.624), Acta Phys. Pol. A **131**, 624–626 (2017).

For the isotropic spin-(1/2,S) model the latter DMRG study reports
upper critical fields for several $S>1/2$. Match the exchange and field
units, magnetization normalization and thermodynamic-limit analysis
before comparing a new ED2 calculation to those results.

---

# Summary

This workflow uses

- heterogeneous local spins
- flexible magnetization-sector constraints
- symmetry-reduced Hilbert spaces

To turn the archived figure into a reproducible study, publish the
generated model and symmetry files, the energies in each magnetization
sector, the source revision, execution metadata, and the plotting script. The [input format](../user-guide/input-format.md),
[output guide](../user-guide/outputs.md) and
[performance methodology](benchmark-methodology.md) specify the numerical
and provenance information to retain. Do not use the archived figure as
an independent validation of new measurements without its original data.
