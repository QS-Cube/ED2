# Lanczos and thick-restart solvers

[Theory and algorithms overview](algorithms.md) · [Symmetry-adapted basis](symmetry-adapted-basis.md) · [Hamiltonian construction and caching](hamiltonian-construction.md) · [Numerical validation and reproducibility](numerical-reproducibility.md)

## Iterative solvers and their limits

The following eigenproblem is defined in the retained symmetry-adapted
space of dimension $D$. Write $H$ for its complex Hermitian matrix.
All eigenvalues and convergence diagnostics refer to this space.
A converged eigensolve in a truncated space does not establish convergence
with respect to that truncation.

### Lanczos recurrence and Ritz pairs

Starting with a normalized vector $q_1$, Lanczos constructs the Krylov
space $\mathcal K_m(H,q_1)=\operatorname{span}\{q_1,Hq_1,\ldots,H^{m-1}q_1\}$.
In exact arithmetic, set $q_0=0$, $\beta_0=0$ and iterate

$$
\begin{aligned}
\alpha_j &= q_j^\dagger Hq_j,\\
w_j &= Hq_j-\alpha_jq_j-\beta_{j-1}q_{j-1},\\
\beta_j &= \|w_j\|_2,\qquad q_{j+1}=w_j/\beta_j .
\end{aligned}
$$

The last normalization requires a nonzero $\beta_j$. For an orthonormal
Krylov basis $Q_m=[q_1,\ldots,q_m]$, the real symmetric tridiagonal
matrix $T_m=Q_m^\dagger H Q_m$ has diagonal $\alpha_j$ and adjacent
off-diagonals $\beta_j$. The Lanczos relation is

$$
HQ_m=Q_mT_m+\beta_mq_{m+1}e_m^{\mathsf T},
$$

where $e_m$ is the last coordinate vector. An eigenpair
$T_my=\theta y$ gives the Ritz vector $u=Q_my$ and, for normalized $y$,

$$
\|Hu-\theta u\|_2=\beta_m|e_m^{\mathsf T}y|.
$$

This identity is exact for the ideal recurrence. In finite precision,
loss of orthogonality and errors in the recurrence can affect the
estimate; ED2 explicitly applies $H$ to returned eigenvectors to
evaluate their residuals.

### Conventional Lanczos: ALG=1

The conventional implementation seeks one lowest eigenpair. It stores
three work vectors for the recurrence, the starting/result vector,
and the scalar Lanczos coefficients. It periodically diagonalizes the
projected tridiagonal problem using LAPACK `DSTEVX`, selecting its
lowest eigenvalue and eigenvector. After the stopping decision, it
replays the recurrence from the saved starting vector and accumulates
the Ritz vector. This avoids storing all $m$ Krylov basis vectors,
at the cost of repeating Hamiltonian actions. The implementation does
not perform full reorthogonalization.

For a fresh successful solve with $m$ completed recurrence steps, the
initial pass uses $m$ Hamiltonian actions and the reconstruction uses
$m-1$. Two additional actions compute the final energy and $H^2$
diagnostics. Thus this solver call uses $2m+1$ actions, including its
final diagnostics but excluding subsequent observable calculations
or checkpoint-only runs. The printed Lanczos step count is $m$, not
this total action count.

Energy-change checks use `minitr`, `itrint` and `maxitr` as described
in the [input reference](../user-guide/input-format.md#input_lancz-alg1).
The first Ritz estimate has no preceding Ritz estimate, and cannot
alone satisfy the usual energy-change convergence test.

### Thick-restart Lanczos: ALG=2

The thick-restart method retains a chosen set of Ritz vectors between
cycles instead of starting a completely new single-vector Krylov space.
Use $m=\mathtt{NOM}$ for the subspace size, $k=\mathtt{NOK}$ for the
number of retained Ritz vectors, and $s=\mathtt{NOE}$ for the number
of reported eigenpairs. The input routine enforces $1\le s\le k$,
raises $m$ to at least $2k$, and requires the resulting $m\le D$.

In exact arithmetic, let $Y_k$ collect $k$ selected orthonormal
eigenvectors of $T_m$, with eigenvalues in the diagonal matrix
$\Theta_k$. The retained Ritz vectors $U_k=Q_mY_k$ satisfy

$$
HU_k=U_k\Theta_k+q_{m+1}b^\dagger,\qquad
b^\dagger=\beta_m e_m^{\mathsf T}Y_k .
$$

The row $b^\dagger$ contains the couplings to the continuation direction.
For the restarted basis $[U_k,q_{m+1}]$, the first projected block is

$$
\begin{pmatrix}
\Theta_k & b\\
b^\dagger & \alpha_{k+1}
\end{pmatrix}.
$$

Subsequent Lanczos directions expand the trailing part of the
projected matrix until the subspace again has size $m$. This explains
the arrowhead-plus-tridiagonal structure constructed by ED2.

ED2 first obtains the initial Ritz vectors from `DSTEVX`. At each
restart it retains the $k$ lowest Ritz vectors using a matrix
multiplication (`ZGEMM`) and copies them back into the basis.
The restart projected Hermitian problem is solved using `ZHEEVR`.
The implementation orthogonalizes newly generated directions against
earlier basis vectors with a sequential inner-product/subtraction
sweep. This is not the adaptive partial reorthogonalization strategy
described in all variants of thick-restart Lanczos, nor a guarantee
of perfect orthogonality in finite precision.

The maximum relative change is evaluated over all $k$ retained
energies, not just the $s$ reported states. Two consecutive checks
below the tolerance are required. The first check uses the initial
diagonal-coefficient buffer after `DSTEVX` returns, not a previous
set of Ritz values. Ordinarily that buffer contains the initial
Lanczos diagonal coefficients; the
[LAPACK interface](https://www.netlib.org/lapack/explore-html/d1/d75/group__stevx_ga53408462a0d71d3e0979fec97e575e1c.html)
permits rescaling this input/output array for extreme matrix scales.
Later checks compare against the previous retained Ritz energies.
This is the implemented convergence policy, not a residual-based test.

For a fresh successful run with $t$ iterations of the restart loop
(the value logged as `tritr` when convergence is reached), the
initial construction uses $m$ Hamiltonian actions. Each of the
$t-1$ continuation cycles adds $m-k$ actions, and final diagnostics
add $s$. Hence the count inside this solver call is

$$
N_H=m+(t-1)(m-k)+s .
$$

This excludes other phases of the application. The existing printed
`total lanczos step` value is $tm$, not this action count. Restart
multiplications, orthogonalization and projected solves are additional
work, so action counts alone do not determine elapsed time.

### Stopping criteria, residuals and energy shifts

Both iterative methods use random initial vectors without a
user-facing seed in the public NAMELIST. For successive Ritz values
$E_{\rm old}$ and $E_{\rm new}$ the usual relative-change metric is

$$
\delta_E=
\frac{|E_{\rm new}-E_{\rm old}|}
{\max(|E_{\rm new}|,|E_{\rm old}|,\operatorname{tiny})},
$$

where the denominator floor is the implementation's double-precision
`tiny(1d0)`. The tolerance `lnc_ene_conv` applies to this metric,
not to the absolute residual norm. A successful exit is not a
certificate that the returned state is the global lowest state in
a different symmetry sector, or even that the start vector had
adequate overlap with every desired eigenspace in this sector.

For a normalized reported vector $u$ with energy estimate $E$, assess

$$
\rho=\|Hu-Eu\|_2 .
$$

For a Hermitian matrix, $\min_{\lambda\in\sigma(H)}|\lambda-E|\le\rho$.
If the desired eigenvalue or cluster is isolated, and every eigenvalue
outside it is separated from $E$ by at least $\gamma>0$, then the
norm of the component of $u$ outside that spectral subspace is
bounded by $\rho/\gamma$. These statements follow by expanding $u$
in an exact orthonormal eigenbasis. They do not identify the desired
eigenvalue without additional information. In a degenerate eigenspace,
compare the subspace or appropriate observables rather than arbitrary
individual eigenvector components.

For the Rayleigh quotient $\bar E=u^\dagger Hu$, the variance obeys

$$
\|(H-\bar E I)u\|_2^2=u^\dagger H^2u-\bar E^2.
$$

The conventional Lanczos code also prints the dimensionless diagnostic
$|1-\bar E^2/\langle H^2\rangle|$ when its denominator is nonzero.
It is neither $\rho$ nor a shift-invariant accuracy measure.

In exact arithmetic $H'=H+cI$ leaves eigenvectors and Krylov spaces
unchanged, shifts Ritz values by $c$, and preserves the residual
when the energy estimate is shifted consistently. The relative
energy-change denominator, however, changes. A large constant offset
can make the energy-change test deceptively small; near zero energy
it can be overly restrictive. Interpret the explicit residual
against the physically relevant energy scale and accuracy.

### Krylov closure and finite-precision safeguards

An exact zero recurrence coefficient can indicate closure of the
Krylov space reached by the start vector. It does not imply that
the space contains every eigenspace of $H$.

In conventional Lanczos, the development source first tests for a
small recurrence norm relative to $\|Hq_j\|_2$ using
$32\epsilon_{\rm mach}$, with a positive floor. For a positive
near-breakdown norm before the full dimension is reached, it also
requires a small norm relative to the observed centered scale

$$
\max\left(\max_{\ell\le j}|\alpha_\ell-\alpha_1|,
          \max_{\ell<j}\beta_\ell\right).
$$

At the first step there is no such observed variation. An unresolved
positive first-step norm therefore causes a nonzero error exit
rather than being silently treated as a closed subspace. Exact
zero breakdown and reaching the full projected dimension retain
their normal completion paths. Even a scalar Hamiltonian can trigger
the positive near-breakdown guard through roundoff. These safeguards
address a specific false-closure mode; they do not provide a general
shift-invariant convergence criterion.

The current thick-restart implementation rejects a numerically
vanishing next Krylov direction before normalization. It does not
construct independent additional directions to span a degenerate
invariant space, and can reject even exact closure when a continuation
direction is required. Use dense `ALG=3` as an independent reference
when the matrix fits in memory. Exhausting either iterative solver's
configured iteration/restart limit without a permitted convergence
or completion condition produces a nonzero error exit. Consult the
[output guide](../user-guide/outputs.md#standard-output-and-convergence)
for diagnostic definitions.

### Vector storage and single-node capacity

Let $b_v=16$ bytes per complex double-precision vector element in the
documented build. The principal solver allocations (excluding basis,
Hamiltonian cache, model tables and other workspaces) are:

| Solver | Main simultaneously live large arrays | Principal payload |
| --- | --- | ---: |
| Conventional Lanczos | Three recurrence vectors and one caller-owned starting/result vector | $4b_v D$ |
| Thick-restart Lanczos | `psi(D,NOM+1)` and `Qk(D,NOK)` | $b_vD(m+1+k)$ |
| Dense Hermitian diagonalization | Input matrix and output eigenvector matrix | $2b_v D^2$ |

The two final diagnostic vectors for conventional Lanczos are allocated
after the three recurrence vectors are released; with the result
vector, this phase uses three rather than four large vectors. The
scalar/projected work arrays are additional and depend on iteration
limits and subspace size. In thick-restart Lanczos, the initial
projected arrays include a real $m\times m$ coefficient matrix and
two complex $m\times m$ matrices, contributing $40m^2$ bytes in
addition to the large vectors. Later LAPACK work arrays depend on
workspace queries. Reducing `NOE` alone does not reduce the allocated
Krylov basis unless the chosen `NOK` or `NOM` also changes.

Dense `ALG=3` explicitly builds the Hermitian matrix and calls
`ZHEEVR`. Its two full complex arrays require $32D^2$ bytes before
eigenvalues and LAPACK workspace; this is not a sparse method.

In the int64 raw-rank/int32 reduced-index development layout, the
resident representative rank and normalization arrays alone take
$16D$ bytes. For a full CSR iterative solve, a useful principal
payload estimate is therefore

$$
M_{\rm principal}=16D+8(D+1)+20E+M_{\rm vectors},
$$

where $E$ is the number of retained ordered records, not the number
of distinct nonzero elements. This does not include all live arrays
or guarantee a successful allocation. Check the actual version's
integer bounds, solver workspaces, memory and backend contracts in
the [integer-kind notes](../development/integer-kinds.md) and
[capacity preflight](../development/presto-capacity.md).

In particular, the signed 32-bit endpoint $D=2^{31}-1$ corresponds
to almost 32 GiB per complex vector, and almost 160 GiB for the
resident rank/normalization pair and four Lanczos vectors alone.
These two numbers are payload calculations. The separate
[single-node capacity record](../vp/single-node-capacity.md)
documents an actual endpoint solve for a simple diagonal Hamiltonian,
with its measured memory, source revision and validation scope.
It does not establish an interacting-model solve at that dimension.
A 64-bit raw rank or CSR offset does
not imply that a vector of raw dimension is allocated. The actual
feasible reduced dimension is constrained by the selected algorithm
and available memory even when indices and library arguments fit.

### Background references

The implementation-specific action counts, stopping rules and allocation
descriptions above refer to the capacity-enabled source:
[`lanczos.f90`](https://github.com/ueda1984/ED2/blob/e50f13767778321644d02a63782eb6d5d1ab4ed5/source/lanczos.f90)
and [`eigen_solver.f90`](https://github.com/ueda1984/ED2/blob/e50f13767778321644d02a63782eb6d5d1ab4ed5/source/eigen_solver.f90).
They are properties of these routines and are not inferred from the
general algorithm references below.

- C. Lanczos, [An iteration method for the solution of the eigenvalue
  problem of linear differential and integral operators](https://doi.org/10.6028/jres.045.026),
  *Journal of Research of the National Bureau of Standards* **45**,
  255–282 (1950).
- K. Wu and H. Simon, [Thick-restart Lanczos method for large symmetric
  eigenvalue problems](https://doi.org/10.1137/S0895479898334605),
  *SIAM Journal on Matrix Analysis and Applications* **22**,
  602–616 (2000).

The formulas describe the underlying algorithms; the current ED2
implementation, its particular stopping policy and its numerical
qualification must be assessed separately from these references.
