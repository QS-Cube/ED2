# Theory and algorithms

ED2 constructs a quantum-spin Hamiltonian in a selected basis and solves its
Hermitian eigenvalue problem. The result is exact up to numerical error **for
the retained space**. A truncation that is not an invariant subspace of the
physical Hamiltonian is an approximation to the full problem.

The detailed theory is organized into four pages. Follow the section links
below for the derivations and implementation limits. The original page URL
and its section anchors are retained as a compatibility index; old deep
links lead to the corresponding entry below.

## Symmetry-adapted basis

Local spin occupations, scalar symmetry projection, representative conventions, anchored enumeration and certified point stabilizers.

- <a id="local-spins-and-occupation-basis"></a> [Local spins and occupation basis](symmetry-adapted-basis.md#local-spins-and-occupation-basis)
- <a id="spatial-symmetry-projection"></a> [Spatial symmetry projection](symmetry-adapted-basis.md#spatial-symmetry-projection)
- <a id="symmetry-adapted-basis-construction"></a> [Symmetry-adapted basis construction](symmetry-adapted-basis.md#symmetry-adapted-basis-construction)
- <a id="counting-and-labeling-the-retained-product-states"></a> [Counting and labeling the retained product states](symmetry-adapted-basis.md#counting-and-labeling-the-retained-product-states)
- <a id="orbits-characters-and-normalization"></a> [Orbits, characters and normalization](symmetry-adapted-basis.md#orbits-characters-and-normalization)
- <a id="representative-conventions"></a> [Representative conventions](symmetry-adapted-basis.md#representative-conventions)
- <a id="site-orbits-and-anchored-lexicographic-candidates"></a> [Site orbits and anchored lexicographic candidates](symmetry-adapted-basis.md#site-orbits-and-anchored-lexicographic-candidates)
- <a id="exact-canonical-image-search-with-point-stabilizers"></a> [Exact canonical-image search with point stabilizers](symmetry-adapted-basis.md#exact-canonical-image-search-with-point-stabilizers)
- <a id="capacity-and-verification-boundaries"></a> [Capacity and verification boundaries](symmetry-adapted-basis.md#capacity-and-verification-boundaries)

## Hamiltonian construction and caching

Physical interaction conventions, projected rows, ordered complex CSR, cache construction strategies and their memory costs.

- <a id="hamiltonian-conventions"></a> [Hamiltonian conventions](hamiltonian-construction.md#hamiltonian-conventions)
- <a id="matrix-storage-and-multiplication"></a> [Matrix storage and multiplication](hamiltonian-construction.md#matrix-storage-and-multiplication)
- <a id="from-local-operators-to-projected-rows"></a> [From local operators to projected rows](hamiltonian-construction.md#from-local-operators-to-projected-rows)
- <a id="padded-row-capacity-and-partial-caching"></a> [Padded row capacity and partial caching](hamiltonian-construction.md#padded-row-capacity-and-partial-caching)
- <a id="ordered-complex-csr-representation"></a> [Ordered complex CSR representation](hamiltonian-construction.md#ordered-complex-csr-representation)
- <a id="construction-strategies-and-memory-accounting"></a> [Construction strategies and memory accounting](hamiltonian-construction.md#construction-strategies-and-memory-accounting)
- <a id="work-and-numerical-equivalence"></a> [Work and numerical equivalence](hamiltonian-construction.md#work-and-numerical-equivalence)

## Lanczos and thick-restart solvers

Krylov recurrence, Ritz pairs, conventional and thick-restart Lanczos, convergence, breakdown, residuals and solver capacity.

- <a id="iterative-solvers-and-their-limits"></a> [Iterative solvers and their limits](iterative-solvers.md#iterative-solvers-and-their-limits)
- <a id="lanczos-recurrence-and-ritz-pairs"></a> [Lanczos recurrence and Ritz pairs](iterative-solvers.md#lanczos-recurrence-and-ritz-pairs)
- <a id="conventional-lanczos-alg1"></a> [Conventional Lanczos: ALG=1](iterative-solvers.md#conventional-lanczos-alg1)
- <a id="thick-restart-lanczos-alg2"></a> [Thick-restart Lanczos: ALG=2](iterative-solvers.md#thick-restart-lanczos-alg2)
- <a id="stopping-criteria-residuals-and-energy-shifts"></a> [Stopping criteria, residuals and energy shifts](iterative-solvers.md#stopping-criteria-residuals-and-energy-shifts)
- <a id="krylov-closure-and-finite-precision-safeguards"></a> [Krylov closure and finite-precision safeguards](iterative-solvers.md#krylov-closure-and-finite-precision-safeguards)
- <a id="vector-storage-and-single-node-capacity"></a> [Vector storage and single-node capacity](iterative-solvers.md#vector-storage-and-single-node-capacity)
- <a id="background-references"></a> [Background references](iterative-solvers.md#background-references)

## Numerical validation and reproducibility

Independent checks of spaces and operators, residuals and truncation, degenerate subspaces, floating-point equivalence and reproducible measurements.

- <a id="openmp-and-numerical-reproducibility"></a> [OpenMP and numerical reproducibility](numerical-reproducibility.md#openmp-and-numerical-reproducibility)
- <a id="validate-the-space-and-operator-before-the-eigensolve"></a> [Validate the space and operator before the eigensolve](numerical-reproducibility.md#validate-the-space-and-operator-before-the-eigensolve)
- <a id="normalization-residuals-and-truncation"></a> [Normalization, residuals and truncation](numerical-reproducibility.md#normalization-residuals-and-truncation)
- <a id="comparing-wavefunctions-and-degenerate-eigenspaces"></a> [Comparing wavefunctions and degenerate eigenspaces](numerical-reproducibility.md#comparing-wavefunctions-and-degenerate-eigenspaces)
- <a id="mathematical-agreement-versus-bitwise-identity"></a> [Mathematical agreement versus bitwise identity](numerical-reproducibility.md#mathematical-agreement-versus-bitwise-identity)
- <a id="openmp-compiler-and-library-effects"></a> [OpenMP, compiler and library effects](numerical-reproducibility.md#openmp-compiler-and-library-effects)
- <a id="validation-layers-and-evidence-scope"></a> [Validation layers and evidence scope](numerical-reproducibility.md#validation-layers-and-evidence-scope)
- <a id="reproducible-calculations-and-performance-comparisons"></a> [Reproducible calculations and performance comparisons](numerical-reproducibility.md#reproducible-calculations-and-performance-comparisons)
