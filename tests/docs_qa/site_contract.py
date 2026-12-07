"""Stable documentation contracts shared by static and rendered-site checks."""

THEORY_SECTIONS = {
    "symmetry-adapted-basis": [
        "local-spins-and-occupation-basis",
        "spatial-symmetry-projection",
        "symmetry-adapted-basis-construction",
        "counting-and-labeling-the-retained-product-states",
        "orbits-characters-and-normalization",
        "representative-conventions",
        "site-orbits-and-anchored-lexicographic-candidates",
        "exact-canonical-image-search-with-point-stabilizers",
        "capacity-and-verification-boundaries",
    ],
    "hamiltonian-construction": [
        "hamiltonian-conventions",
        "matrix-storage-and-multiplication",
        "from-local-operators-to-projected-rows",
        "padded-row-capacity-and-partial-caching",
        "ordered-complex-csr-representation",
        "construction-strategies-and-memory-accounting",
        "work-and-numerical-equivalence",
    ],
    "iterative-solvers": [
        "iterative-solvers-and-their-limits",
        "lanczos-recurrence-and-ritz-pairs",
        "conventional-lanczos-alg1",
        "thick-restart-lanczos-alg2",
        "stopping-criteria-residuals-and-energy-shifts",
        "krylov-closure-and-finite-precision-safeguards",
        "vector-storage-and-single-node-capacity",
        "background-references",
    ],
    "numerical-reproducibility": [
        "openmp-and-numerical-reproducibility",
        "validate-the-space-and-operator-before-the-eigensolve",
        "normalization-residuals-and-truncation",
        "comparing-wavefunctions-and-degenerate-eigenspaces",
        "mathematical-agreement-versus-bitwise-identity",
        "openmp-compiler-and-library-effects",
        "validation-layers-and-evidence-scope",
        "reproducible-calculations-and-performance-comparisons",
    ],
}

DISPLAY_MINIMA = {
    "symmetry-adapted-basis": 7,
    "hamiltonian-construction": 8,
    "iterative-solvers": 11,
    "numerical-reproducibility": 8,
}

APPLICATION_PAGES = (
    "vp/mixed_spin_plateau/index.html",
    "vp/symmetry_breaking_response/index.html",
)

REQUIRED_PAGES = tuple(
    "theory/{}/index.html".format(name) for name in THEORY_SECTIONS
) + APPLICATION_PAGES + (
    "theory/algorithms/index.html",
    "user-guide/performance-and-memory/index.html",
    "examples/optimization-tips/index.html",
)
