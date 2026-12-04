# Finite-domain discrete-state projection for the local CO model

The shared local surface does not provide an asymptotic anion state. This
project-level construction accepts an **explicitly supplied**, R-independent
localized state on the electronic DVR basis. It is not automatically a bound
eigenstate, a Gamow vector, a physical CO doorway or the large-R choice used by
the stock asymptotic constructor. No vector or cutoff is selected from validation
data, and R=2.5 is never relabelled an asymptote.

## Coefficients and domain

`LocalDiscreteState(grid, coefficients, label=...)` consumes DVR **coefficients**
`d_i=sqrt(w_i) phi(r_i)`, not unweighted function values. The supplied vector must
be finite and real-valued, nonzero, and exactly zero wherever electronic points
or quadrature weights have an imaginary component. In particular, a real ECS
pivot can have a complex bridge weight; localization checks the weight too.
Nothing is clipped or truncated to make an invalid vector pass.

Only its overall normalization changes: `d.T @ d=1`. All supported components
are real, so this bilinear norm also agrees with the ordinary positive norm
there. The normalization is scaled to avoid overflow/underflow; an arbitrary
complex Gamow phase is not stripped to create a real state. Input sign is
preserved. The state is constant in R and only defined on real1.9–2.5bohr.

The constructor fingerprints the actual grid specification/points/weights and
kinetic geometry. `check_grid` rejects same-sized but different grids. Returned
states/complement arrays are copies; caller mutation cannot change the stored
projector. The grid fingerprint is rechecked by the local ingredient wrapper.

## Constant complement and projection

For normalized real d, use a real Householder reflection to obtain an
orthonormal complement C:

    Q = d d.T,       P = I - Q = C C.T,
    C.T C = I,      C.T d = 0.

Choosing the largest-magnitude component as the Householder pivot avoids
subtractive cancellation. The complement is constant in R, just like d, so this
basis transformation itself introduces no nuclear derivative couplings.

`state.project_electronic(H_el, grid)` returns the electronic coefficient-space
blocks

    h_dd = d.T H_el d,
    h_dP = d.T H_el C,
    h_PP = C.T H_el C.

`H_el` excludes V0, as in the shared adapter/NRM builder. It must be finite and
complex symmetric; all contractions use transpose, not Hermitian conjugation.
The nuclear Q-space block subsequently includes `T_R + V0 + h_dd`.
Projector algebra, not a physical state-selection rule, justifies these blocks.

For a complete finite 2D matrix, let S=[d,C] and transform with `S ⊗ I_R`
(electronic coordinate first, nuclear coordinate fastest). The exact finite
Schur self-energy is

    F_exact(E) = H_QP solve(E I - H_PP, H_PQ).

For a source with both components, the reduced right-hand side is
`b_Q + H_QP solve(E I-H_PP,b_P)`. Comparing its Q response against direct inversion
of the full finite matrix independently tests the projection and source
conventions. This identity does not require an asymptote, a fitted width or a
new physical CO eigensolve.

## Connection to the existing NRM implementation

`local_nrm_ingredients(grid, model, state, R_values)` checks the grid and finite
real domain before calling the existing `nrm_ingredients`. Nodes must be strictly
descending. Weak state tracking is a hard stop in this wrapper, not a warning
silently treated as qualified ingredients. No kernel/state-sum approximation,
normalization tolerance or existing library gate is changed.

Generated tests compare the stock NRM state-sum kernel with the direct complete
Schur block **in the R-independent electronic-Hamiltonian case**, where no
R-dependent complement-eigenvector transport is omitted. That establishes a
useful narrow integration benchmark. It does **not** establish exactness of the
state-sum kernel for a general R-dependent CO Hamiltonian: the exact full-
complement Schur operator and a tracked per-mode kernel must not be conflated.

## Qualification and next boundary

`compact_radial_state(grid, beta_bohr_minus2, cutoff_bohr, label=...)`
provides an explicitly parameterized ell=1 trial profile
`u(r)=r² exp(-beta*r²) (1-r²/cutoff²)^3` for r<cutoff, zero otherwise.
It converts function values to DVR coefficients before normalization.
The profile is regular at the origin and C2 at its compact cutoff, which must
precede electronic ECS. Neither beta nor cutoff is optimized by the constructor.
An explicitly selected harmonic-core prototype may set beta=sqrt(lambda*alpha/2)
at a declared development anchor: expanding the Gaussian core gives an oscillator
frequency sqrt(2*lambda*alpha) at electronic mass1. This is a trial-state scale,
not a bound-state energy, an asymptotic state or physical validation.

Analytic projector identities, a complex-symmetric full-matrix response
differential, and a generated constant-electronic NRM integration test qualify
this construction. Small generated spectra are tests, not CO electronic data.
The supplied-state label/provenance and coefficients must travel with any later
experiment. Construction alone does not set `NRM ingredients ready` on the
delivered model or select a CO discrete state.

Any CO pilot must prospectively choose/justify its localized input state and grid
using permitted development information, then test ingredient/tracking and
projection/kernel sensitivity under a bounded numerical owner. An electronic-order
sequence alone does not qualify nuclear resolution, electronic extent/angle,
state sensitivity or a scattering source/background. In particular, a trial
expectation Vd need not be near V0+Er; small same-box response differences do not
make it a physical doorway. No ingredient solve, coupling curve, physical
prediction, protected-data read, asymptotic extension or new quantum allocation
is released by this module.
