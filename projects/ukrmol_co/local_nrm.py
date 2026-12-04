"""Explicit finite-domain NRM state and projections, not a CO state-selection rule."""

from __future__ import annotations

import hashlib
import json
import warnings

import numpy as np
from qscat.core.nrm.ingredients import NrmIngredients, nrm_ingredients
from qscat.dvr import FemDvrEcsGrid
from qscat.exceptions import ConvergenceError

from projects.ukrmol_co.local_model import LocalCoModel, _nuclear_radius
from projects.ukrmol_co.local_representation import DOMAIN_BOHR


def _grid_fingerprint(grid: FemDvrEcsGrid) -> str:
    if not isinstance(grid, FemDvrEcsGrid) or not 2 <= grid.n <= 2048:
        raise ValueError("An electronic DVR grid with 2–2048 coefficients is required")
    if grid.spec.x_min != 0 or np.any(grid.points.real <= 0):
        raise ValueError("Electronic radial grid must start at zero with positive retained r")
    h = hashlib.sha256()
    spec = dict(
        quadrature=grid.spec.quadrature,
        x_min=float(grid.spec.x_min),
        elements=[(float(e.length), float(e.angle_deg)) for e in grid.spec.elements],
    )
    h.update(json.dumps(spec, sort_keys=True, allow_nan=False).encode())
    for array in [grid.points, grid.weights, grid.real_points, grid.hz, grid.dLp]:
        value = np.asarray(array, dtype="<c16")
        if not np.isfinite(value).all():
            raise ValueError("Nonfinite electronic grid geometry")
        h.update(str(value.shape).encode())
        h.update(value.tobytes())
    return h.hexdigest()


class LocalDiscreteState:
    """A supplied real localized DVR vector, normalized and constant in R.

    This is not an asymptotic/bound-state constructor. The label records the
    caller's state choice; construction does not qualify that physical choice.
    """

    def __init__(self, grid: FemDvrEcsGrid, coefficients, *, label: str):
        self._grid_sha256 = _grid_fingerprint(grid)
        raw = np.asarray(coefficients)
        if (
            raw.shape != (grid.n,)
            or raw.dtype.kind not in "fciu"
            or not np.isfinite(raw).all()
            or np.any(raw.imag != 0)
            or not isinstance(label, str)
            or not label.strip()
        ):
            raise ValueError("A finite real DVR coefficient vector and explicit label are required")
        d = np.array(raw.real, dtype=float, copy=True)
        forbidden = (grid.points.imag != 0) | (grid.weights.imag != 0) | (grid.weights.real <= 0)
        if np.any(d[forbidden] != 0):
            raise ValueError("State must vanish on the ECS tail and complex-weight bridge")
        scale = np.max(np.abs(d))
        if scale == 0:
            raise ValueError("The supplied state is zero")
        scaled = d / scale
        norm = np.sqrt(scaled @ scaled)
        d = scaled / norm

        # A stable real Householder basis; no electronic eigensolve or phase stripping.
        pivot = int(np.argmax(np.abs(d)))
        v = d.copy()
        v[pivot] += 1 if d[pivot] >= 0 else -1
        v /= np.linalg.norm(v)
        reflection = np.eye(grid.n) - 2 * np.outer(v, v)
        complement = np.delete(reflection, pivot, axis=1)
        d.setflags(write=False)
        complement.setflags(write=False)
        self._d = d
        self._complement = complement
        self._label = label
        self._input_scale = float(scale)
        self._scaled_input_norm = float(norm)

    def phi_d(self, R: float) -> np.ndarray:
        """Return normalized DVR coefficients, independently copied, at one real R."""
        radius = _nuclear_radius(R)
        if radius.ndim != 0:
            raise ValueError("A scalar nuclear R is required for phi_d")
        return self._d.astype(complex, copy=True)

    def complement(self) -> np.ndarray:
        """Return a copy of the real, R-independent orthonormal P-space basis."""
        return self._complement.copy()

    def check_grid(self, grid: FemDvrEcsGrid) -> None:
        """Reject a changed basis even if it has the same number of coefficients."""
        if _grid_fingerprint(grid) != self._grid_sha256:
            raise ValueError("Discrete-state electronic grid fingerprint mismatch")

    def project_electronic(self, H_el, grid: FemDvrEcsGrid) -> tuple:
        """Return h_dd, h_dP, h_PP with transpose (bilinear) contractions."""
        self.check_grid(grid)
        H = np.asarray(H_el)
        if (
            H.shape != (grid.n, grid.n)
            or H.dtype.kind not in "fciu"
            or not np.isfinite(H).all()
            or not np.allclose(H, H.T, rtol=0, atol=1e-12)
        ):
            raise ValueError("Finite complex-symmetric electronic H_el required")
        d, C = self._d, self._complement
        return complex(d @ H @ d), d @ H @ C, C.T @ H @ C

    def metadata(self) -> dict:
        """Portable state/grid provenance; no physical-state acceptance claim."""
        return dict(
            schema="co-local-discrete-state-v1",
            label=self._label,
            domain_bohr=list(DOMAIN_BOHR),
            R_independent=True,
            grid_sha256=self._grid_sha256,
            normalized_dvr_coefficients=self._d.tolist(),
            normalized_coefficients_sha256=hashlib.sha256(
                self._d.astype("<f8").tobytes()
            ).hexdigest(),
            input_scale=self._input_scale,
            scaled_input_norm=self._scaled_input_norm,
            convention="DVR coefficients sqrt(w)*phi; real support; bilinear d.T*d=1",
            physical_state_selected=False,
            asymptotic_state=False,
            limitation="Explicit caller state choice; not a qualified CO or large-R bound state",
        )


def compact_radial_state(
    grid: FemDvrEcsGrid, beta_bohr_minus2: float, cutoff_bohr: float, *, label: str
) -> LocalDiscreteState:
    """Explicit ell=1 trial u(r)=r² exp(-beta*r²) (1-r²/cutoff²)^3, r<cutoff.

    The compact cutoff is C2 and precedes electronic ECS. Parameters and label
    are caller choices, not optimized or inferred from a pole or an asymptote.
    """
    _grid_fingerprint(grid)
    for parameter in [beta_bohr_minus2, cutoff_bohr]:
        value = np.asarray(parameter)
        if value.ndim != 0 or value.dtype.kind not in "fiu" or not np.isfinite(value) or value <= 0:
            raise ValueError("Positive finite real beta and cutoff required")
    if cutoff_bohr >= grid.R0:
        raise ValueError("Compact-state cutoff must precede the electronic ECS pivot")
    r = grid.points.real
    support = (r < cutoff_bohr) & (grid.points.imag == 0) & (grid.weights.imag == 0)
    values = np.zeros(grid.n)
    with np.errstate(over="raise", invalid="raise"):
        try:
            s = r[support]
            values[support] = (
                s**2
                * np.exp(-beta_bohr_minus2 * s**2)
                * (1 - (s / cutoff_bohr) ** 2) ** 3
                * np.sqrt(grid.weights[support].real)
            )
        except FloatingPointError as error:
            raise ValueError("Unsupported compact-state scale") from error
    return LocalDiscreteState(grid, values, label=label)


def local_nrm_ingredients(
    grid: FemDvrEcsGrid, model: LocalCoModel, state: LocalDiscreteState, R_values
) -> NrmIngredients:
    """Check finite-domain/grid compatibility, then build stock NRM ingredients.

    Calling this on CO is a new numerical calculation needing its own bounded
    admission. The module/constructor never calls it implicitly.
    """
    if not isinstance(model, LocalCoModel) or not isinstance(state, LocalDiscreteState):
        raise ValueError("Shared local model and explicit local discrete state required")
    radius = _nuclear_radius(R_values)
    if radius.ndim != 1 or not radius.size or np.any(np.diff(radius) >= 0):
        raise ValueError("Nonempty strictly descending real nuclear nodes required")
    state.check_grid(grid)
    with warnings.catch_warnings():
        warnings.simplefilter("error", UserWarning)
        try:
            result = nrm_ingredients(grid, model, state, radius)
        except UserWarning as error:
            raise ConvergenceError("Local NRM ingredient warning; stopped") from error
    if not np.isfinite(result.min_overlap) or result.min_overlap < 0.5:
        raise ConvergenceError("Local NRM projected-state tracking is unresolved")
    return result
