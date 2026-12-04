"""Generated finite-domain projection and direct full-matrix differentials."""

import numpy as np
import pytest
from qscat.core.nrm.discrete_state import electronic_hamiltonian
from qscat.core.nrm.nonlocal_potential import nonlocal_operator
from qscat.dvr import ElementSpec, FemDvrEcsGrid, GridSpec, kinetic
from qscat.exceptions import ConvergenceError

from projects.ukrmol_co import local_nrm as local
from projects.ukrmol_co.local_model import LocalCoModel
from projects.ukrmol_co.local_representation import LocalRepresentation


def electronic_grid(length=2.0):
    return FemDvrEcsGrid(
        GridSpec(quadrature=4, elements=[ElementSpec(length), ElementSpec(1.0, 25)])
    )


@pytest.fixture
def state():
    grid = electronic_grid()
    d = np.zeros(grid.n)
    d[:2] = [2, -0.5]
    return grid, local.LocalDiscreteState(grid, d, label="generated localized state")


def test_real_normalization_projectors_and_constant_state(state):
    grid, dstate = state
    d, C = dstate.phi_d(2.2), dstate.complement()
    np.testing.assert_allclose(d @ d, 1, rtol=0, atol=1e-14)
    np.testing.assert_allclose(C.T @ C, np.eye(grid.n - 1), rtol=0, atol=1e-14)
    np.testing.assert_allclose(C.T @ d, 0, rtol=0, atol=1e-14)
    np.testing.assert_allclose(C @ C.T, np.eye(grid.n) - np.outer(d, d), rtol=0, atol=1e-14)
    np.testing.assert_allclose(dstate.phi_d(1.9), dstate.phi_d(2.5), rtol=0, atol=0)
    d[:] = 0
    C[:] = 0
    assert np.linalg.norm(dstate.phi_d(2.2)) > 0.9
    assert np.linalg.norm(dstate.complement()) > 0.9
    assert dstate.metadata()["physical_state_selected"] is False


@pytest.mark.parametrize("scale", [1e-300, -1e-300, 1e300, -1e300])
def test_normalization_is_stable_and_preserves_input_sign(scale):
    grid = electronic_grid()
    d = np.zeros(grid.n)
    d[0] = scale
    state = local.LocalDiscreteState(grid, d, label="generated extreme scale")
    np.testing.assert_allclose(state.phi_d(2.2)[0], np.sign(scale), rtol=0, atol=0)


@pytest.mark.parametrize("kind", ["zero", "wrong_size", "complex", "tail", "bridge", "nan", "bool"])
def test_rejects_nonreal_nonlocalized_and_malformed_inputs(kind):
    grid = electronic_grid()
    d = np.zeros(grid.n, dtype=complex)
    d[0] = 1
    if kind == "zero":
        d[:] = 0
    if kind == "wrong_size":
        d = d[:-1]
    if kind == "complex":
        d[0] = 1 + 1e-300j
    if kind == "tail":
        d[-1] = 1e-300
    if kind == "bridge":
        d[np.flatnonzero(grid.weights.imag != 0)[0]] = 0.1
    if kind == "nan":
        d[0] = np.nan
    if kind == "bool":
        d = np.ones(grid.n, dtype=bool)
    with pytest.raises(ValueError):
        local.LocalDiscreteState(grid, d, label="generated bad vector")


@pytest.mark.parametrize("R", [1.89, 2.51, 2.2 + 1e-300j, np.nan, True, [2.2, 2.3]])
def test_state_does_not_extrapolate_or_accept_array_R(state, R):
    with pytest.raises(ValueError):
        state[1].phi_d(R)


def test_same_size_different_grid_rejected(state):
    grid, dstate = state
    other = electronic_grid(2.1)
    assert other.n == grid.n
    with pytest.raises(ValueError, match="grid"):
        dstate.check_grid(other)
    with pytest.raises(ValueError, match="grid"):
        dstate.project_electronic(np.eye(grid.n), other)


def test_complex_symmetric_projection_and_complete_schur_response(state, record_property):
    grid, dstate = state
    d, C = dstate.phi_d(2.2), dstate.complement()
    rng = np.random.default_rng(42)
    raw = rng.normal(size=(grid.n, grid.n)) + 0.1j * rng.normal(size=(grid.n, grid.n))
    H0 = (raw + raw.T) / 2
    H1 = np.diag(np.linspace(-0.2, 0.4, grid.n))
    nR = 3
    T = np.array([[2, -1, 0], [-1, 2, -1], [0, -1, 2]], dtype=float) / 10
    H = np.kron(H0, np.eye(nR)) + np.kron(H1, np.diag([0.1, 0.4, 0.9])) + np.kron(np.eye(grid.n), T)
    S = np.kron(np.column_stack([d, C]), np.eye(nR))
    projected = S.T @ H @ S
    hdd, hdp, hpp = dstate.project_electronic(H0, grid)
    np.testing.assert_allclose(hdd, d @ H0 @ d, rtol=0, atol=1e-13)
    np.testing.assert_allclose(hdp, d @ H0 @ C, rtol=0, atol=1e-13)
    np.testing.assert_allclose(hpp, C.T @ H0 @ C, rtol=0, atol=1e-13)
    dd1, dp1, pp1 = dstate.project_electronic(H1, grid)
    np.testing.assert_allclose(
        projected[:nR, :nR],
        hdd * np.eye(nR) + dd1 * np.diag([0.1, 0.4, 0.9]) + T,
        rtol=0,
        atol=1e-13,
    )
    np.testing.assert_allclose(
        projected[:nR, nR:],
        np.kron(hdp[None, :], np.eye(nR)) + np.kron(dp1[None, :], np.diag([0.1, 0.4, 0.9])),
        rtol=0,
        atol=1e-13,
    )
    np.testing.assert_allclose(
        projected[nR:, nR:],
        np.kron(hpp, np.eye(nR))
        + np.kron(pp1, np.diag([0.1, 0.4, 0.9]))
        + np.kron(np.eye(grid.n - 1), T),
        rtol=0,
        atol=1e-13,
    )
    energy = 0.3 + 0.7j
    source = rng.normal(size=grid.n * nR) + 1j * rng.normal(size=grid.n * nR)
    b = S.T @ source
    Q, P = projected[:nR, :nR], projected[nR:, nR:]
    QP, PQ = projected[:nR, nR:], projected[nR:, :nR]
    A = energy * np.eye(len(P)) - P
    F = QP @ np.linalg.solve(A, PQ)
    reduced = np.linalg.solve(energy * np.eye(nR) - Q - F, b[:nR] + QP @ np.linalg.solve(A, b[nR:]))
    full = S.T @ np.linalg.solve(energy * np.eye(len(H)) - H, source)
    np.testing.assert_allclose(reduced, full[:nR], rtol=1e-12, atol=1e-12)
    record_property("max_absolute_schur_response_error", float(np.max(abs(reduced - full[:nR]))))
    with pytest.raises(ValueError, match="symmetric"):
        dstate.project_electronic(H0 + np.diag(np.ones(grid.n - 1), 1), grid)


def generated_constant_model():
    curve = LocalRepresentation(
        [0.07, 0, 0, 0, 0, 0, 0],
        [1.9, 2.1, 2.3, 2.5],
        [[0, 0, 0]] * 3 + [[0.1] * 3],
        [[0, 0, 0]] * 3 + [[-4] * 3],
    )
    return LocalCoModel(
        curve, [np.log(0.5), 0, 0, np.log(0.4), 0, 0], mu=12000, mass_label="generated test mass"
    )


def test_stock_nrm_kernel_matches_full_complement_for_constant_electronic_case(
    state, record_property
):
    grid, dstate = state
    model = generated_constant_model()
    nuclear = FemDvrEcsGrid(
        GridSpec(quadrature=4, x_min=1.9, elements=[ElementSpec(0.3), ElementSpec(0.3)])
    )
    R = nuclear.real_points[::-1]
    ing = local.local_nrm_ingredients(grid, model, dstate, R)
    H_el = electronic_hamiltonian(grid, model, 2.2)
    hdd, hdp, hpp = dstate.project_electronic(H_el, grid)
    nR = nuclear.n
    T = kinetic(nuclear, model.mu) + np.diag(model.v0(nuclear.points))
    PP = np.kron(hpp, np.eye(nR)) + np.kron(np.eye(grid.n - 1), T)
    QP = np.kron(hdp[None, :], np.eye(nR))
    energy = 0.3
    exact = QP @ np.linalg.solve(energy * np.eye(len(PP)) - PP, QP.T)
    actual = nonlocal_operator(ing, nuclear, model, energy)
    np.testing.assert_allclose(actual, exact, rtol=1e-11, atol=1e-11)
    record_property("max_absolute_generated_NRM_kernel_error", float(np.max(abs(actual - exact))))
    np.testing.assert_allclose(ing.v_d_discrete, 0.07 + hdd, rtol=0, atol=1e-12)
    assert ing.min_overlap > 0.99


def test_ingredient_wrapper_stops_before_backend_on_bad_grid_or_R(state, monkeypatch):
    grid, dstate = state
    monkeypatch.setattr(local, "nrm_ingredients", lambda *a, **k: pytest.fail("backend reached"))
    for bad_R in [[2.2, 2.3], [2.5, 1.8], [2.2 + 1e-300j], [], [True]]:
        with pytest.raises(ValueError):
            local.local_nrm_ingredients(grid, generated_constant_model(), dstate, bad_R)
    with pytest.raises(ValueError):
        local.local_nrm_ingredients(
            electronic_grid(2.1), generated_constant_model(), dstate, [2.3, 2.2]
        )


@pytest.mark.parametrize("label", ["", " ", None, True])
def test_state_label_is_required(state, label):
    grid, dstate = state
    with pytest.raises(ValueError):
        local.LocalDiscreteState(grid, dstate.phi_d(2.2), label=label)


def test_overall_real_sign_does_not_change_projectors(state):
    grid, plus = state
    minus = local.LocalDiscreteState(grid, -plus.phi_d(2.2), label="generated opposite sign")
    np.testing.assert_allclose(minus.phi_d(2.2), -plus.phi_d(2.2), rtol=0, atol=1e-14)
    np.testing.assert_allclose(minus.complement(), plus.complement(), rtol=0, atol=1e-14)


def test_mutated_grid_geometry_is_detected(state):
    grid, dstate = state
    grid.weights[0] *= 1.01
    with pytest.raises(ValueError, match="grid"):
        dstate.check_grid(grid)


@pytest.mark.parametrize("bad_overlap", [0.1, np.nan])
def test_wrapper_rejects_unqualified_tracking_without_warning(state, monkeypatch, bad_overlap):
    from types import SimpleNamespace

    grid, dstate = state
    monkeypatch.setattr(
        local, "nrm_ingredients", lambda *a, **k: SimpleNamespace(min_overlap=bad_overlap)
    )
    with pytest.raises(ConvergenceError):
        local.local_nrm_ingredients(grid, generated_constant_model(), dstate, [2.3, 2.2])


def test_wrapper_promotes_tracking_warning_to_a_stop(state, monkeypatch):
    import warnings

    grid, dstate = state

    def warning(*a, **k):
        warnings.warn("generated tracking failure", UserWarning, stacklevel=2)

    monkeypatch.setattr(local, "nrm_ingredients", warning)
    with pytest.raises(ConvergenceError):
        local.local_nrm_ingredients(grid, generated_constant_model(), dstate, [2.3, 2.2])


def test_compact_packet_matches_weighted_analytic_profile():
    grid = electronic_grid()
    state = local.compact_radial_state(grid, 0.7, 1.8, label="generated compact profile")
    r = grid.points.real
    expected = np.zeros(grid.n)
    mask = (r < 1.8) & (grid.points.imag == 0) & (grid.weights.imag == 0)
    expected[mask] = (
        r[mask] ** 2
        * np.exp(-0.7 * r[mask] ** 2)
        * (1 - r[mask] ** 2 / 1.8**2) ** 3
        * np.sqrt(grid.weights[mask].real)
    )
    expected /= np.linalg.norm(expected)
    np.testing.assert_allclose(state.phi_d(2.2), expected, rtol=1e-14, atol=1e-14)
    assert np.all(state.phi_d(2.2)[~mask] == 0)


@pytest.mark.parametrize(
    "beta,cutoff",
    [
        (0, 1.8),
        (-1, 1.8),
        (True, 1.8),
        (np.nan, 1.8),
        (0.7, 2.0),
        (0.7, 2.1),
        (0.7, 0),
        (0.7, 1e-10),
    ],
)
def test_compact_packet_rejects_bad_scale_or_empty_support(beta, cutoff):
    with pytest.raises(ValueError):
        local.compact_radial_state(electronic_grid(), beta, cutoff, label="generated")
