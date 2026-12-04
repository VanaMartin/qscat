"""Known surfaces and sparse/NRM differentials; no molecular eigensolves."""

import json
import os
from pathlib import Path

import numpy as np
import pytest
import scipy.sparse as sp
from qscat.core.nrm.discrete_state import electronic_hamiltonian
from qscat.dvr import ElementSpec, FemDvrEcsGrid, GridSpec, TensorGrid, kinetic, kinetic_sparse
from qscat.model import ResonanceModel

from projects.ukrmol_co import local_model as local
from projects.ukrmol_co.local_representation import LocalRepresentation


@pytest.fixture
def model():
    # Constant neutral and Gaussian: independent analytic reference, no data fixture.
    curves = LocalRepresentation(
        [0.07, 0, 0, 0, 0, 0, 0],
        [1.9, 2.1, 2.3, 2.5],
        [[0, 0, 0], [0, 0, 0], [0, 0, 0], [0.11, 0.11, 0.11]],
        [[0, 0, 0], [0, 0, 0], [0, 0, 0], [-4, -4, -4]],
    )
    return local.LocalCoModel(
        curves, [np.log(2), 0, 0, np.log(0.4), 0, 0], mu=12000, mass_label="synthetic test mass"
    )


def grid(x_min, lengths, angles=None, order=4):
    angles = angles or [0] * len(lengths)
    return FemDvrEcsGrid(
        GridSpec(
            elements=[
                ElementSpec(length=a, angle_deg=b) for a, b in zip(lengths, angles, strict=True)
            ],
            quadrature=order,
            x_min=x_min,
        )
    )


def test_analytic_surface_and_centrifugal_once(model):
    r = np.array([0.3, 1, 2 + 0.2j])[:, None]
    R = np.array([1.9, 2.2, 2.5])[None, :]
    U = -2 * np.exp(-0.4 * r * r) + np.zeros_like(R)
    np.testing.assert_allclose(model.v_int(r, R), U, rtol=1e-14, atol=1e-14)
    np.testing.assert_allclose(model.surface(r, R), 0.07 + U + 1 / r**2, rtol=1e-14, atol=1e-14)
    np.testing.assert_allclose(model.v0(R.astype(complex)), 0.07, rtol=0, atol=1e-15)
    assert model.ell == 1 and model.charge == 0
    assert isinstance(model, ResonanceModel)


@pytest.mark.parametrize("R", [1.89, 2.51, 2.2 + 1e-300j, np.nan, True, "2.2"])
@pytest.mark.parametrize("method", ["v0", "v_int", "surface"])
def test_all_model_entry_points_reject_bad_R(model, R, method):
    with pytest.raises(ValueError):
        getattr(model, method)(R) if method == "v0" else getattr(model, method)(1, R)


def test_electronic_origin_is_regular_only_for_U(model):
    np.testing.assert_allclose(model.v_int(0, 2.2), -2, rtol=0, atol=1e-14)
    for r in [0, -1, -1 + 1j, np.inf, True]:
        with pytest.raises(ValueError):
            model.surface(r, 2.2)


@pytest.mark.parametrize("mu", [0, -1, True, np.inf, np.nan, 2 + 0j, "12000", [12000]])
def test_mass_required_and_finite(model, mu):
    with pytest.raises(ValueError):
        local.LocalCoModel(model.curves, model.gaussian_coefficients, mu=mu, mass_label="test")


def test_sparse_tensor_matches_independent_kronecker_and_NRM(model):
    e = grid(0, [2, 2], [0, 30])
    n = grid(1.9, [0.2, 0.2, 0.2])
    tensor = TensorGrid([e, n])
    H = model.hamiltonian(tensor).toarray()
    r, R = tensor.points()
    potential = 0.07 - 2 * np.exp(-0.4 * r * r) + 1 / r**2 + np.zeros_like(R)
    expected = (
        sp.kron(kinetic_sparse(e, 1), sp.eye(n.n))
        + sp.kron(sp.eye(e.n), kinetic_sparse(n, model.mu))
    ).toarray()
    expected += np.diag(potential.ravel())
    np.testing.assert_allclose(H, expected, rtol=1e-13, atol=1e-12)
    np.testing.assert_allclose(H, H.T, rtol=0, atol=1e-12)
    np.testing.assert_allclose(
        model.interaction_diag(tensor),
        np.broadcast_to(-2 * np.exp(-0.4 * r * r), tensor.shape).ravel(),
        rtol=1e-14,
        atol=1e-14,
    )
    # Actual NRM consumer: no neutral double count and no second centrifugal term.
    expected_e = kinetic(e, 1) + np.diag(-2 * np.exp(-0.4 * e.points**2) + 1 / e.points**2)
    np.testing.assert_allclose(
        electronic_hamiltonian(e, model, 2.2), expected_e, rtol=1e-13, atol=1e-12
    )


def test_tensor_guard_uses_endpoints_not_just_retained_nodes(model):
    e = grid(0, [2])
    for nuclear in [grid(1.8, [0.8], order=3), grid(1.9, [0.3, 0.3], [0, 20])]:
        with pytest.raises(ValueError):
            model.hamiltonian(TensorGrid([e, nuclear]))
    with pytest.raises(ValueError):
        model.hamiltonian(TensorGrid([e]))


def test_export_has_target_labels_scope_and_no_overwrite(model, tmp_path):
    output = tmp_path / "package"
    local.export_local_inputs(model, output, [1.9, 2.2, 2.5], [0.1, 1, 2])
    meta = json.loads((output / "model.json").read_text())
    assert meta["nrm_ingredients_ready"] is False
    assert meta["physical_accuracy_qualified"] is False
    assert meta["mass_label"] == "synthetic test mass"
    assert meta["input_authentication"] == "synthetic_or_unverified"
    curves = np.genfromtxt(output / "curves.csv", names=True, delimiter=",")
    assert "target_native_Er_Ha" in curves.dtype.names
    surface = np.genfromtxt(output / "surface.csv", names=True, delimiter=",")
    expected = 0.07 - 2 * np.exp(-0.4 * surface["r_bohr"] ** 2) + 1 / surface["r_bohr"] ** 2
    np.testing.assert_allclose(surface["radial_surface_Ha"], expected, rtol=1e-14, atol=1e-14)
    with pytest.raises(FileExistsError):
        local.export_local_inputs(model, output, [2.2], [1])
    with pytest.raises(ValueError, match="outside"):
        local.export_local_inputs(model, Path(__file__).parent / "unwritten-package", [2.2], [1])


def test_loader_authenticates_candidate_and_curve_neutral_match(model, tmp_path, monkeypatch):
    path = tmp_path / "candidate.json"
    path.write_text("{}")
    with pytest.raises(ValueError, match="SHA256"):
        local.load_local_model(tmp_path / "unused.tar.gz", path, mu=12000, mass_label="test")
    monkeypatch.setattr(local, "load_representation", lambda path: model.curves)
    payload = {
        "status": "scoped-two-geometry-fidelity-qualified",
        "domain_bohr": [1.9, 2.5],
        "ell": 1,
        "coefficients": list(model.gaussian_coefficients),
        "neutral_coefficients_Ha": list(model.curves.neutral_coefficients),
        "original_development_candidate_sha256": local.DEVELOPMENT_SHA256,
        "qualification": {
            "status": "two-geometry-primary-fidelity-pass",
            "candidate_coefficients_unchanged": True,
        },
    }
    monkeypatch.setattr(local, "_candidate_payload", lambda path: payload)
    got = local.load_local_model("generated", path, mu=12000, mass_label="test")
    np.testing.assert_allclose(got.surface(1, 2.2), model.surface(1, 2.2), rtol=0, atol=1e-14)
    payload["neutral_coefficients_Ha"][0] += 0.01
    with pytest.raises(ValueError, match="neutral"):
        local.load_local_model("generated", path, mu=12000, mass_label="test")


def test_varying_shape_and_neutral_do_not_swap_tensor_axes(model):
    source = np.array([np.log(2), 0.1, 0, np.log(0.4), -0.02, 0])
    curves = LocalRepresentation(
        [0.07, 0.03, 0, 0, 0, 0, 0],
        model.curves.knots_bohr,
        model.curves.er_coefficients,
        model.curves.log_gamma_coefficients,
    )
    varying = local.LocalCoModel(curves, source, mu=12000, mass_label="synthetic")
    source[:] = 0  # constructor must detach the caller's mutable coefficient array
    r = np.array([0.2, 0.8, 1.7])[:, None]
    R = np.array([1.9, 2.2, 2.5])[None, :]
    x = (R - 2.2) / 0.3
    expected = (
        0.07 + 0.03 * x - 2 * np.exp(0.1 * x) * np.exp(-0.4 * np.exp(-0.02 * x) * r * r) + 1 / r**2
    )
    np.testing.assert_allclose(varying.surface(r, R), expected, rtol=1e-14, atol=1e-14)
    assert not np.allclose(expected, expected.T)


@pytest.mark.parametrize(
    "R,r", [([], [1]), ([2.2, 2.1], [1]), ([2.2], [0]), ([2.2], [2, 1]), ([2.2], [1 + 0j])]
)
def test_export_invalid_inputs_do_not_create_output(model, tmp_path, R, r):
    output = tmp_path / "absent"
    with pytest.raises(ValueError):
        local.export_local_inputs(model, output, R, r)
    assert not output.exists()


def test_export_file_hashes_and_full_target_coefficients(model, tmp_path):
    import hashlib

    output = local.export_local_inputs(model, tmp_path / "package", [1.9, 2.5], [0.2, 2])
    for name, info in json.loads((output / "files.json").read_text()).items():
        assert hashlib.sha256((output / name).read_bytes()).hexdigest() == info["sha256"]
    metadata = json.loads((output / "model.json").read_text())
    np.testing.assert_allclose(
        metadata["target_native_er_coefficients"], model.curves.er_coefficients, rtol=0, atol=0
    )


@pytest.mark.parametrize(
    "field,value", [("status", "development-only"), ("ell", 2), ("domain_bohr", [1.8, 2.5])]
)
def test_loader_rejects_nonqualified_shape(model, tmp_path, monkeypatch, field, value):
    payload = {
        "status": "scoped-two-geometry-fidelity-qualified",
        "domain_bohr": [1.9, 2.5],
        "ell": 1,
        "coefficients": list(model.gaussian_coefficients),
        "neutral_coefficients_Ha": list(model.curves.neutral_coefficients),
        "original_development_candidate_sha256": local.DEVELOPMENT_SHA256,
        "qualification": {
            "status": "two-geometry-primary-fidelity-pass",
            "candidate_coefficients_unchanged": True,
        },
    }
    payload[field] = value
    monkeypatch.setattr(local, "_candidate_payload", lambda path: payload)
    monkeypatch.setattr(local, "load_representation", lambda path: model.curves)
    with pytest.raises(ValueError, match="qualification"):
        local.load_local_model("generated", "generated", mu=12000, mass_label="synthetic")


def test_saved_shared_input_regression(tmp_path):
    delivery = os.environ.get("CO_LOCAL_MODEL_DELIVERY")
    candidate = os.environ.get("CO_LOCAL_MODEL_CANDIDATE")
    if not delivery or not candidate:
        pytest.skip("Explicit authenticated saved inputs required; no automatic download")
    model = local.load_local_model(
        delivery, candidate, mu=12000, mass_label="saved-function regression; arbitrary test mass"
    )
    assert model.metadata()["input_authentication"] == "pinned_inputs_verified"
    np.testing.assert_allclose(model.v0(2.1323), 0, rtol=0, atol=1e-12)
    payload = json.loads(Path(candidate).read_text())
    R, r = np.linspace(1.9, 2.5, 11), np.linspace(0.1, 3, 13)[:, None]
    x = (R - 2.2) / 0.3
    c = payload["coefficients"]
    lam = np.exp(c[0] + c[1] * x + c[2] * (2 * x * x - 1))
    alpha = np.exp(c[3] + c[4] * x + c[5] * (2 * x * x - 1))
    expected_U = -lam * np.exp(-alpha * r * r)
    np.testing.assert_allclose(model.v_int(r, R), expected_U, rtol=1e-13, atol=1e-13)
    np.testing.assert_allclose(
        model.surface(r, R), model.v0(R) + expected_U + 1 / r**2, rtol=1e-13, atol=1e-13
    )
    output = local.export_local_inputs(model, tmp_path / "saved-package", R, r[:, 0])
    assert json.loads((output / "model.json").read_text())["nrm_ingredients_ready"] is False
