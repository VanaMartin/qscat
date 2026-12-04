"""One finite-domain CO surface for NRM and 2D assembly; no fit or state solve."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import scipy.sparse as sp
from qscat.dvr import TensorGrid, kinetic_nd

from projects.ukrmol_co.local_gaussian_model import (
    local_gaussian_interaction,
    local_gaussian_parameters,
)
from projects.ukrmol_co.local_representation import (
    DELIVERY_SHA256,
    DOMAIN_BOHR,
    LocalRepresentation,
    load_representation,
)

CANDIDATE_URL = (
    "https://data.qscat.org/co-gaussian-frozen-validation-v2-20261123/"
    "qualified-candidate.b970d62fc8f2.json"
)
CANDIDATE_SHA256 = "b970d62fc8f2c14aabcdafab5860c633a2ee64cc849b3fb6b26cd277dd0fcfc2"
DEVELOPMENT_SHA256 = "8eb28a0e305494bb3459954ed6d028b0123dbe69478e91621d27202628a15611"
_CHECKOUT = Path(__file__).resolve().parents[2]


def _nuclear_radius(values):
    """Accept real-valued DVR storage, never discard a nuclear ECS coordinate."""
    raw = np.asarray(values)
    if raw.dtype.kind not in "fciu" or not np.isfinite(raw).all() or raw.size > 1000:
        raise ValueError("Bounded finite real nuclear R required")
    if np.iscomplexobj(raw):
        if np.any(raw.imag != 0):
            raise ValueError("Nuclear ECS is unsupported; nonzero imaginary R")
        raw = raw.real
    if np.any((raw < DOMAIN_BOHR[0]) | (raw > DOMAIN_BOHR[1])):
        raise ValueError("R must lie in [1.9, 2.5] bohr; no extrapolation")
    return raw


@dataclass(frozen=True, eq=False)
class LocalCoModel:
    """Finite scalar model; array construction is synthetic/unverified.

    Mass is in electron masses, energy in Hartree and coordinates in bohr.
    No asymptote, NRM doorway or physical-accuracy qualification is inferred.
    """

    curves: LocalRepresentation
    gaussian_coefficients: tuple
    mu: float
    mass_label: str
    _authenticated: bool = field(default=False, init=False, repr=False)

    @property
    def ell(self) -> int:
        return 1

    @property
    def charge(self) -> int:
        return 0

    def __post_init__(self):
        mass = np.asarray(self.mu)
        if (
            not isinstance(self.curves, LocalRepresentation)
            or mass.ndim != 0
            or mass.dtype.kind not in "fiu"
            or not np.isfinite(mass)
            or mass <= 0
            or not isinstance(self.mass_label, str)
            or not self.mass_label.strip()
        ):
            raise ValueError("Curves, positive real reduced mass and explicit mass label required")
        c = np.asarray(self.gaussian_coefficients)
        local_gaussian_parameters(c, np.array(DOMAIN_BOHR))
        object.__setattr__(self, "gaussian_coefficients", tuple(float(x) for x in c))
        object.__setattr__(self, "mu", float(self.mu))

    def v0(self, R):
        """Frozen molecular-reference neutral; never a fragment zero."""
        return self.curves.v0(_nuclear_radius(R))

    def v_int(self, r, R):
        """Only U=-lambda exp(-alpha*r²), without V0 or centrifugal terms."""
        return local_gaussian_interaction(self.gaussian_coefficients, r, _nuclear_radius(R))

    def surface(self, r, R):
        """Full radial surface V0+U+1/r², with centrifugal contribution once."""
        r = np.asarray(r)
        if r.dtype.kind not in "fciu" or not np.isfinite(r).all() or np.any(r.real <= 0):
            raise ValueError("Positive-real nonzero electronic r required for radial surface")
        with np.errstate(over="raise", divide="raise", invalid="raise"):
            try:
                result = self.v0(R) + self.v_int(r, R) + 1 / r**2
            except FloatingPointError as error:
                raise ValueError("Nonfinite radial surface") from error
        if not np.isfinite(result).all():
            raise ValueError("Nonfinite radial surface")
        return result

    def _tensor_points(self, tgrid):
        if not isinstance(tgrid, TensorGrid) or tgrid.ndim != 2 or tgrid.size > 100_000:
            raise ValueError("Bounded two-axis grid (electronic r, nuclear R) required")
        nuclear = tgrid.grids[1]
        endpoints = np.r_[
            nuclear.spec.x_min,
            nuclear.spec.x_min + np.cumsum([e.length for e in nuclear.spec.elements]),
        ]
        _nuclear_radius(endpoints)
        if any(e.angle_deg != 0 for e in nuclear.spec.elements):
            raise ValueError("Only a real nuclear Dirichlet box is supported")
        r, R = tgrid.points()
        _nuclear_radius(R)
        return r, R

    def hamiltonian(self, tgrid):
        """Sparse H on a real nuclear box; electronic ECS is allowed."""
        r, R = self._tensor_points(tgrid)
        return sp.csr_matrix(
            kinetic_nd(tgrid, [1.0, self.mu]) + sp.diags(self.surface(r, R).ravel(), format="csr")
        )

    def interaction_diag(self, tgrid):
        """U in C-order tensor space, with nuclear coordinate fastest."""
        r, R = self._tensor_points(tgrid)
        return self.v_int(r, R).ravel()

    def metadata(self):
        """Portable conventions and missing-ingredient status, not acceptance."""
        return dict(
            schema="co-shared-local-inputs-v1",
            domain_bohr=list(DOMAIN_BOHR),
            ell=self.ell,
            charge=self.charge,
            reduced_mass_electron_masses=self.mu,
            mass_label=self.mass_label,
            energy_unit="Hartree",
            length_unit="bohr",
            neutral_zero="Own 5Z molecular total at R=2.1323 bohr, not minimum or fragments",
            surface_convention="V0+U+ell(ell+1)/(2*r**2); electronic r axis0, nuclear R axis1",
            curve_convention="Er/Gamma are saved native targets, NOT new Gaussian-model poles",
            gaussian_coefficients=list(self.gaussian_coefficients),
            neutral_coefficients_hartree=self.curves.neutral_coefficients.tolist(),
            target_native_knots_bohr=self.curves.knots_bohr.tolist(),
            target_native_er_coefficients=self.curves.er_coefficients.tolist(),
            target_native_log_full_gamma_coefficients=self.curves.log_gamma_coefficients.tolist(),
            input_authentication="pinned_inputs_verified"
            if self._authenticated
            else "synthetic_or_unverified",
            input_sha256=dict(delivery=DELIVERY_SHA256, gaussian_candidate=CANDIDATE_SHA256)
            if self._authenticated
            else {},
            generator_source_sha256={
                name: hashlib.sha256(
                    (_CHECKOUT / "projects" / "ukrmol_co" / name).read_bytes()
                ).hexdigest()
                for name in ["local_model.py", "local_representation.py", "local_gaussian_model.py"]
            },
            nrm_ingredients_ready=False,
            physical_accuracy_qualified=False,
            missing_nrm=[
                "finite-domain discrete-state prescription",
                "V_d_discrete/E_n/V_dn",
                "energy-dependent V_dk and applicable background",
                "numerical qualification",
            ],
            limitations=[
                "real nuclear R only; no asymptote or extrapolation",
                "Gaussian local fidelity differs from native-curve interpolation accuracy",
                "lower Gaussian 5meV position comparison remains rejected",
                "no new fit, pole, off-shell equivalence or physical scattering claim",
            ],
        )


def _candidate_payload(path):
    data = Path(path).read_bytes()
    if hashlib.sha256(data).hexdigest() != CANDIDATE_SHA256:
        raise ValueError("Qualified Gaussian candidate SHA256 mismatch")
    return json.loads(data)


def load_local_model(delivery_capsule, gaussian_candidate, *, mu, mass_label):
    """Authenticate explicit local files; never fetch or execute archived source."""
    payload = _candidate_payload(gaussian_candidate)
    curves = load_representation(delivery_capsule)
    qualification = payload["qualification"]
    if (
        payload["status"] != "scoped-two-geometry-fidelity-qualified"
        or payload["domain_bohr"] != list(DOMAIN_BOHR)
        or payload["ell"] != 1
        or payload["original_development_candidate_sha256"] != DEVELOPMENT_SHA256
        or qualification["status"] != "two-geometry-primary-fidelity-pass"
        or qualification["candidate_coefficients_unchanged"] is not True
    ):
        raise ValueError("Expected unchanged scoped Gaussian fidelity qualification")
    if not np.array_equal(payload["neutral_coefficients_Ha"], curves.neutral_coefficients):
        raise ValueError("Gaussian and saved-curve neutral coefficients differ")
    model = LocalCoModel(curves, payload["coefficients"], mu, mass_label)
    object.__setattr__(model, "_authenticated", True)
    return model


def export_local_inputs(model, output, nuclear_radii, electronic_radii):
    """Write curves, long-form surface and conventions outside Git; no solve."""
    output = Path(output).resolve()
    if output.is_relative_to(_CHECKOUT):
        raise ValueError("Export must be outside the checkout")
    R = _nuclear_radius(nuclear_radii)
    r = np.asarray(electronic_radii)
    if (
        R.ndim != 1
        or r.ndim != 1
        or not R.size
        or not r.size
        or r.dtype.kind not in "fiu"
        or not np.isfinite(r).all()
        or np.any(r <= 0)
        or np.any(np.diff(R) <= 0)
        or np.any(np.diff(r) <= 0)
    ):
        raise ValueError("Nonempty increasing real R and positive real r arrays required")
    radial = model.surface(r[:, None], R[None, :])
    U = model.v_int(r[:, None], R[None, :])
    V0 = model.v0(R)
    lam, alpha = local_gaussian_parameters(model.gaussian_coefficients, R)
    curves = model.curves
    er, gamma, hybrid = curves.er(R), curves.full_gamma(R), curves.vres_hybrid(R)
    output.mkdir(parents=True, exist_ok=False)
    (output / "model.json").write_text(
        json.dumps(model.metadata(), indent=2, allow_nan=False) + "\n"
    )
    with (output / "curves.csv").open("x", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(
            [
                "R_bohr",
                "V0_Ha",
                "target_native_Er_Ha",
                "target_native_full_Gamma_Ha",
                "target_hybrid_V0_plus_Er_Ha",
                "lambda_Ha",
                "alpha_bohr_minus2",
            ]
        )
        writer.writerows(zip(R, V0, er, gamma, hybrid, lam, alpha, strict=True))
    with (output / "surface.csv").open("x", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["r_bohr", "R_bohr", "U_Ha", "V0_plus_U_Ha", "radial_surface_Ha"])
        for i, ri in enumerate(r):
            writer.writerows(
                (ri, R[j], U[i, j], V0[j] + U[i, j], radial[i, j]) for j in range(R.size)
            )
    (output / "files.json").write_text(
        json.dumps(
            {
                path.name: dict(
                    bytes=path.stat().st_size, sha256=hashlib.sha256(path.read_bytes()).hexdigest()
                )
                for path in sorted(output.iterdir())
            },
            indent=2,
        )
        + "\n"
    )
    return output


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--delivery-capsule", type=Path, required=True)
    parser.add_argument("--gaussian-candidate", type=Path, required=True)
    parser.add_argument("--mu-au", type=float, required=True)
    parser.add_argument("--mass-label", required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--nuclear-r-bohr", type=float, nargs="+")
    parser.add_argument("--electronic-r-bohr", type=float, nargs="+")
    args = parser.parse_args()
    model = load_local_model(
        args.delivery_capsule, args.gaussian_candidate, mu=args.mu_au, mass_label=args.mass_label
    )
    export_local_inputs(
        model,
        args.output,
        args.nuclear_r_bohr if args.nuclear_r_bohr is not None else np.linspace(1.9, 2.5, 61),
        args.electronic_r_bohr if args.electronic_r_bohr is not None else np.linspace(0.1, 10, 100),
    )


if __name__ == "__main__":
    main()
