#!/usr/bin/env python3
"""Assemble and attempt a rational Krawczyk certificate for strong n=16.

This is a candidate verifier, not a proof by successful construction alone.
A proof is reported only if the interval residual, interval Jacobian,
a weighted defect bound below one and strict box inclusion all pass.
The floating inverse is only a rational preconditioner proposal; exact
interval arithmetic validates its use and certifies nonsingularity.
"""
from __future__ import annotations

import argparse
from fractions import Fraction
import json
import math
import sys

import numpy as np

from analytic_coupled_jacobian import iterate_fixed_point, pack_state
from rational_interval_arithmetic import (
    RI,
    forcing_n16_enclosures,
    fixed_point_equation_jacobian,
    krawczyk_inclusion,
    strong_n16_candidate_resolvent_enclosures,
    strong_n16_full_interval_jacobian,
    strong_n16_interval_map_residual,
    strong_n16_metric_optimizer_enclosure,
    strong_n16_metric_optimizer_field_derivative,
)


def rationalize_float(value: float, digits: int = 12) -> Fraction:
    """Convert a finite float through its decimal rendering to an exact Q."""
    if not math.isfinite(float(value)):
        raise ValueError("non-finite numerical candidate")
    return Fraction(format(float(value), f".{digits}g"))


def _box(center, radius):
    return [RI(x-r, x+r) for x, r in zip(center, radius)]


def _numerical_rational_preconditioner(jacobian, digits=12):
    """Propose an exact-rational C from a floating inverse of midpoint DG.

    The numerical inversion is only a proposal. The exact interval defect
    bound in krawczyk_inclusion is the acceptance test and proves C
    nonsingular whenever the resulting bound is below one.
    """
    midpoint = np.array([
        [float((x.lo+x.hi)/2) for x in row] for row in jacobian
    ], dtype=float)
    if midpoint.ndim != 2 or midpoint.shape[0] != midpoint.shape[1]:
        raise ValueError("equation Jacobian midpoint must be square")
    if not np.all(np.isfinite(midpoint)):
        raise ValueError("equation Jacobian midpoint is non-finite")
    try:
        inverse = np.linalg.inv(midpoint)
    except np.linalg.LinAlgError as exc:
        raise ArithmeticError("numerical midpoint inverse proposal is singular") from exc
    if not np.all(np.isfinite(inverse)):
        raise ArithmeticError("numerical midpoint inverse proposal is non-finite")
    return [[rationalize_float(value, digits) for value in row]
            for row in inverse]


def _positive_defect_weights(jacobian, preconditioner, digits=10):
    """Propose positive weights using an interval-aware float majorant.

    The exact Fraction Krawczyk verifier remains the acceptance gate. This
    numerical majorant improves the weight proposal by including interval
    radii, rather than taking an eigenvector of roundoff-level midpoint noise.
    """
    n = len(jacobian)
    Jmid = np.array([
        [float((x.lo+x.hi)/2) for x in row] for row in jacobian
    ], dtype=float)
    Jrad = np.array([
        [float((x.hi-x.lo)/2) for x in row] for row in jacobian
    ], dtype=float)
    C = np.array([[float(x) for x in row] for row in preconditioner],
                 dtype=float)
    defect_majorant = np.abs(np.eye(n)-C@Jmid) + np.abs(C)@Jrad
    defect_majorant = np.nextafter(defect_majorant, np.inf)
    identity = np.eye(n)
    try:
        vector = np.linalg.solve(identity-defect_majorant,
                                 np.ones(n, dtype=float))
    except np.linalg.LinAlgError:
        vector = np.full(n, np.nan, dtype=float)
    if (not np.all(np.isfinite(vector))
            or np.any(vector <= 0.0)):
        values, vectors = np.linalg.eig(defect_majorant)
        index = int(np.argmax(values.real))
        vector = np.abs(vectors[:, index].real)
        floor = max(float(vector.max())*1e-12, 1e-30)
        vector = np.maximum(vector, floor)
    vector /= vector.max()
    return [rationalize_float(x, digits) for x in vector]


def build_candidate(iterations=500, state_radius=Fraction(1, 10**7),
                    logit_radius=Fraction(1, 10**7), digits=14,
                    interval_bits=96, log_bits=96,
                    preconditioner_digits=12, resolvent_digits=12,
                    krawczyk_bits=128):
    n = 16
    forcing_float = 4.0*np.sin(2.0*np.pi*np.arange(n)/n)
    state_float = iterate_fixed_point(
        forcing_float, q0=0.01, chi=10.0, theta=0.05,
        iterations=iterations
    )
    psi_f, memory_f, metric_f, lengths_f = state_float
    logits_f = np.log(lengths_f[:-1]/lengths_f[-1])
    center_float = np.concatenate((psi_f, memory_f, metric_f, logits_f))
    center = [rationalize_float(x, digits) for x in center_float]
    radii = ([state_radius]*(3*n) + [logit_radius]*(n-1))

    psi_box = _box(center[:n], radii[:n])
    memory_box = _box(center[n:2*n], radii[n:2*n])
    metric_box = _box(center[2*n:3*n], radii[2*n:3*n])
    logit_box = _box(center[3*n:], radii[3*n:])
    forcing = forcing_n16_enclosures(bits=interval_bits)

    # Resolvent enclosures cover the entire logit box, not only its center.
    # The full-box resolvents feed the interval Jacobian. The center-only
    # resolvents independently tighten G(center); using a full logit box for
    # G(center) is valid but needlessly widens the Krawczyk center correction.
    resolvent = strong_n16_candidate_resolvent_enclosures(
        center[3*n:], radius=logit_radius, bits=interval_bits,
        exp_bits=interval_bits,
        preconditioner_digits=resolvent_digits
    )
    center_resolvent = strong_n16_candidate_resolvent_enclosures(
        center[3*n:], radius=Fraction(0), bits=interval_bits,
        exp_bits=interval_bits,
        preconditioner_digits=resolvent_digits
    )

    # Evaluate F(y0)-y0 at point state coordinates, while retaining
    # resolvents valid throughout the enclosing logit box.
    point_psi = [RI.point(x) for x in center[:n]]
    point_memory = [RI.point(x) for x in center[n:2*n]]
    point_metric = [RI.point(x) for x in center[2*n:3*n]]
    point_logits = [RI.point(x) for x in center[3*n:]]
    residual_data = strong_n16_interval_map_residual(
        point_psi, point_memory, point_metric, point_logits,
        forcing, center_resolvent, bits=interval_bits,
        tanh_bits=interval_bits, log_bits=log_bits
    )

    # The optimizer derivative uses the KKT output lengths for this same
    # psi box; no independent geometry box is substituted.
    optimizer_box = strong_n16_metric_optimizer_enclosure(
        psi_box, bits=interval_bits, log_bits=log_bits
    )
    optimizer_derivative = strong_n16_metric_optimizer_field_derivative(
        psi_box, optimizer_box["lengths"], bits=interval_bits
    )
    map_jacobian = strong_n16_full_interval_jacobian(
        psi_box, memory_box, metric_box, forcing,
        resolvent, optimizer_derivative,
        tanh_bits=interval_bits, bits=interval_bits
    )

    # The zero equation is G(x)=T(x)-x, so both inputs must be
    # transformed consistently: G(center)=T(center)-center and
    # DG(B)=DT(B)-I.  Passing DT itself would certify the wrong equation.
    jacobian = fixed_point_equation_jacobian(map_jacobian)
    fixed_point_value = residual_data["residual"]
    preconditioner = _numerical_rational_preconditioner(
        jacobian, digits=preconditioner_digits
    )
    weights = _positive_defect_weights(jacobian, preconditioner)
    certificate = krawczyk_inclusion(
        center=center, radii=radii,
        residual=fixed_point_value,
        jacobian=jacobian, preconditioner=preconditioner,
        weights=weights, dyadic_bits=krawczyk_bits
    )

    return {
        "center": center,
        "radii": radii,
        "resolvent": resolvent,
        "center_resolvent": center_resolvent,
        "residual": residual_data["residual"],
        "map_jacobian": map_jacobian,
        "jacobian": jacobian,
        "preconditioner": preconditioner,
        "weights": weights,
        "certificate": certificate,
        "numerical_fixed_point_residual_inf": float(np.max(np.abs(
            pack_state(__import__("coupled_metric_core").coupled_step(
                *state_float, forcing_float, q0=0.01, chi=10.0, theta=0.05
            )) - pack_state(state_float)
        ))),
        "metric_contrast": float(lengths_f.max()/lengths_f.min()),
        "iterations": iterations,
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--iterations", type=int, default=500)
    parser.add_argument("--state-radius", default="1e-7")
    parser.add_argument("--logit-radius", default="1e-7")
    parser.add_argument("--digits", type=int, default=14)
    parser.add_argument("--bits", type=int, default=96)
    parser.add_argument("--preconditioner-digits", type=int, default=12)
    parser.add_argument("--resolvent-preconditioner-digits", type=int, default=12)
    parser.add_argument("--krawczyk-bits", type=int, default=128)
    parser.add_argument(
        "--require-certificate", action="store_true",
        help="exit with status 2 unless strict inclusion and beta<1 are certified"
    )
    args = parser.parse_args()
    report = build_candidate(
        iterations=args.iterations,
        state_radius=Fraction(args.state_radius),
        logit_radius=Fraction(args.logit_radius),
        digits=args.digits, interval_bits=args.bits,
        log_bits=args.bits,
        preconditioner_digits=args.preconditioner_digits,
        resolvent_digits=args.resolvent_preconditioner_digits,
        krawczyk_bits=args.krawczyk_bits
    )
    cert = report["certificate"]
    margins = [
        min(cert["image"][i].lo-cert["box"][i].lo,
            cert["box"][i].hi-cert["image"][i].hi)
        for i in range(len(cert["image"]))
    ]
    print(json.dumps({
        "dimension": len(report["center"]),
        "iterations": report["iterations"],
        "numerical_fixed_point_residual_inf":
            report["numerical_fixed_point_residual_inf"],
        "interval_residual_inf_upper": str(max(
            x.abs_upper() for x in report["residual"]
        )),
        "metric_contrast": report["metric_contrast"],
        "resolvent_P_neumann_beta": str(report["resolvent"]["P"]["beta"]),
        "resolvent_R_neumann_beta": str(report["resolvent"]["R"]["beta"]),
        "center_resolvent_P_neumann_beta": str(report["center_resolvent"]["P"]["beta"]),
        "center_resolvent_R_neumann_beta": str(report["center_resolvent"]["R"]["beta"]),
        "preconditioner_nonsingularity_certified": cert[
            "preconditioner_nonsingularity_certified"
        ],
        "strict_inclusion": cert["strict_inclusion"],
        "minimum_inclusion_margin": str(min(margins)),
        "nonpositive_inclusion_margin_indices": [
            i for i, margin in enumerate(margins) if margin <= 0
        ],
        "weighted_defect_bound": str(cert["contraction_bound"]),
        "weighted_defect_margin": str(1-cert["contraction_bound"]),
        "unique_zero_certificate": cert["unique_zero_certificate"],
        "weights_min": str(min(report["weights"])),
        "weights_max": str(max(report["weights"])),
        "krawczyk_dyadic_bits": args.krawczyk_bits,
        "weighted_defect_worst_row_index": max(
            range(len(cert["defect"])),
            key=lambda i: sum((
                cert["defect"][i][j].abs_upper()*report["weights"][j]
                for j in range(len(report["weights"]))
            ), Fraction(0))/report["weights"][i]
        ),
        "weighted_defect_row_bounds": [
            str(sum((
                cert["defect"][i][j].abs_upper()*report["weights"][j]
                for j in range(len(report["weights"]))
            ), Fraction(0))/report["weights"][i])
            for i in range(len(report["weights"]))
        ],
    }, indent=2))
    if args.require_certificate and not cert["unique_zero_certificate"]:
        print(
            "Krawczyk certificate gate failed: strict inclusion and beta<1 "
            "must both hold.",
            file=sys.stderr
        )
        raise SystemExit(2)


if __name__ == "__main__":
    main()
