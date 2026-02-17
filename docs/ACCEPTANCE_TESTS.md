# ACCEPTANCE_TESTS.md
# Kernel Transport / Atlas Gluing Obstruction Witness
# Authority: Binding
# Status: REQUIRED VALIDATION GATES

---

# 1. Purpose

This document defines the mandatory acceptance tests for the kernel transport obstruction witness.

These tests verify correct extraction and separation of intrinsic transport obstruction channels using only Σ₂ coordinate admissibility structure.

The witness produces:

Primary diagnostics:

    curvature_obstruction_norm
    curvature_angle_rad
    nonmetricity_index
    holonomy_regime

Secondary diagnostic:

    metric_fit.global_residual_F
    rho = metric_fit.global_residual_F / nonmetricity_index

All primary diagnostics must remain invariant under gauge transformations.

Secondary diagnostics must satisfy conditioning and invariance gates where applicable.

No modifications to witness logic may be accepted unless all applicable tests pass.

---

# 2. Definitions

Let:

    M_loop = M_CA · M_BC · M_AB

Polar decomposition:

    M_loop = R_loop · S_loop

Primary scalar invariants:

    curvature_obstruction_norm = ||R_loop − I||_F

    curvature_angle_rad

    nonmetricity_index =
        max_edge ||S_edge − I||_F

Secondary metric compatibility diagnostic:

    metric_fit.global_residual_F =
        least-squares SPD metric compatibility residual

Derived scalar (only when gated):

    rho =
        metric_fit.global_residual_F
        /
        nonmetricity_index

rho is reported only when denominator and conditioning gates are satisfied.

---

# 3. Test 1 — Flat Transport

Input:

    kappa = 0
    gamma = 0

Expected:

    holonomy_regime == "flat"

    curvature_obstruction_norm < 1e-8

    nonmetricity_index < 1e-8

    metric_fit.global_residual_F < 1e-8

Failure indicates incorrect loop transport reconstruction.

---

# 4. Test 2 — Pure Curvature Channel

Input:

    kappa = 0.8
    gamma = 0

Expected:

    holonomy_regime == "orthogonal_curvature"

    curvature_obstruction_norm > 1.0

    nonmetricity_index < 1e-8

    metric_fit.global_residual_F < 1e-8

Failure indicates incorrect curvature channel isolation.

---

# 5. Test 3 — Pure Nonmetricity Channel

Input:

    kappa = 0
    gamma = 0.2

Expected:

    holonomy_regime == "affine_nonmetric"

    curvature_obstruction_norm < 1e-8

    nonmetricity_index > 0.1

    metric_fit.global_residual_F > 0

Failure indicates incorrect nonmetricity channel detection.

---

# 6. Test 4 — Mixed Channel Activation

Input:

    kappa = 0.8
    gamma = 0.2

Expected:

    holonomy_regime == "mixed"

    curvature_obstruction_norm > 1.0

    nonmetricity_index > 0.05

    metric_fit.global_residual_F > 0

Failure indicates incorrect mixed-channel detection.

---

# 7. Test 5 — Nonmetricity Monotonicity

Inputs:

    kappa = 0.8

    gamma ∈ {0.0, 0.05, 0.1, 0.2, 0.4}

Expected:

    nonmetricity_index(gamma) strictly increases

    metric_fit.global_residual_F(gamma) strictly increases

Failure indicates incorrect strain accumulation detection.

---

# 8. Test 6 — Gauge / Basis Invariance

Inputs:

    kappa = 0.8
    gamma = 0.2

    phi ∈ {0.0, 0.4, 0.8, 1.2}

Expected:

    max(nonmetricity_index(phi))
        − min(nonmetricity_index(phi))
        < 1e-9

    max(curvature_obstruction_norm(phi))
        − min(curvature_obstruction_norm(phi))
        < 1e-9

    max(metric_fit.global_residual_F(phi))
        − min(metric_fit.global_residual_F(phi))
        < 1e-9

Failure indicates gauge-dependent witness (invalid).

---

# 9. Test 7 — Metric Compatibility Recovery

Inputs:

    kappa > 0

    gamma → 0

Expected:

    metric_fit.global_residual_F → 0

    rho → 0 (or gated null)

Failure indicates incorrect metric compatibility reconstruction.

---

# 10. Test 8 — rho Conditioning Gate

Condition:

    nonmetricity_index < 1e-10

Expected:

    rho MUST be reported as null

Failure indicates invalid ratio reporting under ill-conditioned denominator.

---

# 11. Test 9 — rho Orientation Invariance

Inputs:

    kappa = 0.8
    gamma = 0.2

    phi ∈ {0.0, 0.4, 0.8, 1.2}

Expected:

    max(rho(phi))
        − min(rho(phi))
        < 1e-9

Failure indicates coordinate orientation dependence (invalid).

---

# 12. Test 10 — Rotation Consistency Sanity Check

Condition:

    nonmetricity_index < 1e-8

Expected:

    sanity.enabled == true

    sanity.ok_Rloop_match == true

    sanity.ok_rot_norm_match == true

Failure indicates internal inconsistency in polar decomposition or transport reconstruction.

---

# 13. Test 11 — Regime Classification Correctness

Expected mapping:

    flat
        curvature ≈ 0
        nonmetricity ≈ 0

    orthogonal_curvature
        curvature > 0
        nonmetricity ≈ 0

    affine_nonmetric
        curvature ≈ 0
        nonmetricity > 0

    mixed
        curvature > 0
        nonmetricity > 0

Failure indicates incorrect regime classification logic.

---

# 14. Conditioning Gate Requirement

rho must only be reported when:

    nonmetricity_index ≥ eps_strain_sanity

and

    metric_fit.enabled == true

Otherwise:

    rho MUST be null

Failure indicates invalid reporting in ill-conditioned regime.

---

# 15. Prohibited Modifications

The following changes invalidate the witness unless explicitly authorized:

Structural core:

    altering overlap pairing semantics

    altering loop composition order

    altering polar decomposition logic

    altering invariant scalar definitions

Metric diagnostic core:

    altering metric least-squares formulation

    altering rho definition without version increment

Invariance guarantees:

    introducing gauge dependence

    introducing coordinate-system dependence

---

# 16. Acceptance Criterion

The kernel transport obstruction witness is considered VALID only if all tests pass simultaneously.

Primary diagnostic validity is mandatory.

Secondary diagnostic validity is mandatory within defined conditioning regime.

Failure of any required gate invalidates the witness.

---
