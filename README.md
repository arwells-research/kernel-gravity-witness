# Kernel Transport Obstruction Witness
# Authority: Instrument Specification
# Status: Operational and Validated

Author: A. R. Wells  
Affiliation: Dual-Frame Research Group  
License: MIT  

---

# 1. Overview

This repository implements a kernel-native transport admissibility witness.

The instrument detects intrinsic transport obstruction across overlapping coordinate patches using only operational displacement step structure.

It introduces:

- no manifold
- no metric tensor
- no affine connection
- no geometric model

All diagnostics arise directly from overlap-derived transport operators.

This makes the witness a pure Σ₂ coordinate-admissibility diagnostic.

The instrument decomposes loop transport obstruction into invariant curvature and nonmetricity channels using only overlap transport composition.

---

# 2. Conceptual Basis

Given three coordinate patches A, B, C with overlap-derived transport maps:

    M_AB
    M_BC
    M_CA

the loop transport operator is defined as:

    M_loop = M_CA · M_BC · M_AB

If transport is globally admissible:

    M_loop = I

Deviation from identity indicates intrinsic transport obstruction.

This obstruction decomposes uniquely via polar decomposition:

    M_loop = R_loop · S_loop

where:

    R_loop ∈ SO(2)           (rotation component)
    S_loop ∈ Sym⁺(2)         (symmetric positive-definite strain component)

This produces two independent invariant diagnostic channels.

---

# 3. Primary Witness Invariants

The instrument produces the following authoritative scalar invariants:

Curvature channel:

    curvature_obstruction_norm = ||R_loop − I||_F
    curvature_angle_rad

Nonmetricity channel:

    nonmetricity_index = max_edge ||S_edge − I||_F

where S_edge are per-edge polar strain factors.

Transport classification:

    holonomy_regime ∈ {flat, orthogonal_curvature, affine_nonmetric, mixed}

These invariants are:

- basis-invariant
- gauge-invariant
- orientation-invariant
- intrinsic to the transport operators

They do not depend on any embedding geometry.

These core invariants and classifications are frozen.

---

# 4. Diagnostic Metric Admissibility Channel

The instrument additionally computes a diagnostic least-squares symmetric positive-definite tensor:

    g_fit ∈ Sym⁺(2)

which minimizes metric compatibility residual:

    || M_edgeᵀ g_fit M_edge − g_fit ||_F

This channel evaluates whether any global SPD form is approximately preserved by the observed transport maps.

Outputs include:

    metric_fit.enabled

    metric_fit.G                      # trace-normalized SPD 2×2 tensor
    metric_fit.eigs                   # eigenvalues (descending)
    metric_fit.axis_angle_rad         # principal axis orientation
    metric_fit.anisotropy_ratio       # eig_max / eig_min
    metric_fit.global_residual_F      # global Frobenius residual
    metric_fit.per_edge_residual_F    # per-edge residuals

Derived diagnostic ratio (epsilon-gated):

    metric_fit.ratio_to_edge_strain_max =
        metric_fit.global_residual_F / nonmetricity_index

with convention:

    if nonmetricity_index ≤ eps_strain_sanity:
        ratio_to_edge_strain_max = null

This channel is diagnostic only.

It does not modify:

- curvature invariants
- nonmetricity invariants
- regime classification

It introduces no geometric assumptions.

---

# 5. Interpretation

The witness measures intrinsic coordinate transport admissibility.

It detects when transport composition cannot be globally reconciled.

Curvature channel indicates rotation holonomy.

Nonmetricity channel indicates symmetric transport incompatibility.

Metric-fit channel indicates whether any global SPD form is approximately preserved.

All diagnostics arise purely from overlap transport structure.

No geometric model is assumed.

---

# 6. Instrument Architecture

Core implementation modules:

    src/gluing.py

        overlap transport inference
        loop composition
        polar decomposition
        invariant extraction
        metric least-squares fit (diagnostic)

    src/unit_cell_stats.py

        unit basis inference from displacement steps

    src/displacement.py

        displacement primitive definitions

Witness execution script:

    scripts/checkpoint_CGLUE_kernel_transport_obstruction.py

Synthetic calibration generator:

    scripts/generate_kernel_overlaps_from_connection_field_edges_nonmetric.py

Acceptance validation runner:

    scripts/run_acceptance.py

## Certification (Schema + Predicate Layer)

This repository produces witness outputs (transport obstruction invariants).
To certify and summarize those outputs using the canonical admissibility schema layer:

    pip install -e ../sigma-gravity-admissibility

Then run:

    python scripts/certify_outputs.py \
        --glob "results/**/*.json" \
        --out results/atlas/cglue_atlas.csv

This produces:

    results/atlas/cglue_atlas.csv
    results/atlas/cglue_atlas.report.json

Rejection indicates structural schema incompatibility or numerical invalidity,
not a physical interpretation of the transport itself.

---

# 7. Calibration Model vs Witness Instrument

The vortex and radial field generators are calibration fixtures.

They generate transport operators with controlled rotation and strain properties.

The witness itself does not assume these models.

It operates solely on the resulting overlap transport operators.

This separation is analogous to calibrating a voltmeter using a known battery.

The voltmeter does not assume batteries exist.

Likewise, the witness measures transport admissibility independent of how transport operators were generated.

---

# 8. Verified Calibration Reference

Flat baseline:

    kappa = 0.0
    gamma = 0.0

Produces:

    holonomy_regime = flat
    curvature_obstruction_norm ≈ 0
    nonmetricity_index ≈ 0

Pure curvature channel:

    kappa = 0.8
    gamma = 0.0

Produces:

    holonomy_regime = orthogonal_curvature
    curvature_obstruction_norm ≈ 1.972567
    nonmetricity_index ≈ 0

Mixed channel:

    kappa = 0.8
    gamma = 0.2

Produces representative values:

    holonomy_regime = mixed
    curvature_obstruction_norm ≈ 1.972567
    nonmetricity_index ≈ 0.212608
    metric_fit.global_residual_F ≈ 0.059082
    metric_fit.ratio_to_edge_strain_max ≈ 0.278

Acceptance validation confirms invariant stability.

---

# 9. Minimal Usage Example

Generate synthetic overlap data:

    python scripts/generate_kernel_overlaps_from_connection_field_edges_nonmetric.py \
        --out overlaps.json \
        --omega-model vortex --kappa 0.8 \
        --lambda-model radial --gamma 0.2 \
        --strain-axis-phi 0.0

Run witness:

    python scripts/checkpoint_CGLUE_kernel_transport_obstruction.py \
        --infile overlaps.json \
        --outfile cglue.json

Inspect primary invariants:

    jq '.loop.holonomy_regime,
        .loop.curvature_obstruction_norm,
        .loop.nonmetricity_index' \
        cglue.json

Inspect diagnostic metric channel:

    jq '.loop.metric_fit | {enabled, global_residual_F, ratio_to_edge_strain_max, anisotropy_ratio}' \
        cglue.json

---

# 10. Acceptance Validation

Run full acceptance suite:

    python scripts/run_acceptance.py

Expected result:

    ACCEPTANCE: PASSED

Acceptance criteria defined in:

    docs/ACCEPTANCE_TESTS.md

---

# 11. Instrument Scope

The witness detects coordinate transport admissibility limits.

It does not assume:

- manifold structure
- metric tensor
- affine connection
- curvature tensor
- physical model

It operates purely on overlap transport composition.

Metric-fit channel remains strictly diagnostic.

---

# 12. Position in Σ-Order Framework

This witness operates entirely within Σ₂ coordinate admissibility.

It detects intrinsic limits of coordinate-level transport consistency.

Higher-order geometric structure, if present, must emerge through projection consistency across such admissibility boundaries.

This instrument provides operational detection of those admissibility limits.

---

# 13. Stability Notice

The kernel transport obstruction witness is a stable diagnostic instrument.

The following are frozen:

    curvature_obstruction_norm
    curvature_angle_rad
    nonmetricity_index
    holonomy_regime classification

Future extensions must preserve these invariants and their definitions.

The metric-fit channel is diagnostic and may be extended without altering primary witness invariants.

---
