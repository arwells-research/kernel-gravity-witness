# METHODS — Kernel Transport / Atlas Gluing Obstruction Witness

**Project:** kernel-gravity-witness  
**Authority:** Σ₂ Coordinate-Admissibility Kernel (kernel_v1)  
**Status:** Validated diagnostic  
**Scope:** Detection and decomposition of loop transport obstruction into curvature and nonmetricity channels using only overlap step geometry.

---

# 1. Purpose

This method detects and characterizes global transport inconsistency across overlapping coordinate patches using only observed displacement steps and Σ₂ unit-cell inference.

It introduces no additional coordinate structure, no embedding manifold, and no physical model assumptions. All diagnostics arise from overlap-consistent transport reconstruction.

The method produces invariant scalar witnesses of:

- loop holonomy (curvature-like obstruction)
- polar strain accumulation (nonmetricity-like obstruction)
- metric compatibility defect (metric realizability obstruction)

using only operational step ensembles.

---

# 2. Operational Input

The sole input consists of paired displacement steps observed in patch overlaps.

For three patches A, B, C arranged with overlaps:

- AB overlap: steps observed in A and corresponding steps observed in B
- BC overlap: steps observed in B and corresponding steps observed in C
- CA overlap: steps observed in C and corresponding steps observed in A

Each overlap provides paired displacement vectors:

    overlaps:
      AB:
        A: [[dx, dy], ...]
        B: [[dx, dy], ...]
      BC:
        B: ...
        C: ...
      CA:
        C: ...
        A: ...

No coordinate embedding, manifold structure, or continuous trajectory is required.

---

# 3. Edge Transport Reconstruction

For each overlap edge, a transport matrix M_edge is inferred using least-squares overlap alignment.

Formally:

    v_patch2 ≈ M_edge v_patch1

This produces:

    M_AB
    M_BC
    M_CA

This reconstruction is purely operational: it depends only on observed paired steps.

No global coordinate system is assumed.

---

# 4. Loop Transport Composition

The loop transport operator is defined as:

    M_loop = M_CA · M_BC · M_AB

This operator measures the transport inconsistency accumulated around the closed patch loop.

If transport were globally consistent:

    M_loop = I

Deviation from identity constitutes a transport obstruction.

This obstruction is intrinsic to the overlap transport structure.

---

# 5. Polar Decomposition

Each transport operator admits unique polar decomposition:

    M = R · S

where:

- R ∈ SO(2) is pure rotation
- S is symmetric positive definite (SPD strain)

This separates transport obstruction into independent channels:

- orthogonal (curvature channel)
- symmetric (nonmetricity channel)

The decomposition is basis invariant.

---

# 6. Curvature Witness

The curvature channel is defined as the rotation component of loop transport.

Scalar witnesses:

    curvature_angle_rad

    curvature_obstruction_norm = ||R_loop − I||_F

Properties:

- zero in globally compatible transport
- nonzero when rotation holonomy exists
- invariant under basis rotation
- invariant under strain axis orientation

This corresponds operationally to metric-compatible holonomy.

---

# 7. Nonmetricity Witness

The nonmetricity channel is defined as the symmetric strain component.

Scalar witness:

    nonmetricity_index = max_edge ||S_edge − I||_F

This edge-based definition ensures sensitivity to distributed strain.

Properties:

- zero when transport preserves inner products
- nonzero when symmetric distortion accumulates
- invariant under basis rotation
- invariant under strain axis orientation

This corresponds operationally to metric non-compatibility.

---

# 8. Metric Compatibility Witness (Secondary Diagnostic)

A secondary diagnostic evaluates whether a single global symmetric positive definite metric tensor G exists such that:

    M_edgeᵀ G M_edge = G

for all edges.

This condition defines metric compatibility of transport.

When incompatible, the instrument solves least-squares problem:

    minimize:

        Σ_edge || M_edgeᵀ G M_edge − G ||_F²

This produces:

    metric_fit.global_residual_F

This residual measures metric compatibility defect.

Derived scalar diagnostic:

    rho =
        metric_fit.global_residual_F
        /
        nonmetricity_index

when nonmetricity_index is sufficiently above numerical precision.

This ratio characterizes compatibility between curvature and strain channels.

---

# 9. Regime Classification

Transport regimes are classified using invariant thresholds:

| regime                | condition |
|----------------------|-----------|
| flat                 | curvature ≈ 0 AND nonmetricity ≈ 0 |
| orthogonal_curvature | curvature > 0 AND nonmetricity ≈ 0 |
| affine_nonmetric     | curvature ≈ 0 AND nonmetricity > 0 |
| mixed                | curvature > 0 AND nonmetricity > 0 |

Classification is invariant under coordinate gauge transformations.

---

# 10. Linearized Compatibility Structure

In the small-strain regime:

    S_edge ≈ I + E_edge

metric compatibility reduces to linear system:

    R_edgeᵀ G R_edge − G ≈ source term

Curvature channel defines compatibility operator.

Strain channel defines forcing term.

Metric residual measures projection of strain onto incompatible subspace.

Thus:

    rho₀(κ)

depends only on curvature holonomy.

This has been empirically verified.

---

# 11. Consistency Checks

Internal sanity checks verify correctness:

Rotation consistency:

    R_loop ≈ product of per-edge rotation factors

Metric recovery consistency:

    metric residual → 0 when nonmetricity → 0

Gauge invariance:

    scalar witnesses invariant under basis transformations

Orientation invariance:

    witnesses invariant under strain axis rotation

These confirm correct invariant extraction.

---

# 12. Synthetic Calibration Fixtures (Not Instrument Assumptions)

Synthetic generators may be used to produce controlled overlap transport data.

These include curvature and strain generators.

These generators are calibration fixtures only.

They are not assumed by the witness.

The witness operates purely on observed transport matrices.

This separation is analogous to calibration of a voltmeter using known voltage sources.

The voltmeter does not assume the existence of the calibration source.

---

# 13. Conditioning and Reliability Gating

Metric compatibility diagnostic is valid only when:

    nonmetricity_index >> numerical precision

and least-squares system is well-conditioned.

Instrument applies gating:

    ratio reported only when denominator and system conditioning are valid.

Ill-conditioned regimes are explicitly marked.

Primary curvature and nonmetricity witnesses remain valid regardless.

---

# 14. Empirically Verified Invariance Properties

Verified invariances include:

- curvature invariant under strain axis rotation
- nonmetricity invariant under strain axis rotation
- rho invariant under strain axis rotation
- witnesses invariant under coordinate gauge transformations

These confirm intrinsic scalar nature of diagnostics.

---

# 15. Interpretation

This method detects intrinsic coordinate transport incompatibility.

No manifold, metric tensor, or geometric connection is assumed.

All witnesses arise directly from overlap transport composition.

This provides a kernel-native admissibility diagnostic.

---

# 16. Acceptance Tests

Validated conditions:

Flat regime:

    κ = 0, γ = 0 → flat

Pure curvature regime:

    κ > 0, γ = 0 → orthogonal_curvature

Mixed regime:

    κ > 0, γ > 0 → mixed

Metric recovery:

    metric residual → 0 as nonmetricity → 0

Gauge invariance:

    scalar witnesses invariant under basis rotation

---

# 17. Scope

This witness operates entirely within Σ₂ coordinate admissibility.

It detects intrinsic limits of coordinate transport compatibility.

It establishes the operational boundary between compatible and incompatible transport structure.

Higher-order geometric structure, if present, must emerge consistently across these admissibility limits.

---
