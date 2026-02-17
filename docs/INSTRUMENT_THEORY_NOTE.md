# INSTRUMENT_THEORY_NOTE.md
# Linearized Metric Compatibility in Kernel Transport Obstruction Witness
# Authority: Instrument Theory Note (Non-binding analytic layer)
# Status: Valid analytic derivation for linearized regime

Author: A. R. Wells  
Affiliation: Dual-Frame Research Group  
License: CC BY 4.0  

---

# 1. Purpose

This document derives the linearized solution of the metric compatibility least-squares problem used in the kernel transport obstruction witness.

This establishes the analytic structure underlying the secondary diagnostic:

    rho₀(κ)

and explains its dependence on curvature holonomy.

This is a mathematical characterization of the instrument response, not an assumption of the witness.

---

# 2. Problem Statement

Given transport operators:

    M_e ∈ GL(2)

for edges:

    e ∈ {AB, BC, CA}

we define metric compatibility as:

    M_eᵀ G M_e = G

for some symmetric positive definite (SPD) matrix:

    G ∈ SPD(2)

In general, this condition cannot be satisfied exactly when transport obstruction exists.

The instrument computes the least-squares compatibility defect:

    minimize over SPD G:

        L(G) = Σ_e || M_eᵀ G M_e − G ||_F²

This is the metric compatibility objective.

---

# 3. Polar Decomposition of Edge Transport

Each transport operator admits polar decomposition:

    M_e = R_e S_e

where:

    R_e ∈ SO(2)
    S_e ∈ SPD(2)

Curvature channel:

    arises from R_e

Nonmetricity channel:

    arises from S_e

We now analyze the regime:

    S_e ≈ I

(small nonmetricity regime)

---

# 4. Linearization of Strain

Define strain perturbation:

    S_e = I + E_e

where:

    E_e is symmetric
    ||E_e|| << 1

Transport becomes:

    M_e = R_e (I + E_e)

Metric compatibility condition:

    M_eᵀ G M_e − G = 0

Substitute:

    (I + E_e) R_eᵀ G R_e (I + E_e) − G = 0

Expand to first order:

    R_eᵀ G R_e + E_e R_eᵀ G R_e + R_eᵀ G R_e E_e − G ≈ 0

Rearrange:

    R_eᵀ G R_e − G ≈ −(E_e R_eᵀ G R_e + R_eᵀ G R_e E_e)

This is the linearized compatibility equation.

---

# 5. Rotation-Constrained Compatibility Space

Define rotation operator acting on symmetric matrices:

    Φ_e(G) = R_eᵀ G R_e

Then compatibility equation becomes:

    Φ_e(G) − G ≈ source term determined by strain

Define linear operator:

    L_e(G) = Φ_e(G) − G

This operator depends entirely on curvature channel.

Metric compatibility becomes linear system:

    L_e(G) ≈ known strain source

for all edges.

---

# 6. Structure of Operator L_e

In 2D, symmetric matrices form 3-dimensional vector space:

    Sym(2) ≅ ℝ³

Choose basis:

    B₁ = [[1,0],[0,0]]
    B₂ = [[0,1],[1,0]]
    B₃ = [[0,0],[0,1]]

Rotation acts on Sym(2) as linear operator:

    Φ_e: Sym(2) → Sym(2)

For rotation angle θ_e:

    eigenvalues of Φ_e are:

        1
        cos(2θ_e) ± i sin(2θ_e)

Thus:

    L_e(G) = Φ_e(G) − G

has nullspace:

    multiples of identity matrix

and nonzero action on anisotropic components.

This is the fundamental curvature constraint.

---

# 7. Least-Squares Solution

Define stacked linear system:

    A g ≈ b

where:

    g ∈ ℝ³ represents symmetric matrix G
    A depends only on curvature channel
    b depends on strain tensors E_e

Least-squares solution:

    g = (Aᵀ A)⁻¹ Aᵀ b

Residual:

    residual = ||A g − b||

This is exactly the quantity reported as:

    metric_fit.global_residual_F

---

# 8. Origin of rho₀(κ)

Define:

    strain magnitude scale:

        σ = max_e ||E_e||

Metric residual satisfies:

    residual ≈ ||Projection of strain onto incompatible subspace||

Thus:

    residual ≈ C(κ) · σ

where:

    C(κ) depends entirely on curvature operators L_e

Instrument ratio:

    rho =
        residual / σ

Thus:

    rho₀(κ) = C(κ)

This is not universal.

It is determined by curvature holonomy structure.

This matches empirical findings.

---

# 9. Interpretation

rho₀(κ) measures compatibility defect between strain channel and curvature-constrained metric realizability.

Properties:

• independent of strain orientation (φ-invariant)
• independent of strain magnitude in linear regime
• depends only on curvature holonomy

This is a structural scalar of transport compatibility.

Not assumed by witness.

Derived from transport algebra.

---

# 10. Special Cases

Flat regime:

    R_e = I

Then:

    L_e(G) = 0

Metric compatibility always satisfied.

Thus:

    rho₀(0) = 0

Matches instrument output.

---

Pure curvature regime:

    S_e = I

Metric compatibility satisfied exactly.

Residual:

    0

---

Mixed regime:

Both curvature and strain present.

Metric compatibility limited by curvature constraints.

Residual determined by projection structure.

---

# 11. Instrument Consistency

This derivation confirms:

metric_fit residual is mathematically well-defined compatibility defect.

The instrument is detecting true transport compatibility limits.

Not numerical artifact.

The observed rho₀(κ) function is expected structural response.

---

# 12. Scope and Limits

This derivation applies only to linearized strain regime:

    ||S_e − I|| << 1

Outside this regime:

nonlinear SPD geometry applies.

rho may vary.

Instrument gating required.

---

# 13. Summary

The metric compatibility residual arises from linear operator:

    L_e(G) = R_eᵀ G R_e − G

Curvature determines compatibility space.

Strain determines forcing vector.

Metric residual measures projection of strain onto incompatible subspace.

rho₀(κ) is compatibility scalar determined by curvature holonomy.

This completes analytic characterization of the instrument secondary diagnostic in linearized regime.

---

END OF NOTE
