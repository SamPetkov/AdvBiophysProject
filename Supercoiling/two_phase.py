"""Dimensioned, fixed-linking two-phase DNA mechanics for GapR controls.

This is the convex thermodynamic limit of a stretched/plectonemic model,
not a centerline simulation, molecular dynamics, or a calculation of writhe.
The free energies are the first-order Moroz--Nelson stretched branch and a
quadratic phenomenological plectonemic branch. See Marko, PRE 76, 021926
(2007), and Vanderlinden et al., PNAS Nexus 1, pgac268 (2022), supplement
Eqs. 7--8. Torque and extension are derivatives of THIS same free energy.

GapR concentration is a controlled preparation variable, NOT an inferred
bound fraction or a torsional Hill response. Approximate A, C and preferred
twist endpoints come from Wei et al., NAR 54, gkag729 (2026). A fixed P is
an explicit null; inferring P from an eight-turn buckling width is a
CALIBRATION control, never an independent reproduction of that width.
"""

from __future__ import annotations

from dataclasses import dataclass, replace
from math import isfinite, pi, sqrt


@dataclass(frozen=True)
class Material:
    bp: float = 11100.0
    rise_nm_per_bp: float = 0.34
    bending_nm: float = 40.0
    twist_nm: float = 90.0
    plectoneme_nm: float = 12.0
    relaxed_shift_turns: float = 0.0
    contour_ratio: float = 1.0
    kbt_pnnm: float = 4.114

    @property
    def contour_nm(self) -> float:
        return self.bp * self.rise_nm_per_bp * self.contour_ratio

    @property
    def bare_lk0(self) -> float:
        """Fixed base-pair reference; contour shortening does not remove bp."""
        return self.bp / 10.5

    def validate(self) -> None:
        if not all(isfinite(float(v)) for v in vars(self).values()):
            raise ValueError("Material parameters must be finite")
        if any(getattr(self, k) <= 0 for k in (
            "bp", "rise_nm_per_bp", "bending_nm", "twist_nm",
            "plectoneme_nm", "contour_ratio", "kbt_pnnm",
        )):
            raise ValueError("Lengths, elastic constants and kBT must be positive")


@dataclass(frozen=True)
class Coefficients:
    g_pn: float
    a_pnnm2: float
    b_pnnm2: float
    gprime: float
    aprime: float
    omega_s_per_nm: float
    omega_p_per_nm: float
    torque_b_pnnm: float
    expansion_parameter: float


def coefficients(material: Material, force_pn: float) -> Coefficients:
    """S(omega)=-g+a*omega^2/2, P(omega)=b*omega^2/2, in pN.

    P is held force-independent in this specified model. Substituting an
    empirical P(f) without its force derivative would change the extension.
    At 0.25 pN the high-force expansion is not controlled quantitatively;
    the expansion parameter is returned, not hidden or rounded to zero.
    """
    material.validate()
    if not isfinite(force_pn) or force_pn <= 0:
        raise ValueError("Force must be positive and finite")
    A, C, P, kt = (material.bending_nm, material.twist_nm,
                   material.plectoneme_nm, material.kbt_pnnm)
    eps = sqrt(kt / (A * force_pn))
    g = force_pn * (1.0 - eps)
    ceff = C * (1.0 - C * eps / (4.0 * A))
    a, b = kt * ceff, kt * P
    gp = 1.0 - 0.5 * eps
    ap = kt * C * C * eps / (8.0 * A * force_pn)
    if not (g > 0 and a > b > 0):
        raise ValueError("Two-phase approximation requires g>0 and C_eff>P>0")
    tau = sqrt(2.0 * g * a * b / (a - b))
    ws, wp = tau / a, tau / b
    if gp - 0.5 * ap * ws * ws <= 0:
        raise ValueError("Approximation predicts nonpositive buckling extension")
    return Coefficients(g, a, b, gp, ap, ws, wp, tau, eps)


@dataclass(frozen=True)
class State:
    delta_lk_bare: float
    relaxed_shift_turns: float
    excess_turns: float
    free_energy_pnnm: float
    torque_pnnm: float
    extension_nm: float
    stretched_fraction: float
    stretched_excess_turns: float
    plectonemic_excess_turns: float
    phase: str
    buckling_turns: float
    full_plectoneme_turns: float
    expansion_parameter: float


def equilibrium(
    delta_lk_bare: float,
    material: Material,
    force_pn: float,
    *,
    allow_melting_extrapolation: bool = False,
) -> State:
    """Minimize phase free energy at fixed total linking relative to bare DNA.

    n=delta_lk_bare-relaxed_shift_turns is signed *excess linking*, not twist.
    For a torsionally constrained open tether, linking is understood with
    fixed end frames and a fixed closure convention. No microscopic Tw/Wr
    decomposition is calculated. Plectonemic linking includes twist.

    Negative stress at >=0.5 pN is excluded by default: the GapR experiments
    show strand separation there, a missing phase in this two-state model.
    The explicit override is for mathematical tests, not a biological fit.
    """
    if not isfinite(delta_lk_bare):
        raise ValueError("Applied linking difference must be finite")
    c = coefficients(material, force_pn)
    n = float(delta_lk_bare - material.relaxed_shift_turns)
    if n < -1e-12 and force_pn >= 0.5 and not allow_melting_extrapolation:
        raise ValueError("Negative stress at >=0.5 pN needs a melting phase")
    length = material.contour_nm
    omega = 2.0 * pi * n / length
    w = abs(omega)
    sign = 1.0 if n > 0 else (-1.0 if n < 0 else 0.0)
    if w <= c.omega_s_per_nm:
        x = 1.0
        e = -c.g_pn + 0.5 * c.a_pnnm2 * w * w
        tau = c.a_pnnm2 * omega
        used_ws = omega
        ns, np_ = n, 0.0
        phase = "stretched"
    elif w < c.omega_p_per_nm:
        x = (c.omega_p_per_nm - w) / (c.omega_p_per_nm - c.omega_s_per_nm)
        e = c.torque_b_pnnm * w - c.g_pn * c.a_pnnm2 / (c.a_pnnm2-c.b_pnnm2)
        tau = sign * c.torque_b_pnnm
        used_ws = sign * c.omega_s_per_nm
        ns = x * length * used_ws / (2.0 * pi)
        np_ = (1.0-x) * length * sign * c.omega_p_per_nm / (2.0 * pi)
        phase = "coexistence"
    else:
        x = 0.0
        e = 0.5 * c.b_pnnm2 * w * w
        tau = c.b_pnnm2 * omega
        used_ws = 0.0
        ns, np_ = 0.0, n
        phase = "plectonemic"
    # Envelope theorem at fixed n and material. The plectonemic free energy
    # has no explicit force dependence, so only the stretched phase extends.
    z = length * x * (c.gprime - 0.5 * c.aprime * used_ws * used_ws)
    return State(float(delta_lk_bare), material.relaxed_shift_turns, n,
                 length * e, tau, z, x, ns, np_, phase,
                 length*c.omega_s_per_nm/(2*pi),
                 length*c.omega_p_per_nm/(2*pi), c.expansion_parameter)


def response_fraction(concentration_nm: float) -> float:
    """Wei's concentration titration H(c), not an occupancy measurement.

    Uses approximate reported central Kd=475 nM and Hill=3.25; uncertainties
    30 nM and 0.35 are NOT propagated by this deterministic central curve.
    """
    if not isfinite(concentration_nm) or concentration_nm < 0:
        raise ValueError("Concentration must be nonnegative and finite")
    if concentration_nm == 0:
        return 0.0
    # Evaluate the ratio without taking a large positive concentration power.
    if concentration_nm >= 475.0:
        return 1.0 / (1.0 + (475.0/concentration_nm)**3.25)
    q = (concentration_nm/475.0)**3.25
    return q / (1.0+q)


def infer_plectoneme_stiffness(
    material: Material, force_pn: float, buckling_turns: float
) -> float:
    """Infer P to exactly enforce a selected width; calibration, not a test.

    Width must be relative to this material's relaxed linking reference.
    The inversion follows tau_s=a*omega_s and the common-tangent condition.
    """
    if not isfinite(buckling_turns) or buckling_turns <= 0:
        raise ValueError("Buckling width must be positive and finite")
    # Obtain a and g without requiring the caller's trial P to be admissible.
    material.validate()
    if not isfinite(force_pn) or force_pn <= 0:
        raise ValueError("Force must be positive and finite")
    eps = sqrt(material.kbt_pnnm/(material.bending_nm*force_pn))
    g = force_pn*(1.0-eps)
    a = material.kbt_pnnm*material.twist_nm*(
        1.0-material.twist_nm*eps/(4.0*material.bending_nm))
    if g <= 0 or a <= 0:
        raise ValueError("Inference outside the stretched-branch approximation")
    ws = 2*pi*buckling_turns/material.contour_nm
    b = a*a*ws*ws / (2*g + a*ws*ws)
    result = b/material.kbt_pnnm
    coefficients(replace(material, plectoneme_nm=result), force_pn)
    return result


def gapr_material(
    concentration_nm: float,
    *,
    bp: float = 11100.0,
    plectoneme_nm: float = 12.0,
    contour_loss_fraction: float = 0.0,
    shift_enabled: bool = True,
    stiffness_enabled: bool = True,
    plectoneme_mode: str = "fixed",
    buckling_turns: float = 8.0,
) -> Material:
    """Explicit, separable hypotheses informed by approximate Wei endpoints.

    The default contour loss is zero because the source text does not supply
    a defensible numerical value. Any nonzero value is a sensitivity knob.
    bp=11100 follows Methods; Results says ~11400, so exact tether length is
    unresolved without the experiment-specific supplement/contour fit.
    Width calibration always uses 0.25 pN and is tied to this specified bp.
    """
    if not isfinite(contour_loss_fraction) or not 0 <= contour_loss_fraction < 1:
        raise ValueError("Contour loss must be a fraction in [0,1)")
    h = response_fraction(concentration_nm)
    m = Material(bp=bp, bending_nm=40.0+30.0*h*stiffness_enabled,
                 twist_nm=90.0+30.0*h*stiffness_enabled,
                 plectoneme_nm=plectoneme_nm,
                 relaxed_shift_turns=0.015*(bp/10.5)*h*shift_enabled,
                 contour_ratio=1.0-contour_loss_fraction*h)
    if plectoneme_mode == "width_constrained":
        m = replace(m, plectoneme_nm=infer_plectoneme_stiffness(m, 0.25, buckling_turns))
    elif plectoneme_mode != "fixed":
        raise ValueError("plectoneme_mode must be fixed or width_constrained")
    m.validate()
    return m


def infer_plectoneme_from_slope(
    material: Material,
    force_pn: float,
    slope_nm_per_turn: float,
    buckling_extension_nm: float,
) -> float:
    """Invert an independently supplied postbuckling slope and onset extension.

    This follows our stated turn (not radian) convention and uses 2*pi**2.
    The printed Wei P-inversion expression has a normalization inconsistency
    recorded in evidence/README.md; this function does not assert what their
    analysis code did. It is verified against the forward free-energy model.
    It must not be called independent validation when the same slope fitted P.
    """
    if not all(isfinite(v) for v in (slope_nm_per_turn,buckling_extension_nm)):
        raise ValueError("Slope and onset extension must be finite")
    if slope_nm_per_turn == 0 or buckling_extension_nm <= 0:
        raise ValueError("Nonzero slope and positive onset extension required")
    c=coefficients(material,force_pn)
    cs=c.a_pnnm2/material.kbt_pnnm
    num=c.g_pn*material.contour_nm**2*slope_nm_per_turn**2
    return cs*num/(num+2*pi*pi*material.kbt_pnnm*cs*buckling_extension_nm**2)
