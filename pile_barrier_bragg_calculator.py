"""
pile_barrier_bragg_calculator.py
--------------------------------
Lightweight educational & preliminary engineering sizing toolkit for periodic wave
barriers (pile rows / filled trenches) based strictly on classical public textbook
solid-state / elastodynamic periodic-media theory:

  1. Classical Bragg Scattering Condition & Filling-Fraction Estimate:
       f_Bragg,n = n * c_eff / (2 * a * cos(theta))
  2. Exact 1D Periodic Two-Phase Stratified Bloch-Floquet Transfer Matrix ( Kronig-Penney /
     Thomson-Haskell 1D phononic unit cell ):
       cos(q * a) = cos(k1*d1)*cos(k2*d2) - 0.5*(Z1/Z2 + Z2/Z1)*sin(k1*d1)*sin(k2*d2)
     yielding complex Bloch wavenumber q(omega) = q_r + i * q_i, exact passbands (q_i = 0)
     and Bragg attenuation stopbands (q_i > 0).
  3. Finite N-Row Periodic Barrier Insertion Loss & Transmission Spectrum:
       T_N(f) = |t_N(f)|,   IL_dB(f) = -20 * log10(|t_N(f)|)
     via exact 2x2 viscoelastic unit-cell transfer-matrix cascading M^N.

Zero external dependencies (pure Python 3 standard library: math, cmath, typing).
Note: This script implements public 1D/effective-medium textbook formulations for rapid
engineering pre-sizing and teaching. For rigorous 2D/3D multi-row cylindrical pile-scattering
closed-form analytical solutions (Graf's addition theorem), please refer to:
  Wu, M., Wang, B., Ba, Z., Dai, K., & Liang, J. (2024). Engineering Structures, 315, 118480.
"""

from __future__ import annotations

import cmath
import math
from typing import Dict, List, Sequence


def rayleigh_speed_ratio(nu: float) -> float:
    """Exact root c_R / c_S of the Rayleigh secular equation for isotropic elastic half-space."""
    if not (-0.99 < nu < 0.5):
        raise ValueError("Poisson's ratio nu must lie in (-0.99, 0.5).")
    xi_ratio = (0.5 - nu) / (1.0 - nu)  # (c_S / c_P)^2
    # Solve R(s) = s^3 - 8*s^2 + (24 - 16*xi_ratio)*s - 16*(1 - xi_ratio) = 0 for s = (c_R/c_S)^2 in (0.5, 1.0)
    lo, hi = 0.5, 0.9999
    for _ in range(64):
        mid = 0.5 * (lo + hi)
        val = (mid ** 3) - 8.0 * (mid ** 2) + (24.0 - 16.0 * xi_ratio) * mid - 16.0 * (1.0 - xi_ratio)
        if val < 0.0:
            lo = mid
        else:
            hi = mid
    return math.sqrt(0.5 * (lo + hi))


def bragg_center_frequencies(
    lattice_a_m: float,
    vs_soil_ms: float,
    nu_soil: float = 0.30,
    incidence_deg: float = 0.0,
    orders: Sequence[int] = (1, 2, 3),
) -> Dict[str, object]:
    """
    Compute classical Bragg center frequencies f_n = n * c / (2 * a * cos(theta))
    for both shear (SH/SV) waves and Rayleigh surface waves.
    """
    if lattice_a_m <= 0 or vs_soil_ms <= 0:
        raise ValueError("Lattice constant a and soil shear velocity vs_soil_ms must be positive.")
    cos_th = math.cos(math.radians(incidence_deg))
    if cos_th <= 0.05:
        raise ValueError("Incidence angle must be < 87 degrees.")
    cr_ratio = rayleigh_speed_ratio(nu_soil)
    vr_soil_ms = cr_ratio * vs_soil_ms

    sh_freqs = [round(n * vs_soil_ms / (2.0 * lattice_a_m * cos_th), 4) for n in orders]
    rayleigh_freqs = [round(n * vr_soil_ms / (2.0 * lattice_a_m * cos_th), 4) for n in orders]
    return {
        "lattice_a_m": lattice_a_m,
        "vs_soil_ms": vs_soil_ms,
        "vr_soil_ms": round(vr_soil_ms, 3),
        "incidence_deg": incidence_deg,
        "bragg_sh_hz": sh_freqs,
        "bragg_rayleigh_hz": rayleigh_freqs,
    }


def effective_row_properties(
    lattice_a_m: float,
    pile_diameter_m: float,
    rho_soil: float,
    vs_soil_ms: float,
    rho_pile: float,
    vs_pile_ms: float,
    xi_soil: float = 0.02,
    xi_pile: float = 0.005,
) -> Dict[str, float]:
    """
    Map a periodic cylindrical pile row (diameter d, transverse spacing a) onto an
    equivalent 1D two-phase phononic unit cell of thickness a = d_soil + d_eff
    preserving areal filling fraction phi_f = pi * d^2 / (4 * a^2).
    """
    if pile_diameter_m <= 0 or pile_diameter_m >= lattice_a_m:
        raise ValueError("Pile diameter d must satisfy 0 < d < lattice_a_m.")
    phi_f = math.pi * (pile_diameter_m ** 2) / (4.0 * (lattice_a_m ** 2))
    # Effective homogenized inclusion slab thickness d2 = sqrt(phi_f) * a (or areal equivalent phi_f * a)
    d2 = phi_f * lattice_a_m
    d1 = lattice_a_m - d2
    return {
        "filling_fraction": phi_f,
        "d_soil_m": d1,
        "d_pile_eq_m": d2,
        "rho_soil": rho_soil,
        "vs_soil_ms": vs_soil_ms,
        "xi_soil": xi_soil,
        "rho_pile": rho_pile,
        "vs_pile_ms": vs_pile_ms,
        "xi_pile": xi_pile,
    }


def bloch_1d_dispersion_and_transmission(
    freqs_hz: Sequence[float],
    lattice_a_m: float,
    pile_diameter_m: float,
    n_rows: int = 4,
    rho_soil: float = 1850.0,
    vs_soil_ms: float = 180.0,
    rho_pile: float = 2450.0,
    vs_pile_ms: float = 2300.0,
    xi_soil: float = 0.015,
    xi_pile: float = 0.005,
) -> Dict[str, List[float]]:
    """
    Evaluate 1D Kronig-Penney / Bloch-Floquet complex dispersion q(f)*a and finite
    N-row periodic transmission |T_N(f)| and Insertion Loss IL(f) [dB].

    Uses exact 2x2 wave-amplitude transfer matrices across N periodic unit cells embedded
    in a homogeneous soil medium of complex impedance Z_1.
    """
    eq = effective_row_properties(
        lattice_a_m=lattice_a_m,
        pile_diameter_m=pile_diameter_m,
        rho_soil=rho_soil,
        vs_soil_ms=vs_soil_ms,
        rho_pile=rho_pile,
        vs_pile_ms=vs_pile_ms,
        xi_soil=xi_soil,
        xi_pile=xi_pile,
    )
    d1 = eq["d_soil_m"]
    d2 = eq["d_pile_eq_m"]

    c1 = vs_soil_ms * cmath.sqrt(1.0 + 2.0j * xi_soil)
    c2 = vs_pile_ms * cmath.sqrt(1.0 + 2.0j * xi_pile)
    z1 = rho_soil * c1
    z2 = rho_pile * c2
    impedance_term = 0.5 * (z1 / z2 + z2 / z1)

    # Undamped counterpart for clean Bloch band-edge identification
    z1_0 = rho_soil * vs_soil_ms
    z2_0 = rho_pile * vs_pile_ms
    imp_0 = 0.5 * (z1_0 / z2_0 + z2_0 / z1_0)

    qa_real_pi: List[float] = []
    qa_imag: List[float] = []
    trans_amp: List[float] = []
    il_db: List[float] = []
    in_bandgap: List[int] = []

    def mat_mul(a, b):
        return (
            (a[0][0] * b[0][0] + a[0][1] * b[1][0], a[0][0] * b[0][1] + a[0][1] * b[1][1]),
            (a[1][0] * b[0][0] + a[1][1] * b[1][0], a[1][0] * b[0][1] + a[1][1] * b[1][1]),
        )

    for f in freqs_hz:
        if f <= 1e-9:
            qa_real_pi.append(0.0)
            qa_imag.append(0.0)
            trans_amp.append(1.0)
            il_db.append(0.0)
            in_bandgap.append(0)
            continue

        w = 2.0 * math.pi * f
        # 1. Undamped Kronig-Penney discriminant for exact Bragg stopband flag (|cos(q*a)| > 1)
        k1_0 = w / vs_soil_ms
        k2_0 = w / vs_pile_ms
        disp_cos_0 = math.cos(k1_0 * d1) * math.cos(k2_0 * d2) - imp_0 * math.sin(k1_0 * d1) * math.sin(k2_0 * d2)
        is_bg = 1 if abs(disp_cos_0) > 1.0 else 0
        in_bandgap.append(is_bg)

        # Complex Bloch wavenumber q*a (principal branch with Im(q*a) >= 0)
        qa_0 = cmath.acos(disp_cos_0)
        if qa_0.imag < 0:
            qa_0 = -qa_0
        qa_real_pi.append(round(abs(qa_0.real) / math.pi, 6))
        qa_imag.append(round(abs(qa_0.imag), 6))

        # 2. Damped viscoelastic 2x2 wave-basis transfer matrix for one symmetric unit cell:
        #    [soil (d1/2)] -> [pile_eq (d2)] -> [soil (d1/2)]
        #    For u(x) = A*exp(+i*k*x) + B*exp(-i*k*x), tau(x) = i*omega*Z*(A*exp(+i*k*x) - B*exp(-i*k*x)),
        #    mapping [A_in; B_in] (left) from [A_out; B_out] (right) gives:
        #      M00 = [cos(k2*d2) - i*p_sum*sin(k2*d2)] * exp(-i*k1*d1)
        #      M01 = [-i*p_dif*sin(k2*d2)]
        #      M10 = [+i*p_dif*sin(k2*d2)]
        #      M11 = [cos(k2*d2) + i*p_sum*sin(k2*d2)] * exp(+i*k1*d1)
        #    so 0.5*(M00 + M11) = cos(k1*d1)*cos(k2*d2) - p_sum*sin(k1*d1)*sin(k2*d2) = cos(q*a) identically!
        k1 = w / c1
        k2 = w / c2

        cos2 = cmath.cos(k2 * d2)
        sin2 = cmath.sin(k2 * d2)
        p_sum = 0.5 * (z2 / z1 + z1 / z2)
        p_dif = 0.5 * (z2 / z1 - z1 / z2)

        em_full = cmath.exp(-1.0j * k1 * d1)
        ep_full = cmath.exp(+1.0j * k1 * d1)
        m00 = (cos2 - 1.0j * p_sum * sin2) * em_full
        m01 = (-1.0j * p_dif * sin2)
        m10 = (+1.0j * p_dif * sin2)
        m11 = (cos2 + 1.0j * p_sum * sin2) * ep_full
        m_unit = ((m00, m01), (m10, m11))

        # Cascade N rows
        m_tot = ((1.0 + 0.0j, 0.0j), (0.0j, 1.0 + 0.0j))
        base = m_unit
        p_n = n_rows
        while p_n > 0:
            if p_n & 1:
                m_tot = mat_mul(m_tot, base)
            base = mat_mul(base, base)
            p_n >>= 1

        # With radiation condition beyond row N (B_out = 0), t_N = 1 / m_tot[0][0]
        t_n = abs(1.0 / m_tot[0][0])
        t_n = min(1.2, max(1e-6, t_n))
        trans_amp.append(round(t_n, 6))
        il_db.append(round(-20.0 * math.log10(t_n), 4))

    return {
        "freqs_hz": list(freqs_hz),
        "qa_real_over_pi": qa_real_pi,
        "qa_imag": qa_imag,
        "in_bandgap": in_bandgap,
        "transmission_ratio": trans_amp,
        "insertion_loss_db": il_db,
        "filling_fraction": round(eq["filling_fraction"], 5),
    }


if __name__ == "__main__":
    # Self-verification example: 4-row concrete pile barrier (d = 0.80 m, spacing a = 1.50 m) in soft clay/silt (Vs = 150 m/s)
    info = bragg_center_frequencies(lattice_a_m=1.50, vs_soil_ms=150.0, nu_soil=0.33)
    freqs = [0.5 * k for k in range(1, 241)]  # 0.5 Hz to 120 Hz
    res = bloch_1d_dispersion_and_transmission(
        freqs_hz=freqs,
        lattice_a_m=1.50,
        pile_diameter_m=0.80,
        n_rows=4,
        vs_soil_ms=150.0,
        vs_pile_ms=2350.0,
    )
    bg_freqs = [f for f, flag in zip(res["freqs_hz"], res["in_bandgap"]) if flag == 1]
    max_il = max(res["insertion_loss_db"])
    print(f"[Self-Test] Classical 1st Bragg SH = {info['bragg_sh_hz'][0]} Hz | Rayleigh = {info['bragg_rayleigh_hz'][0]} Hz")
    print(f"[Self-Test] Filling fraction = {res['filling_fraction']:.3f} | Peak 4-row Insertion Loss = {max_il:.2f} dB")
    assert len(bg_freqs) > 10 and max_il > 15.0, "Bandgap verification failed!"
    print("[Self-Test] PASSED.")
