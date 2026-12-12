<div align="center">

# `pile-barrier-bragg-calculator`

**Preliminary Engineering Sizing & Educational Bloch–Floquet Bragg Bandgap Calculator for Periodic Wave Barriers**  
*周期排桩/隔振沟屏障布拉格（Bragg）隔振带隙初选速算与弹性波衰减教学演示工具包*

**[Academic Homepage (`mengtaowu.com`)](https://mengtaowu.com)** · **[Interactive Web Tools](https://mengtaowu.com/resources.html)** · **[Single-File Python Script (`pile_barrier_bragg_calculator.py`)](./pile_barrier_bragg_calculator.py)**

</div>

<p align="center">
  <img src="./pile-bragg-wave-attenuation.gif" alt="Passband wave transmission vs. 1st Bragg stopband exponential Bloch attenuation across a 4-row periodic barrier" width="98%" />
</p>

<p align="center">
  <img src="./pile-bragg-bandgap-overview.png" alt="Classical 1D Kronig-Penney / Bloch-Floquet dispersion and multi-row insertion loss: (a) Re(qa)/pi, (b) Im(qa), (c) Insertion loss (2, 4, 6 rows)" width="98%" /><br/>
  <sub><b>Classical 1D Kronig–Penney / Bloch–Floquet preliminary sizing outputs:</b> <b>(a)</b> Normalized Bloch wavenumber Re(<i>qa</i>)/&pi;; <b>(b)</b> Complex stopband attenuation constant Im(<i>qa</i>); <b>(c)</b> Finite <i>N</i>-row insertion loss spectrum (2, 4, and 6 rows).</sub>
</p>

---

## Scope & Positioning | 工具定位

This lightweight, zero-dependency Python script implements **classical public solid-state & elastodynamic periodic-media textbook formulations** for rapid engineering pre-sizing (selecting pile spacing $a$, pile diameter $d$, and row number $N$ to target a specific environmental or seismic vibration frequency band) and graduate teaching:

1. **Classical Bragg Scattering Frequencies (`bragg_center_frequencies`)**:  
   Evaluates $f_{\text{Bragg},n} = n c / (2 a \cos\theta)$ for both shear waves ($c_S$) and exact secular-root Rayleigh surface waves ($c_R$).
2. **1D Equivalent Phononic Unit-Cell Bloch–Floquet Dispersion (`bloch_1d_dispersion_and_transmission`)**:  
   Solves the classical Kronig–Penney / Thomson–Haskell dispersion relation $\cos(qa) = \cos(k_1 d_1)\cos(k_2 d_2) - \frac{1}{2}(Z_1/Z_2 + Z_2/Z_1)\sin(k_1 d_1)\sin(k_2 d_2)$ for complex Bloch wavenumbers $q(\omega) = q_r + \mathrm{i}q_i$.
3. **Finite $N$-Row Viscoelastic Insertion Loss (`IL_dB`)**:  
   Cascades $2\times 2$ damped wave-transfer matrices $\mathbf{M}^N$ to estimate multi-row transmission ratios $|T_N(f)|$ and insertion loss $\mathrm{IL}(f) = -20\log_{10}|T_N(f)|$.

---

## Quick Start | 快速上手

```python
from pile_barrier_bragg_calculator import (
    bragg_center_frequencies,
    bloch_1d_dispersion_and_transmission,
)

# 1. Estimate 1st–3rd Bragg center frequencies for spacing a = 1.50 m in soft soil (Vs = 150 m/s)
bragg = bragg_center_frequencies(lattice_a_m=1.50, vs_soil_ms=150.0, nu_soil=0.33)
print("1st Bragg (SH / Rayleigh) [Hz]:", bragg["bragg_sh_hz"][0], bragg["bragg_rayleigh_hz"][0])

# 2. Evaluate 1D equivalent Bloch stopbands & 4-row insertion loss (0.5 to 120 Hz)
freqs = [0.5 * k for k in range(1, 241)]
res = bloch_1d_dispersion_and_transmission(
    freqs_hz=freqs,
    lattice_a_m=1.50,
    pile_diameter_m=0.80,
    n_rows=4,
    vs_soil_ms=150.0,
    vs_pile_ms=2350.0,
)
print(f"Filling fraction = {res['filling_fraction']:.3f} | Peak 4-row IL = {max(res['insertion_loss_db']):.1f} dB")
```

Run built-in verification:

```bash
python3 pile_barrier_bragg_calculator.py
```

---

## Further Reading & Related Publications | 延伸阅读与学术交流

For rigorous **2D/3D multi-row cylindrical pile multiple-scattering theory** (Graf's cylindrical wave addition theorem, exact complex dispersion determinants, and oblique wave attenuation in elastic or fluid-saturated half-spaces), please refer to our peer-reviewed publications (inquiries for academic exchange are welcome via **[mtwu@scu.edu.cn](mailto:mtwu@scu.edu.cn)**):

```bibtex
@article{wu2024engstruct,
  author  = {Wu, Mengtao and Wang, Bin and Ba, Zhenning and Dai, Kaoshan and Liang, Jianwen},
  title   = {Propagation attenuation of elastic waves in multi-row infinitely periodic pile barriers: A closed-form analytical solution},
  journal = {Engineering Structures},
  volume  = {315},
  pages   = {118480},
  year    = {2024},
  doi     = {10.1016/j.engstruct.2024.118480}
}
```

**Maintainer**: **[Dr. Mengtao Wu (`吴孟桃`)](https://mengtaowu.com)**, Department of Civil Engineering, Sichuan University, Chengdu 610065, China (`mtwu@scu.edu.cn`).  
Released under the [MIT License](./LICENSE).
