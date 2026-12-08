# Architectural Plan: Subsurface Heat Modeling in TDTR

## 1. Overview & Physical Formulation

In standard Time-Domain Thermoreflectance (TDTR), 100% of the pump pulse energy is assumed to be absorbed at the topmost surface ($z = 0$). In systems with semitransparent top layers (e.g. thin metal transducers, 2D materials, oxides, or dielectric overlayers), a fraction $f_{\text{sub}}$ of the pump pulse energy penetrates and is absorbed at an internal layer interface, while $(1 - f_{\text{sub}})$ is absorbed at the top surface.

The probe pulse continues to detect temperature at the top surface ($z = 0$) via thermoreflectance. Because heat diffusion in linear media satisfies the superposition principle, the surface temperature response is the linear combination of the responses from each heat component:

$$\Delta T_{\text{surf}}(t) = (1 - f_{\text{sub}}) \cdot \Delta T_{\text{surf, top}}(t) + f_{\text{sub}} \cdot \Delta T_{\text{surf, sub}}(t)$$

```mermaid
graph TD
    Pump[Pump Laser Pulse] -->|Fraction 1 - f_sub| Surf[Top Surface z=0]
    Pump -->|Fraction f_sub| SubInt[Top Interface of Subsurface Layer j]
    Surf -->|Thermal Green Function G_top| SurfTemp[Superposed Surface Temperature Rise]
    SubInt -->|Thermal Green Function G_sub| SurfTemp
    Probe[Probe Laser Pulse] -->|Measures Reflected Signal| SurfTemp
```

### Green's Function & Transfer Matrix Derivation

For spatial frequency $k$ and excitation frequency $\omega$:
1. **Top Surface Green's Function $G_{\text{top}}(k, \omega)$**:
   $$G_{\text{top}}(k, \omega) = \frac{B_0^+ + B_0^-}{\gamma_0 (B_0^- - B_0^+)}$$
2. **Subsurface Heat Green's Function $G_{\text{sub}}(k, \omega)$**:
   When heat enters at the top interface of layer $j$ (depth $z_j$), Green's function reciprocity (and conservation in the layer transfer matrices) establishes that the temperature at the top surface $z = 0$ produced by unit heat flux at $z_j$ equals the temperature at $z_j$ produced by unit heat flux at $z = 0$:
   $$G_{\text{sub}}(k, \omega) = \frac{B_j^+ + B_j^-}{\gamma_0 (B_0^- - B_0^+)}$$
   This is also mathematically identical to the parallel stack formulation of [`bifdv5_corrected.py`](C:/Users/david/software%20projects/bidirectional-TDTR/bifdv5_corrected.py:63):
   $$G_{\text{sub}}(k, \omega) = \frac{Z_{\text{parallel}}(k, \omega)}{D(k, \omega)}$$
   where $Z_{\text{parallel}} = \frac{Z_u Z_d}{Z_u + Z_d}$ and $D$ is the transfer matrix element linking $z=0$ to $z=z_j$.
3. **Effective Superposed Transfer Function $G_{\text{eff}}(k, \omega)$**:
   $$G_{\text{eff}}(k, \omega) = (1 - f_{\text{sub}}) G_{\text{top}}(k, \omega) + f_{\text{sub}} G_{\text{sub}}(k, \omega)$$

Because Hankel integration and Fourier harmonic summation over the laser pulse train are linear operations, integrating $G_{\text{eff}}$ yields the exact superposed reflectance signal:
$$\Delta R_{\text{total}}(\tau) = (1 - f_{\text{sub}}) \Delta R_{\text{top}}(\tau) + f_{\text{sub}} \Delta R_{\text{sub}}(\tau)$$
$$\text{Ratio}(\tau) = -\frac{\text{Re}[\Delta R_{\text{total}}(\tau)]}{\text{Im}[\Delta R_{\text{total}}(\tau)]}$$

---

## 2. Planned Changes by Module

### A. [`tdtr/config.py`](tdtr/config.py:88) - Experiment Configuration
- Add fields to [`ExperimentParams`](tdtr/config.py:88):
  - `subsurface_layer: Optional[int] = None`: 1-indexed target layer whose top interface absorbs secondary heat (e.g., `2` for interface between layer 1 and layer 2).
  - `subsurface_fraction: float = 0.0`: Fraction $f_{\text{sub}} \in [0.0, 1.0]$ of pump energy deposited at that interface. Defaults to `0.0` for full backward compatibility.

### B. [`tdtr/model.py`](tdtr/model.py:34) - Thermal Physics Engine
- In [`tdtr_temp()`](tdtr/model.py:34):
  - Accept `subsurface_layer: Optional[int] = None` and `subsurface_fraction: float = 0.0`.
  - During the bottom-up layer recursion ($n = N-1 \dots 1$), record coefficients $B^+_j$ and $B^-_j$ at the top interface of `subsurface_layer`.
  - Compute $G_{\text{top}}$ and $G_{\text{sub}}$, and combine into $G_{\text{eff}} = (1 - f_{\text{sub}}) G_{\text{top}} + f_{\text{sub}} G_{\text{sub}}$.
- In [`tdtr_refl()`](tdtr/model.py:142):
  - Pass `subsurface_layer` and `subsurface_fraction` into [`tdtr_temp()`](tdtr/model.py:34).
- In [`ss_heating()`](tdtr/model.py:240):
  - Pass `subsurface_layer` and `subsurface_fraction` so steady-state heating accounts for subsurface energy deposition.
- In [`calculate_sensitivities()`](tdtr/model.py:287):
  - Support sensitivity to `f_sub` (subsurface heat fraction).

### C. [`tdtr/fitting.py`](tdtr/fitting.py:66) - Parameter Optimization & Uncertainty
- In [`parse_param_string()`](tdtr/fitting.py:66):
  - Recognize `'f_sub'` as a valid fittable parameter name.
- In [`get_param_value()`](tdtr/fitting.py:81) & [`apply_params_to_sample()`](tdtr/fitting.py:99):
  - Get and set `subsurface_fraction` on [`ExperimentParams`](tdtr/config.py:88).
  - Constrain $0 \le f_{\text{sub}} \le 1.0$ during bounded least squares optimization.
- In [`compute_uncertainties()`](tdtr/fitting.py:255):
  - Propagate uncertainties including `f_sub`.

### D. [`main.py`](main.py:267) - CLI & Workflow
- Add CLI arguments:
  - `--subsurface-layer`: Target layer index (1-indexed).
  - `--subsurface-fraction`: Heat fraction ($0.0$ to $1.0$).
- Allow `'f_sub'` in `--fit-params`.
- Print subsurface heat details in console summary and report.

### E. [`test_tdtr.py`](test_tdtr.py:1) - Test Suite
- Add verification tests:
  1. `f_sub = 0.0` matches standard TDTR results exactly.
  2. `subsurface_layer = 1` matches standard TDTR results for any `f_sub`.
  3. Physical validation: Subsurface heating at layer 2 introduces expected phase delay in thermal arrival at surface.
  4. Optimization test: Parameter fitting recovers synthetic `f_sub` accurately.
