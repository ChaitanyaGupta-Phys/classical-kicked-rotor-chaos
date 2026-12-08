# Chaotic Behaviour in the Classical Kicked Rotator

Numerical investigation of Hamiltonian chaos, resonance islands, maximal Lyapunov exponents, and anomalous momentum diffusion in the classical $\delta$-kicked rotator (Chirikov standard map)—implemented entirely from scratch in Python without external scientific libraries.

## Key Physics & Numerical Results
* **Resonance & Phase-Space Topology:** Investigation of primary resonance near $p_0 = 2\pi / T = 4\pi$ (for $T = 0.5\text{ s}$) and breakdown of invariant tori across the effective critical kick strength $K_c^{\text{eff}} = K_c / T^2 = 3.8865$ ($K_c = 0.9716$).
* **Floating-Point Sensitivity:** Demonstration of numerical precision instability at fixed-points ($\theta_0 = 2\pi, p_0 = 0$) caused by floating-point representation limits.
* **Maximal Lyapunov Exponent ($\lambda_{\max}$):** Implementation of numerical calculation of maximal Lyapunov exponent with periodic renormalization.
* **Anomalous Momentum Diffusion:** Determination of ensemble-averaged momentum variance across $N = 10^4$ kicks at $K = 12$, fit to the power law equation $\langle (\Delta p_N)^2 \rangle = 1.053\,N^{1.317}$ ($r^2 = 0.9998$), capturing superdiffusion ($1 < \beta < 2$).

## Repository Structure
* `library.py` — Custom numerical methods library built from scratch without external scientific packages.
* `krotor.py` — Core dynamical equations, standard map discretization, and Lyapunov/diffusion routines.
* `project_main.py` — Main driver script for parameter sweeps and phase-space diagram generation.
* `report.pdf` — 4-page report covering analytical derivations and quantitative findings.
* `presentation.pdf` — Full slide deck featuring multi-panel phase-space evolutions and trajectory divergence plots.

## Usage
```bash
python project_main.py
```
