# Gap circulation certification

Habib Hamam · v1.0.0 · MIT

This software computes bounds on circulation in a hidden region of a two-dimensional incompressible flow. Given a circular rim, velocity observations, a target disk and an enstrophy budget, the notebook tests whether the resulting interval excludes zero. It compares individual harmonic tolerances with a joint Fourier bound.

## Reproduce the study

Use a Python 3.12 Jupyter environment. From this directory run `python -m pip install -r requirements.txt` and `python verify.py`. Open `Gap_Circulation_Certification.ipynb` in the same environment and run all cells in order. The notebook simulates three periodic decaying turbulence trajectories with fixed seeds. No external datasets or credentials are required.

The script computes the ellipse eigenvalue estimates and disk projection checks. The notebook writes Figures and turbulence_results in the working directory. Extract reference_outputs.zip into a separate directory to compare the results without overwriting the reference files. Floating-point details may differ between platforms.

## Experiments

- E1–E4 compare boundary moments, projected enstrophy, circulation intervals and sign errors.
- E5 distinguishes compatibility, budget validity and empirical coverage.
- E6–E7 vary harmonic order and compute the budget at which a sign is no longer forced.
- E8 and E10 replay the same bounded perturbations with separate and joint tolerances. E9 assesses transfer across simulation times.

There are 4,320 targets nested in 480 test gaps on two held-out trajectories. For E8 and E10, the field budget_ok for an intersection requires all participating budgets to cover the reference enstrophy. With 1% component noise and true enstrophy, the joint rule returns 503 decisions and the separate rule 321. The estimated residual budget gives 169 joint decisions, of which 131 pass the simultaneous validity check. The empirical quantiles are not deterministic upper bounds.

## Citation

Habib Hamam (2026). Gap circulation certification for planar incompressible flow, version 1.0.0. https://github.com/hamamh66/gap-circulation-certification
