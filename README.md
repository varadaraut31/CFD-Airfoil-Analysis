# CFD Airfoil Analysis — NACA 4-Digit Series

![Python](https://img.shields.io/badge/Python-3.10%2B-blue?logo=python)
![MATLAB](https://img.shields.io/badge/MATLAB-R2022b%2B-orange?logo=mathworks)
![License](https://img.shields.io/badge/License-MIT-green)

This is one of my undergraduate projects where I analyzed the aerodynamic performance of NACA 4-digit airfoils using both Python and MATLAB. I wanted to go beyond just using software like XFOIL as a black box and actually understand what's happening under the hood — so I coded the panel method and thin-airfoil theory myself from scratch.

The project covers pressure distributions, velocity flow fields, lift and drag polars, and how performance changes with Reynolds number and Mach number.

---

## Why I Did This

In my Aerodynamics course we kept using XFOIL without really understanding it. I got curious about how it actually works, so I decided to implement a simplified version myself. It took a while to get the panel method working correctly but I learned a lot more than I expected — especially about how camber shifts the zero-lift angle and how skin friction dominates drag at low Reynolds numbers.

---

## What's Inside

```
cfd-airfoil-analysis/
│
├── python/
│   ├── airfoil_analysis.py           # geometry, polars, velocity field, Re & Mach study
│   └── panel_method_simulation.py    # Hess-Smith panel method coded from scratch
│
├── matlab/
│   └── airfoil_analysis_matlab.m     # same analysis independently done in MATLAB
│
├── results/                          # all plots saved here when you run the scripts
│   ├── 01_geometry.png
│   ├── 02_polars.png
│   ├── 03_pressure.png
│   ├── 04_velocity_field.png
│   ├── 05_reynolds_sensitivity.png
│   ├── 06_mach_effect.png
│   ├── 07_panel_method_cp.png
│   ├── 08_panel_polar.png
│   └── 09_panel_flowfield.png
│
├── docs/
│   └── theory_notes.md               # my notes on the theory behind everything
│
└── README.md
```

---

## Sample Output

| Airfoil Geometry | Aerodynamic Polars |
|:-:|:-:|
| ![geometry](results/01_geometry.png) | ![polars](results/02_polars.png) |

| Velocity Field (α = 6°) | Panel Method Cp |
|:-:|:-:|
| ![velocity](results/04_velocity_field.png) | ![cp](results/07_panel_method_cp.png) |

---

## How to Run

### Python

Make sure you have Python 3.10+ installed, then:

```bash
pip install numpy scipy matplotlib
```

Run the main analysis:
```bash
cd python
python airfoil_analysis.py
```

Run the panel method:
```bash
python panel_method_simulation.py
```

All plots save automatically to the `results/` folder.

### MATLAB

Open `matlab/airfoil_analysis_matlab.m` in MATLAB R2022b or newer and press Run. Figures export to `results/` automatically.

---

## Airfoils Compared

I compared four airfoils across angles of attack from −6° to 20°:

- **NACA 0012** — symmetric, used as baseline
- **NACA 2412** — classic general aviation airfoil (used on the Cessna 172)
- **NACA 4412** — more camber, higher lift
- **NACA 6412** — highest camber in this study

---

## Results Summary

Performance at α = 6°, Re = 3×10⁶:

| Airfoil   | Cl     | Cd      | L/D    |
|-----------|--------|---------|--------|
| NACA 0012 | 0.658  | 0.00821 | 80.2   |
| NACA 2412 | 0.920  | 0.00895 | 102.8  |
| NACA 4412 | 1.183  | 0.00991 | 119.3  |
| NACA 6412 | 1.447  | 0.01108 | 130.5  |

Main takeaway: more camber gives more lift at the same angle of attack, but you pay for it with a more negative pitching moment and slightly higher drag. For a UAV design, NACA 2412 or 4412 is the sweet spot depending on cruise speed requirements.

---

## Theory Used

- Thin-airfoil theory for lift and moment coefficients
- Hess-Smith panel method for surface pressure (coded from scratch)
- Prandtl-Glauert correction for compressibility up to M = 0.85
- Empirical drag model splitting skin friction, pressure drag, and induced drag

Full derivations and notes are in `docs/theory_notes.md`.

---

## References

- Anderson, J.D. — *Fundamentals of Aerodynamics*
- Katz & Plotkin — *Low-Speed Aerodynamics*
- Abbott & von Doenhoff — *Theory of Wing Sections*
- NACA Technical Report 824

---

## About

I'm a 4th year Aerospace Engineering student. This project was self-initiated — not a class assignment. I built it to deepen my understanding of aerodynamics and sharpen my scientific computing skills in Python and MATLAB.

Feel free to fork it or reach out if you have questions.

**Varada Sudhir Raut**  
[Email(varadaraut31@gmail.com)] | [LinkedIn(https://www.linkedin.com/in/varada-raut-a202712b9/)] | [GitHub(https://github.com/varadaraut31)]
