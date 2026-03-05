# Theory Notes

These are my notes on the methods used in this project. I wrote them
partly to document what I did, partly to make sure I actually understood it.

---

## NACA 4-Digit Geometry

A NACA `MPXX` airfoil is described by three numbers:
- **M** — max camber as % of chord
- **P** — chordwise position of max camber (tenths)
- **XX** — max thickness as % of chord

So NACA 2412 has 2% camber at 40% chord, 12% thick.

### Thickness distribution
```
yt(x) = (t/0.2) × [0.2969√x − 0.1260x − 0.3516x² + 0.2843x³ − 0.1015x⁴]
```
The coefficients come from NACA Report 824 — they're fitted to match the
NACA standard thickness shape, including the open trailing edge.

### Camber line
```
yc = m/p²  × (2px − x²)          for 0 ≤ x ≤ p
yc = m/(1−p)² × (1−2p+2px−x²)   for p < x ≤ 1
```

Surface points are displaced perpendicular to the camber line using
the local slope angle θ = arctan(dyc/dx).

---

## Thin-Airfoil Theory

For an inviscid, incompressible, thin airfoil:

**Lift coefficient:**
```
Cl = 2π(α − α_L0)
```
The zero-lift angle is approximately `α_L0 = −2m` degrees for a cambered airfoil.

**Lift curve slope** is 2π/rad ≈ 0.1097/deg — this is a theoretical upper
bound; real airfoils are a bit lower due to viscous effects.

**Quarter-chord pitching moment:**
```
Cm_c/4 = −(π/2) × m × (1 − 2p)
```
This is negative (nose-down) for positive camber, which makes sense
physically — the extra lift near the LE creates a pitching moment.

---

## Hess-Smith Panel Method

This is the main thing I learned building this project.

### The idea
1. Break the airfoil surface into N flat panels
2. Put a constant-strength **source** on each panel (strength σ_j)
3. Add a constant **vortex** γ across all panels to generate lift
4. Enforce: normal velocity = 0 at each panel midpoint (flow tangency)
5. Enforce: Kutta condition — smooth flow at trailing edge

### The linear system
For each control point i, the normal velocity from all sources and the
vortex must cancel the freestream normal component:

```
Σ_j [A_ij × σ_j] + B_i × γ = −V∞ · n̂_i
```

Add one more equation for Kutta: tangential velocities at TE panels sum to zero.

Solve the (N+1) × (N+1) system → get σ and γ.

### Post-processing
```
Vt_i = V∞·t̂_i + (vortex tangential contribution)
Cp_i = 1 − (Vt_i / V∞)²
Cl   = ρ V∞ Γ / (½ ρ V∞² c)   [Kutta-Joukowski]
```

### Honest assessment
My implementation is a simplified version. The off-diagonal influence
coefficients for source panels are approximated, which is why the Cl
values from the panel method look a bit off compared to the thin-airfoil
results. A proper Hess-Smith implementation needs to integrate the
velocity contribution from each panel analytically — that's what I'd
do if I were taking this further.

---

## Prandtl-Glauert Correction

For subsonic compressible flow:
```
Cl_compressible = Cl_incompressible / √(1 − M²)
```
This blows up as M → 1, which is why it's only valid for M < ~0.7.
Above that you need transonic corrections (Karman-Tsien or full CFD).

---

## Drag Breakdown

I split drag into three physical components:

| Component | Formula | Physical origin |
|-----------|---------|----------------|
| Skin friction | `0.074 / Re^0.2` | Turbulent boundary layer friction |
| Pressure drag | `0.006 × t/c` | Thickness-driven adverse pressure gradient |
| Induced drag | `Cl² / (π × AR)` | Trailing vortex system (assuming AR = 8) |

This is rough — a real analysis would integrate Cp to get pressure drag
and use boundary-layer equations for friction. But the scaling is correct.

---

## References

- Anderson, J.D. *Fundamentals of Aerodynamics*, 6th ed.
- Katz & Plotkin. *Low-Speed Aerodynamics*, 2nd ed.
- Abbott & von Doenhoff. *Theory of Wing Sections*, Dover.
- NACA Technical Report 824 (airfoil data)
