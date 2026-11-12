# Notebook

Mathematica notebooks for the coursework. One notebook per model iteration.

| File | Content | Owner | Status |
|---|---|---|---|
| `M1_base_model.nb` | M1: juvenile J + adult A, water as external parameter | TBD | not started |
| `M2_water_feedback.nb` | M2: water becomes a state variable | TBD | not started |
| `M3_intervention.nb` | M3: management interventions (water input u, timing) | TBD | not started |
| `M4_optional.nb` | Optional: seasonal forcing / 3D+ / chaos | TBD | optional |

`_template.nb` = shared section structure (copy it to start a new model).

## Conventions
- Each notebook must run top-to-bottom from a fresh kernel (Evaluation → Quit Kernel, then Evaluate Notebook).
- Parameters defined once at the top, with units in a comment.
- Use dimensionless variables in the analysis; keep the back-transformation formulas next to them.
- Figures used in the report: export to `../Report/figures/` with the same name as in the report.
