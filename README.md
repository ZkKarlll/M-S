# Dune Ecosystem — Modelling & Simulation Coursework

Imperial College London · DESE71019 Modelling and Simulation (2026/27)  
Team: Selina Gao, Karl

A dynamic-systems study of the desert ecosystem in Frank Herbert's *Dune*: how changes in the water environment affect whether the sandworm population persists, and which interventions reduce the risk of collapse.

> **Status:** research question and scope are being finalised (Stage 1). Wording below is a draft.

## Research question (draft)
How does adding surface water to the desert affect the persistence of the sandworm population, is there an irreversible collapse threshold, and which water-management strategies avoid it?

## Model iterations (planned)
| Model | What it adds | Notebook |
|---|---|---|
| M1 Base population | Juvenile J + adult A sandworms; water as an external parameter | `Notebook/M1_base_model.nb` |
| M2 Environmental feedback | Water becomes a state variable that interacts with the population | `Notebook/M2_water_feedback.nb` |
| M3 Management intervention | Controllable water input and intervention timing; strategy comparison | `Notebook/M3_intervention.nb` |
| M4 (optional) | Seasonal forcing / higher-dimensional dynamics | `Notebook/M4_optional.nb` |

Each model: variables and units → non-dimensionalisation → fixed points and stability → phase portraits → bifurcations → ensemble simulations → interpretation.

## Repository structure
```
Notebook/      Mathematica notebooks, one per model (start from _template.nb)
Report/        Report source and exported figures (Report/figures/)
References/    Sources: course material, textbooks, Dune evidence
Lecture Notes/ Our notes from each lecture (.md)
```

## How to run
1. Open a notebook in Wolfram Mathematica (latest version, Imperial site licence).
2. Evaluation → Quit Kernel, then Evaluation → Evaluate Notebook.
3. Every notebook runs top to bottom from a fresh kernel; parameters are defined once at the top with units.

## Submission
Report (~3000 words, PDF) on **Canvas**, linking to this repository. Deadline: **10 Dec 2026, 16:00**.

## Key sources
- Assessment brief: https://github.com/fourier-space/Modelling-and-Simulation/tree/main/Assessment
- Strogatz, *Nonlinear Dynamics and Chaos*, §3.7 (spruce budworm)
- Danby, *Computer Modeling*, Ch. 6
- Herbert, *Dune* (1965), Appendix I "The Ecology of Dune"

Full list in `References/README.md`.
