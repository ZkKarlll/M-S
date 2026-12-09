# Assessment mentions

<!-- Source PDF page 1 -->

- **5 Oct [~01:00:00]:** Module handbook (GitHub, linked from Canvas) will eventually contain assessment details; to be released “probably next week”. Second hour of sessions is for project work.
- **15 Oct [~32:50]:** Assignment details not released yet, “will release later”. In assignment reports you’ll want to: enumerate terms of reference; list all quantities with units; separate dependent variables, independent variable (time) and parameters; name parameters by physical meaning.
- **15 Oct [~1:15:50]:** A summary box of dimensionless definitions ($r$, $p$, $\tau$, $\Gamma$ and how to recover $R$, $F$) is the kind of thing that “might appear in your reports”.
- **19 Oct [~50:45]:** “If we were writing our report”, state each fixed point, where it is, and its character across parameter ranges (e.g. stable for $r_\infty < 1$, saddle for $1 < r_\infty < \ldots$, attracting oscillator above, orbit as $r_\infty \to \infty$).
- **19 Oct [~1:44:40]:** Aims to release the **project description and notes by Thursday 22 Oct**; will announce in session.

## 22 Oct [~1:27:00–1:41:30] — Coursework announced (brief is on GitHub)

- **Format:** report; pair project (can choose to do it individually — no easier, same marking). Pairs submit **one report** with both names; no need to tell him pairings.
- **Theme** (optional): “Circle of Life” — the animal kingdom. Invent rules for how animals interact; aim for interesting dynamics, not “everything goes extinct instantly”. Fantasy allowed (even Pokémon) as long as there’s a consistent in-universe justification and the story matches the maths. Previous years’ theme was zombies.
- **Ideas:** multiple species/variants and interactions; book Chapter 6 (rabbits & foxes, seasonal variation, grandparenting effects, cannibalism).
- **Explore:** chaotic dynamics, catastrophes, bifurcations (to be covered later).
- **Assessment criteria** (well defined despite whimsical brief):
  - Set up the system before any maths: variables, assumptions, parameters, units — full dimensional analysis. Last year some students skipped non-dimensionalisation and threw away easy marks.
  - Be iterative: start simple, then add effects; show how complex models map to simpler ones and what features appear/disappear (like logistic growth breaking the rabbit–fox cycles).
  - Apply a range of mathematical/numerical methods: pen-and-paper exact analysis before numerics scores points; built-in solvers (NDSolve) allowed.
  - Analysis: fixed points, their character, basins of attraction; bifurcations; sensitivity to initial conditions (chaos).
  - Interpretation: what results mean in context (gamekeeper/zookeeper/policymaker — control numbers, pens, avoid catastrophe, keep biodiversity).
  - Representation: include **a link to a GitHub repo with the Mathematica notebook**; pictures, graphics, animations; interactive sliders welcome.
- **Length:** **~3000 words** guide, not a hard limit; going much over may cost communication marks.
- **Scope:** roughly **3–4 major model iterations**, each with its own results; don’t report dead ends.
- **Deadline: 10 December, 4:00 pm, submit on Canvas** (PDF fine).

<!-- Source PDF page 2; the final word of the deadline bullet continued onto this page. -->

## Later guidance

- **26 Oct [~59:55]:** Showing a **catastrophe** (and switching between two stable populations) in a multi-species model “would be really cool to see”.
- **26 Oct [~1:09:35, break Q&A]:** No partner? Work alone (about half the class did last year; doable individually) or post in the Teams chat to find one. Marking criteria are the same.
- **26 Oct [~1:12:45]:** The spruce budworm worked example (Strogatz §3.7) is “the kind of process you’re going to follow in the coursework”.
- **26 Oct [~1:46:20–1:48:00]:** In reports, after the maths discuss real-world implications: which parameters you can control (e.g. trees $K$, birds $B$) and what strategy follows. Iterate by adding justified interactions (e.g. slow onset + saturation) and possibly making parameters into dynamic species.
- **26 Oct [~0:00]:** Last year’s recordings available on Panopto (link in Teams and Canvas) — useful for catching up.
- **29 Oct:** No class during reading week (week of 2 Nov).

## After reading week

- **9 Nov [~0:40]:** Lagrangian / Euler–Lagrange methods only work for energy-conserving systems; ecological models usually aren’t, so they’re **not needed for the coursework** (fine not to use them). *[Inferred — transcript unclear here]* Chaos may still occur without energy conservation.
- **9 Nov [~0:44]:** Second hour of sessions = open tutorial — bring project ideas to discuss with him.

## Late November (from recordings)

- **12 Nov [~0:00]:** Past **A / A\*** submissions from the last two years (zombies, SIR) uploaded to **Canvas** — use as a benchmark for write-up style.
- **12 Nov [~0:17]:** Bifurcation diagram convention: **stable = solid, unstable = dashed**. Bifurcations notebook on GitHub has reusable phase-plot + bifurcation-plot code.
- **12 Nov [~0:19]:** Budworm demo with a **piecewise time-varying parameter** (12 → 20 → 12): population stays on the outbreak branch after the parameter returns = hysteresis shown in a time simulation.
- **12 Nov [~0:39]:** "If I have no idea about a system, I just draw it" (stream plot first). Use exact numbers for fixed points, decimals for fast plotting.
- **16 Nov [~0:20]:** Missing minus signs are "the biggest source of error"; sanity-check signs with special cases.
- **19 Nov [~0:05–0:10]:** Analysis "always starts with finding where the fixed points are and working out their character".
- **19 Nov [~0:55–1:05]:** How he demonstrates chaos: perturb the initial condition by $10^{-3}, 10^{-4}, \ldots$ and overlay — prediction time grows only linearly per decade (exponential divergence, Lyapunov exponent). Poincaré section: points = periodic, curve = quasi-periodic, scattered = chaos.
- **19 Nov [~1:16]:** Rest of session = coursework Q&A (not recorded).
- **23 Nov [~0:15]:** Separate quantities into **system parameters**, **initial conditions** and **simulation settings** ($T$, $\Delta t$) — "always good to have in your mind which category these belong to". Too large $\Delta t$ in Euler creates spurious period doubling / chaos.
- **23 Nov [~0:33]:** Numerical bifurcation diagrams: run long, **discard transients** (e.g. first 1000 of 2000 steps).
- **26 Nov [~0:00]:** Last main lecture; following week = bonus material (floating point). Second hours = project discussion.
- **26 Nov [~0:10]:** `WhenEvent` for discrete events (bounce, restitution) — losses can come only from events. *[Inferred — not said in lecture]* Same tool could model discrete interventions in our model (e.g. pulsed water release).
