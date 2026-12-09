#!/usr/bin/env wolframscript
(* Export Figures 2, 3, 4 and 6 directly from Wolfram, with default plot styling.
   Run from anywhere:  wolframscript -file code/export_figures.wls
   Output: figures/mma/*.png *)

submission = DirectoryName[DirectoryName[ExpandFileName[$InputFileName]]];
SetDirectory[submission];
Get[FileNameJoin[{submission, "code", "m1.wl"}]];
out = FileNameJoin[{submission, "figures", "mma"}];
If[!DirectoryQ[out], CreateDirectory[out]];

style = {Frame -> True, ImageSize -> 420, BaseStyle -> {FontSize -> 12}};
save[name_, g_] := (Export[FileNameJoin[{out, name}], g, ImageResolution -> 200];
  Print["Saved ", name]);

(* ---------- M1 ---------- *)
p = M1Parameters[];
start = N[M1Equilibrium[0]];
flows = {0, 1200, 1500, 2500};
sols = Association[# -> M1Solve[#, start] & /@ flows];

(* Figure 2: time series *)
fig2a = Plot[Evaluate[Table[sols[q][[1]][t], {q, flows}]], {t, 0, 200},
  Evaluate[Sequence @@ style], PlotRange -> {0, 205},
  FrameLabel -> {"Years after inflow starts", "Sandworms A (individuals)"},
  PlotLabel -> "A  Sandworms",
  Epilog -> {Dashed, Gray, Line[{{0, 40}, {200, 40}}], Text["A = 40", {20, 47}]},
  PlotLegends -> Placed[LineLegend[Row[{"q = ", #, " m\.b3/year"}] & /@ flows], {0.72, 0.72}]];
fig2b = Plot[Evaluate[Table[sols[q][[2]][t], {q, flows}]], {t, 0, 200},
  Evaluate[Sequence @@ style], PlotRange -> {0, 105},
  FrameLabel -> {"Years after inflow starts", "Sandtrout T (individuals)"},
  PlotLabel -> "B  Sandtrout"];
save["fig2_m1_dynamics.png", Grid[{{fig2a, fig2b}}, Spacings -> 2]];

(* Figure 3: phase portraits + transcritical bifurcation *)
phase[q_, label_] := Module[{r = N[M1Rates[q, p]], eq = N[M1Equilibrium[q]], s = sols[q]},
  Show[
    StreamPlot[Evaluate[M1RHS[{a, tr}, r]], {a, 0, 220}, {tr, 0, 125}],
    Plot[{r["death"] a/r["gamma"], r["beta"] a/(r["dT"] (1 + a/r["AScale"]))}, {a, 0, 220},
      PlotStyle -> {Directive[Orange, Dashed, Thick], Directive[Darker[Green], Dashed, Thick]}],
    If[q > 0, ParametricPlot[{s[[1]][t], s[[2]][t]}, {t, 0, 200},
      PlotStyle -> Directive[Red, Thick]], Graphics[{}]],
    Graphics[{PointSize[0.025], Black, Point[eq], Red, Point[start]}],
    Evaluate[Sequence @@ style], PlotRange -> {{0, 220}, {0, 125}},
    FrameLabel -> {"Sandworms A", "Sandtrout T"}, PlotLabel -> label]];

r0 = N[M1Rates[0, p]];
qc = (p["lambda"]/p["alpha"]) (r0["beta"] r0["gamma"]/r0["dT"] - p["muA"]) - p["r0"];
branchA[q_] := r0["AScale"] (r0["beta"] r0["gamma"]/
    (r0["dT"] (p["muA"] + p["alpha"] (q + p["r0"])/p["lambda"])) - 1);
bif = Show[
  Plot[branchA[q], {q, 0, qc}, PlotStyle -> Directive[Blue, Thick]],
  Plot[0, {q, 0, qc}, PlotStyle -> Directive[Red, Dashed, Thick]],
  Plot[0, {q, qc, 3000}, PlotStyle -> Directive[Black, Thick]],
  Graphics[{Dotted, Gray, Line[{{1200, 0}, {1200, 205}}], Line[{{0, 40}, {3000, 40}}],
    Black, Text["q = 1200", {1200, 195}, {-1.1, 0}], Text["A = 40", {2800, 48}],
    PointSize[0.025], Point[{qc, 0}], Text[Row[{Subscript["q", "c"], " \[TildeTilde] ", Round[qc]}], {qc + 300, 15}]}],
  Evaluate[Sequence @@ style], PlotRange -> {{0, 3000}, {-5, 205}},
  FrameLabel -> {"Ecological inflow q (m\.b3/year)", "Equilibrium A"},
  PlotLabel -> "D  Transcritical bifurcation (solid stable, dashed unstable)"];
key = LineLegend[{Directive[Orange, Dashed, Thick], Directive[Darker[Green], Dashed, Thick],
    Directive[Red, Thick]}, {"dA/dt = 0", "dT/dt = 0", "Trajectory from the q = 0 equilibrium"},
  LegendLayout -> "Row"];
fig3 = Column[{GraphicsGrid[{
    {phase[0, "A  q = 0 m\.b3/year"], phase[1500, "B  q = 1,500 m\.b3/year"]},
    {phase[2500, "C  q = 2,500 m\.b3/year"], bif}},
  ImageSize -> 900, Spacings -> {10, 10}], key}, Alignment -> Center];
save["fig3_m1_phase_branch.png", fig3];

(* ---------- M2 (from saved Wolfram results) ---------- *)
m2 = Import[FileNameJoin[{submission, "data", "m2_results.json"}], "RawJSON"];
bc = m2["branchCurves"];
qF = m2["foldFlow"]; qC = m2["criticalFlow"];
fig4a = ListLinePlot[
  {bc["stablePositive"], bc["unstablePositive"], bc["stableExtinction"], bc["unstableExtinction"]},
  Evaluate[Sequence @@ style],
  PlotStyle -> {Directive[Blue, Thick], Directive[Blue, Dashed], Directive[Black, Thick],
    Directive[Black, Dashed]},
  PlotRange -> {{0, 3300}, {-10, 430}},
  Prolog -> {LightGray, Rectangle[{qC, -10}, {qF, 430}]},
  FrameLabel -> {"Ecological inflow q (m\.b3/year)", "Equilibrium A (individuals)"},
  PlotLabel -> "A  Equilibrium branches (grey = bistable)",
  PlotLegends -> Placed[{"Stable positive", "Unstable positive", "Stable extinction",
    "Unstable extinction"}, {0.7, 0.75}]];
ex = m2["basin"]["exampleTrajectories"];
fig4b = ListLinePlot[Lookup[ex, "example"], Evaluate[Sequence @@ style],
  PlotRange -> {{0, 4000}, {0, 150}},
  FrameLabel -> {"Years after startup", "Sandworms A (individuals)"},
  PlotLabel -> "B  Two starting populations at q = 2,500",
  Epilog -> {Dashed, Gray, Line[{{0, 40}, {4000, 40}}], Dotted, Line[{{200, 0}, {200, 150}}]},
  PlotLegends -> Placed[{"Start at 5% of equilibrium", "Start at 70% of equilibrium"}, {0.65, 0.4}]];
save["fig4_m2_branch.png", Grid[{{fig4a, fig4b}}, Spacings -> 2]];

(* Figure 6: ascending and descending supply; the return stops at the first A < 1 *)
endA[row_] := {row["q"], row["end"][[1]]};
truncate[pts_] := Module[{k = FirstPosition[pts[[All, 2]], x_ /; x < 1, {0}][[1]]},
  If[k == 0, pts, Take[pts, k]]];
ramp[run_, log_] := Module[{up = endA /@ run["up"], down},
  down = truncate[Prepend[endA /@ run["down"], Last[up]]];
  If[log, ListLogPlot, ListLinePlot][{up, down}, Evaluate[Sequence @@ style],
    Joined -> True, PlotMarkers -> Automatic,
    PlotRange -> If[log, {{1250, 3150}, {0.5, 500}}, {{1250, 3150}, {0, 350}}],
    FrameLabel -> {"Ecological inflow q (m\.b3/year)", "A at end of each hold"},
    PlotLabel -> Row[{If[log, "B  ", "A  "], run["dwellYears"], "-year holds"}],
    Epilog -> {Dashed, Gray, Line[{{1250, If[log, Log[40], 40]}, {3150, If[log, Log[40], 40]}}],
      If[log, {Dotted, Black, Line[{{1250, 0}, {3150, 0}}],
        Text["A = 1 (functional extinction)", {1300, 0.35}, {-1, 0}]}, {}]},
    PlotLegends -> Placed[{"Increasing q", "Decreasing q"}, {0.3, 0.3}]]];
runs = m2["staircases"];
fig6 = Grid[{{ramp[runs[[1]], False], ramp[runs[[2]], True]}}, Spacings -> 2];
save["fig6_m2_ramp.png", fig6];

Print["Done. Figures in ", out];
