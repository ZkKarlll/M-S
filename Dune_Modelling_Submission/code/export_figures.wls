#!/usr/bin/env wolframscript
(* Export all report figures (1-9) directly from Wolfram, with default plot styling.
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

(* ---------- Figure 1: system diagram ---------- *)
box[{x_, y_}, title_, sub_] := {EdgeForm[Black], White, Rectangle[{x - 1.1, y - 0.45}, {x + 1.1, y + 0.45}],
  Black, Text[Style[title, 12, Bold], {x, y + 0.13}], Text[Style[sub, 10], {x, y - 0.2}]};
arr[a_, b_, lab_, pos_] := {Arrowheads[0.018], Arrow[{a, b}], Text[Style[lab, 10, Italic], pos]};
fig1 = Graphics[{
   box[{0, 3}, "Irrigation input Q", "m\.b3/year"],
   box[{3.4, 3.8}, "Effective irrigation J", "J = (1 - f) Q"],
   box[{3.4, 2.2}, "Habitat inflow q", "q = f Q"],
   box[{7.2, 2.2}, "Free water E", "m\.b3 in habitat"],
   box[{0, 0}, "Sandplankton P", "dynamic in M3"],
   box[{3.4, 0}, "Sandtrout T", "all models"],
   box[{7.2, 0}, "Dormant stock I", "explicit in M3"],
   box[{10.6, 0}, "Sandworms A", "post-dormancy"],
   arr[{1.1, 3.2}, {2.3, 3.7}, "", {0, 0}], arr[{1.1, 2.8}, {2.3, 2.3}, "", {0, 0}],
   arr[{4.5, 2.2}, {6.1, 2.2}, "", {0, 0}],
   arr[{9.6, 2.2}, {8.3, 2.2}, "", {0, 0}],
   Text[Style[Row[{"recharge ", Subscript["r", "0"]}], 10, Italic], {10.3, 2.45}],
   arr[{1.1, 0}, {2.3, 0}, "", {0, 0}], arr[{4.5, 0}, {6.1, 0}, "", {0, 0}], arr[{8.3, 0}, {9.5, 0}, "", {0, 0}],
   arr[{3.9, 0.45}, {6.4, 1.75}, "sealing \[Kappa]TE", {4.6, 1.25}],
   arr[{8.0, 1.75}, {10.3, 0.45}, "mortality \[Alpha]EA", {9.8, 1.3}],
   Dashed, Line[{{10.6, -0.45}, {10.6, -1.0}, {0, -1.0}}],
   Arrowheads[0.018], Arrow[{{0, -1.0}, {0, -0.45}}], Text[Style["recruitment bA (assumed)", 10, Italic], {5.3, -1.25}]
   }, ImageSize -> 900, PlotRange -> {{-1.4, 12}, {-1.5, 4.4}}];
save["fig1_system_scope.png", fig1];

(* ---------- Figure 5: M2 basin slice ---------- *)
basin = Import[FileNameJoin[{submission, "data", "m2_basin.csv"}], "Dataset", HeaderLines -> 1];
rows = Normal[basin];
hiA = m2["basin"]["highEquilibrium"][[1]]; hiT = m2["basin"]["highEquilibrium"][[2]];
dA = hiA/50; dT = hiT/50;
cells = Table[{If[r["outcome"] == "extinction", RGBColor[0.98, 0.8, 0.55], RGBColor[0.7, 0.85, 1]],
    Rectangle[{r["initial_A"] - dA/2, r["initial_T"] - dT/2}, {r["initial_A"] + dA/2, r["initial_T"] + dT/2}]}, {r, rows}];
trialPts = {#, {# hiA, # hiT}} & /@ {0.05, 0.10, 0.15, 0.20, 0.70};
trialCol[f_] := If[f <= 0.15, Darker[Orange], Blue];
basinPanel[range_, label_, showAll_] := Graphics[{EdgeForm[], cells,
    Black, Dashed, Line[{{0, 0}, {hiA, hiT}}], Dashing[{}],
    Table[{trialCol[t[[1]]], PointSize[0.02], Point[t[[2]]], Black,
      Text[Row[{Round[100 t[[1]]], "%"}], t[[2]] + {range[[1, 2]]/30, 0}, {-1, 1.2}]},
      {t, Select[trialPts, showAll || #[[1]] <= 0.2 &]}]},
  Frame -> True, PlotRange -> range, PlotRangeClipping -> True, PlotRangePadding -> None, AspectRatio -> 0.75, ImageSize -> 420, BaseStyle -> {FontSize -> 12},
  FrameLabel -> {"Initial sandworms A", "Initial sandtrout T"}, PlotLabel -> label];
basinKey = SwatchLegend[{RGBColor[0.98, 0.8, 0.55], RGBColor[0.7, 0.85, 1]},
  {"Approaches extinction", "Approaches high equilibrium"}, LegendLayout -> "Row"];
fig5 = Column[{Grid[{{basinPanel[{{0, hiA}, {0, hiT}}, "A  Full grid", True],
     basinPanel[{{0, 55}, {0, 40}}, "B  Low-population region", False]}}, Spacings -> 2], basinKey},
  Alignment -> Center];
save["fig5_m2_basin.png", fig5];

(* ---------- Figures 7 and 8: M3 ---------- *)
traj = Normal[Import[FileNameJoin[{submission, "data", "m3_trajectories.csv"}], "Dataset", HeaderLines -> 1]];
series[case_] := {#["time_years"], #["A"]} & /@ Select[traj, #["case"] == case &];
cases = {"M2", "Instant", "Delay", "Seasonal"};
caseNames = {"M2", "Dynamic P, no delay", "Six-year delay", "Delay + 20-year cycle"};
caseStyle = {Directive[Black, Thick], Directive[Gray, Dashed], Directive[Blue, DotDashed], Directive[Orange]};
m3Range[1500] = {265, 430}; m3Range[2500] = {190, 430};
m3Panel[flow_, diff_, label_, legend_] := Module[{base = series["M2-q" <> ToString[flow]], data},
  data = Table[With[{s = series[c <> "-q" <> ToString[flow]]},
      If[diff, Transpose[{s[[All, 1]], s[[All, 2]] - base[[All, 2]]}], s]], {c, cases}];
  ListLinePlot[data, Evaluate[Sequence @@ style], PlotStyle -> caseStyle,
    FrameLabel -> {"Years since irrigation began", If[diff, "Difference from M2 (individuals)", "Sandworms A (individuals)"]},
    PlotLabel -> label, PlotRange -> If[diff, All, {Automatic, m3Range[flow]}],
    If[legend, PlotLegends -> Placed[LineLegend[caseStyle, caseNames], {0.3, 0.3}], Sequence @@ {}]]];
fig7 = Grid[{
    {m3Panel[1500, False, "A  Mean inflow 1,500 m\.b3/year", False], m3Panel[2500, False, "B  Mean inflow 2,500 m\.b3/year", True]},
    {m3Panel[1500, True, "C  Difference from M2", False], m3Panel[2500, True, "D  Difference from M2", False]}}, Spacings -> {2, 1}];
save["fig7_m3_mechanisms.png", fig7];

late = Normal[Import[FileNameJoin[{submission, "data", "m3_late_cycles.csv"}], "Dataset", HeaderLines -> 1]];
late25 = Select[late, #["case"] == "Seasonal-q2500" &];
t0 = late25[[1, "time_years"]];
aPts = {#["time_years"] - t0, #["A"]} & /@ late25;
qPts = {#["time_years"] - t0, #["input_m3_per_year"]} & /@ late25;
{aMin, aMax} = MinMax[aPts[[All, 2]]]; {qMin, qMax} = MinMax[qPts[[All, 2]]];
toA[qv_] := aMin + (qv - qMin) (aMax - aMin)/(qMax - qMin);
qTicks = {toA[#], #} & /@ Range[1500, 3500, 500];
fig8a = ListLinePlot[{aPts, {#[[1]], toA[#[[2]]]} & /@ qPts}, Evaluate[Sequence @@ style],
  PlotStyle -> {Directive[Blue, Thick], Directive[Orange, Dashed]},
  FrameTicks -> {{Automatic, qTicks}, {Automatic, None}},
  FrameLabel -> {{"Sandworms A (individuals)", "Habitat inflow q (m\.b3/year)"}, {"Years in the last two cycles (years 1560-1600)", None}},
  PlotLabel -> "A  Late cycles at 2,500 m\.b3/year",
  PlotLegends -> Placed[{"Sandworms A (left axis)", "Inflow q (right axis)"}, Below]];
m3m = Import[FileNameJoin[{submission, "data", "m3_metrics.json"}], "RawJSON"];
gapSeries[flow_] := {#["phase_time_years"], #["successive_history_gap_scaled"]} & /@
   m3m["phase_comparison"]["Seasonal-q" <> ToString[flow]];
pertSeries = Table[{#["phase_time_years"], #["scaled_history_gap"]} & /@ run["samples"],
   {run, m3m["phase_perturbation"]["runs"]}];
pertLabels = Table[Row[{"Perturbation ", Superscript[10, Round[Log10[run["initial_relative_worm_perturbation"]]]], " at 2,500"}],
   {run, m3m["phase_perturbation"]["runs"]}];
fig8b = ListLogPlot[Join[{gapSeries[1500], gapSeries[2500]}, pertSeries], Evaluate[Sequence @@ style],
  Joined -> True, PlotMarkers -> Automatic,
  PlotStyle -> {Black, Orange, Directive[Orange, Dashed], Directive[Orange, Dotted]},
  FrameLabel -> {"Year at matching forcing phase", "Six-year history gap (scaled)"},
  PlotLabel -> "B  Convergence at matching phase",
  PlotLegends -> Placed[Join[{"Successive cycles at 1,500", "Successive cycles at 2,500"}, pertLabels], Below]];
save["fig8_m3_periodic.png", Grid[{{fig8a, fig8b}}, Spacings -> 2, Alignment -> Top]];

(* ---------- Figure 9: M1 ensembles ---------- *)
ens = Normal[Import[FileNameJoin[{submission, "data", "m1_ensemble.csv"}], "Dataset", HeaderLines -> 1]];
SeedRandom[1];
strip[group_, label_] := Module[{pts, meds},
  pts = Table[{i + RandomReal[{-0.18, 0.18}], #["minimum_A"]} & /@
      Select[ens, #["group"] == group && #["q_m3_per_year"] == {1200, 1500, 2500}[[i]] &], {i, 3}];
  meds = Table[Median[Select[ens, #["group"] == group && #["q_m3_per_year"] == {1200, 1500, 2500}[[i]] &][[All, "minimum_A"]]], {i, 3}];
  ListPlot[pts, Evaluate[Sequence @@ style], PlotStyle -> (Directive[Opacity[0.55], #] & /@ {Blue, Orange, Red}),
    PlotRange -> {{0.5, 3.5}, {0, 135}},
    FrameTicks -> {{Automatic, None}, {{{1, "1,200"}, {2, "1,500"}, {3, "2,500"}}, None}},
    FrameLabel -> {"Habitat inflow q (m\.b3/year)", "Minimum A over 200 years"},
    PlotLabel -> label,
    Epilog -> {Black, Thick, Table[Line[{{i - 0.25, meds[[i]]}, {i + 0.25, meds[[i]]}}], {i, 3}],
      Gray, Dashed, Thin, Line[{{0.5, 40}, {3.5, 40}}]}]];
fig9 = Grid[{{strip["parameters", "A  Parameter variation (\[PlusMinus]10%)"],
    strip["initial populations", "B  Initial-population variation (\[PlusMinus]50%)"]}}, Spacings -> 2];
save["fig9_m1_ensemble.png", fig9];

Print["Done. Figures in ", out];
