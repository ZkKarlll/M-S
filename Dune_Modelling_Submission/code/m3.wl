(* DESE71019: staged ODE and fixed-delay comparisons for model M3. *)
BeginPackage["DuneM3`"];

SolveCase::usage = "SolveCase[mode, meanQ, amplitude, period, endTime] integrates M2, Instant, or Delay from the same q=0 positive equilibrium. Units are years, individuals, and cubic metres.";
InitialWormPerturbation::usage = "InitialWormPerturbation is the fractional change to the starting sandworm stock and its constant history. All other starting stocks stay at equilibrium.";
StateAt::usage = "StateAt[solution, t] gives {P,T,I,A,E} in physical units. I is missing in the two models without a separate dormant stock.";
RunStudy::usage = "RunStudy[folder] reruns all M3 comparisons, writes CSV and JSON into folder/data, and returns the reported metrics.";
TracePlot::usage = "TracePlot[solution] plots the post-dormancy worm trajectory of a single comparison.";

Begin["`Private`"];

(* Exact inputs prevent accidental machine-precision parameters in the refinement runs. *)
recruitment = 20;
planktonProgress = 1/100;
planktonExit = 1;
troutProgress = 1/20;
troutExit = 1/5;
dormantDeath = 1/25;
wormDeath = 1/100;
consumption = 1/200;
waterLoss = 5;
sealing = 1/10;
waterMortality = 1/20000;
backgroundWater = 1000;
delay = 6;
survival = Exp[-dormantDeath delay];
wormRecruitment = survival troutProgress;

(* Positive equilibrium before irrigation. Every comparison shares its A,T,E. *)
baselineA = (2500 survival - 800 +
    Sqrt[(800 - 2500 survival)^2 - 12 (40000 - 100000 survival)])/6;
baselineP = recruitment baselineA/(planktonExit + consumption baselineA);
baselineT = planktonProgress baselineP/troutExit;
baselineI = troutProgress baselineT (1 - survival)/dormantDeath;
baselineE = backgroundWater/(waterLoss + sealing baselineT);
baseline = {baselineP, baselineT, baselineI, baselineA, baselineE};

evaluationHorizon = 200;
populationFloor = 40;
drainageFraction = 1/5;
minimumMeanIrrigation = 4800;
sampleStep = 1/4;
phaseHorizon = 1600;
phaseGoal = 11;
phaseMaxStep = 1/4;

Options[SolveCase] = {
  WorkingPrecision -> MachinePrecision, AccuracyGoal -> 9,
  PrecisionGoal -> 9, MaxStepSize -> 1/2, InitialWormPerturbation -> 0
};

SolveCase::badcase = "Expected M2, Instant or Delay with nonnegative supply, 0 <= amplitude <= 1, a positive period, a positive end time, and a positive initial sandworm stock.";

SolveCase[mode_String, meanQ_?NumericQ, amplitude_?NumericQ, period_?NumericQ,
    endTime_?NumericQ, OptionsPattern[]] := Module[
  {time, p, tr, i, a, e, branch, flow, troutRecruitment, adultInflow,
   waterEquation, wormEquation, troutEquation, planktonEquation, dormantEquation,
   equations, variables, solution, seconds, inst, precision, maxStep, goalA, goalP, wormStart},
  wormStart = 1 + OptionValue[InitialWormPerturbation];
  If[! MemberQ[{"M2", "Instant", "Delay"}, mode] ||
      ! TrueQ[meanQ >= 0 && 0 <= amplitude <= 1 && period > 0 && endTime > 0 && wormStart > 0],
    Message[SolveCase::badcase]; Return[$Failed]];
  branch = mode === "Delay";
  flow = meanQ * (1 + amplitude Sin[2 Pi time/period]);
  troutRecruitment = If[mode === "M2",
    recruitment baselineA a[time]/(planktonExit + consumption baselineA a[time]),
    baselineP p[time]];
  adultInflow = wormRecruitment baselineT tr[If[branch, time - delay, time]];
  planktonEquation = (p'[time] == (
    recruitment baselineA a[time] -
    (planktonExit + consumption baselineA a[time]) baselineP p[time])/baselineP);
  troutEquation = (tr'[time] == planktonProgress troutRecruitment/baselineT - troutExit tr[time]);
  dormantEquation = (i'[time] == (troutProgress baselineT tr[time] - adultInflow)/baselineI -
    dormantDeath i[time]);
  wormEquation = (a'[time] == adultInflow/baselineA -
    (wormDeath + waterMortality baselineE e[time]) a[time]);
  waterEquation = (e'[time] == (flow + backgroundWater)/baselineE -
    (waterLoss + sealing baselineT tr[time]) e[time]);
  Switch[mode,
    "M2",
    variables = {tr, a, e};
    equations = {troutEquation, wormEquation, waterEquation, tr[0] == 1, a[0] == wormStart, e[0] == 1},
    "Instant",
    variables = {p, tr, a, e};
    equations = {planktonEquation, troutEquation, wormEquation, waterEquation,
      p[0] == 1, tr[0] == 1, a[0] == wormStart, e[0] == 1},
    "Delay",
    variables = {p, tr, i, a, e};
    equations = {planktonEquation, troutEquation, dormantEquation, wormEquation, waterEquation,
      p[time /; time <= 0] == 1, tr[time /; time <= 0] == 1, i[time /; time <= 0] == 1,
      a[time /; time <= 0] == wormStart, e[time /; time <= 0] == 1}
  ];
  precision = OptionValue[WorkingPrecision];
  maxStep = OptionValue[MaxStepSize];
  goalA = OptionValue[AccuracyGoal];
  goalP = OptionValue[PrecisionGoal];
  {seconds, solution} = AbsoluteTiming[
    NDSolveValue[equations, variables, {time, 0, endTime},
      WorkingPrecision -> precision, AccuracyGoal -> goalA, PrecisionGoal -> goalP,
      MaxStepSize -> maxStep, MaxSteps -> Infinity]];
  If[! ListQ[solution] || ! AllTrue[solution, Head[#] === InterpolatingFunction &] ||
      Min[Last[First[#["Domain"]]] & /@ solution] < endTime,
    Return[$Failed]];
  inst = Switch[mode, "M2", {2, 4, 5}, "Instant", {1, 2, 4, 5}, "Delay", {1, 2, 3, 4, 5}];
  <|"mode" -> mode, "mean_q" -> meanQ, "amplitude" -> amplitude, "period" -> period,
    "end" -> endTime, "seconds" -> seconds, "interpolants" -> solution, "indices" -> inst|>
];

StateAt[simulation_Association, time_?NumericQ] := Module[{indices, result},
  indices = simulation["indices"];
  result = ConstantArray[Missing["NotModelled"], Length[baseline]];
  result[[indices]] = baseline[[indices]] (#[time] & /@ simulation["interpolants"]);
  If[simulation["mode"] === "M2",
    result[[1]] = recruitment result[[4]]/(planktonExit + consumption result[[4]])];
  result
];

wormInterpolation[result_] := result["interpolants"][[FirstPosition[result["indices"], 4][[1]]]];
wormAt[result_, t_?NumericQ] := baselineA wormInterpolation[result][t];
inputAt[result_, t_?NumericQ] :=
  result["mean_q"] * (1 + result["amplitude"] Sin[2 Pi t/result["period"]]);

(* Refine extrema inside each sign-changing interpolation-derivative bracket. *)
wormExtrema[result_, start_, stop_] := Module[
  {interpolation, derivative, times, slopes, brackets, t, roots},
  interpolation = wormInterpolation[result];
  derivative = Derivative[1][interpolation];
  times = Subdivide[start, stop, Ceiling[(stop - start)/sampleStep]];
  slopes = derivative /@ times;
  brackets = Pick[Partition[times, 2, 1], Map[Times @@ # < 0 &, Partition[slopes, 2, 1]]];
  roots = (t /. FindRoot[derivative[t] == 0, {t, #[[1]], #[[2]]}, Method -> "Brent"]) & /@ brackets;
  MinMax[baselineA (interpolation /@ Join[times, roots])]
];

meanInput[result_, duration_] := Module[{angular = 2 Pi/result["period"]},
  N[result["mean_q"] * (1 + result["amplitude"] * (1 - Cos[angular duration])/(angular duration))]
];

summary[result_] := Module[{h = evaluationHorizon, range, mean, effective},
  range = wormExtrema[result, 0, h];
  mean = meanInput[result, h];
  effective = mean (1 - drainageFraction)/drainageFraction;
  <|"mode" -> result["mode"], "mean_q_m3_per_year" -> mean,
    "input_amplitude_fraction" -> result["amplitude"], "period_years" -> result["period"],
    "input_volume_m3" -> mean h, "mean_effective_irrigation_m3_per_year" -> effective,
    "minimum_worms" -> range[[1]], "maximum_worms" -> range[[2]], "worms_at_h" -> wormAt[result, h],
    "clears_irrigation" -> (effective >= minimumMeanIrrigation),
    "clears_population" -> (range[[1]] >= populationFloor), "solve_seconds" -> result["seconds"]|>
];

phaseRun[flow_, perturbation_] := SolveCase["Delay", flow, 1/2, 20, phaseHorizon,
  AccuracyGoal -> phaseGoal, PrecisionGoal -> phaseGoal, MaxStepSize -> phaseMaxStep,
  InitialWormPerturbation -> perturbation];

scaledHistoryGap[reference_, candidate_, referenceTime_, candidateTime_] :=
  Max[Abs[Flatten[Table[
    (StateAt[reference, referenceTime + offset] - StateAt[candidate, candidateTime + offset])/baseline,
    {offset, Subdivide[-delay, 0, 48]}]]]];

phaseCycle[result_, time_] := Module[{period, span, gap, aRange, water},
  period = result["period"];
  span = time - period;
  gap = scaledHistoryGap[result, result, span, time];
  aRange = wormExtrema[result, span, time];
  water = StateAt[result, #][[5]] & /@ Subdivide[span, time, Ceiling[period/sampleStep]];
  <|"phase_time_years" -> time, "worms_at_phase" -> wormAt[result, time],
    "minimum_worms_over_cycle" -> aRange[[1]], "maximum_worms_over_cycle" -> aRange[[2]],
    "peak_to_peak_worms" -> Subtract @@ Reverse[aRange], "peak_to_peak_water_m3" -> Max[water] - Min[water],
    "successive_history_gap_scaled" -> gap|>
];

historyIdentityError[result_] := Module[{history, rebuilt, u, segments},
  history[x_?NumericQ] := If[x <= 0, N[baselineT], StateAt[result, x][[2]]];
  rebuilt[at_?NumericQ] := Module[{points},
    points = Join[{at - delay}, Select[Range[0, at, delay], at - delay < # < at &], {at}];
    NIntegrate[troutProgress history[u] Exp[-dormantDeath (at - u)],
      Evaluate[Prepend[points, u]], AccuracyGoal -> 9, PrecisionGoal -> 9]
  ];
  segments = {0, 3, 6, 20, 50, 100, evaluationHorizon};
  Max[(Abs[StateAt[result, #][[3]] - rebuilt[#]] & /@ segments)/baselineI]
];

xyRows[name_, simulation_, times_] := Function[time, Module[{state},
  state = StateAt[simulation, time];
  Join[{name, time, inputAt[simulation, time]}, Replace[state, _Missing -> "", {1}]]]
] /@ times;

(* Keep the CSV export independent of format paclets or a front end. *)
csvField[value_String] := "\"" <> StringReplace[value, "\"" -> "\"\""] <> "\"";
csvField[value_?NumericQ] := StringReplace[ToString[N[value], InputForm], "*^" -> "e"];
writeCSV[file_String, rows_List] := Module[{stream = OpenWrite[file, CharacterEncoding -> "UTF8"]},
  WriteString[stream, StringRiffle[(StringRiffle[csvField /@ #, ","] &) /@ rows, "\n"], "\n"];
  Close[stream]
];

jsonForm[value_Association] := Map[jsonForm, value];
jsonForm[value_List] := jsonForm /@ value;
jsonForm[value_?NumericQ] := N[value];
jsonForm[value_] := value;

TracePlot[result_Association] := ListLinePlot[
  Table[{time, wormAt[result, time]}, {time, 0, result["end"], 1/2}],
  Frame -> True, FrameLabel -> {"Time (years)", "Post-dormancy worms (individuals)"},
  PlotStyle -> RGBColor[0.07, 0.48, 0.46], ImageSize -> Large];

RunStudy[folder_String] := Module[
  {data, group, main, long, refined, phases, phaseTimes, grid, perturbations, perturbed, perturbationGaps,
   checks, result, flow, simulation, path, csvRows, phaseRows, positiveSamples, normalized},
  data = FileNameJoin[{folder, "data"}];
  If[! DirectoryQ[data], CreateDirectory[data, CreateIntermediateDirectories -> True]];
  (* Keep the established Seasonal case keys for the multi-year periodic runs. *)
  group = <|
    "M2" -> {"M2", 0}, "Instant" -> {"Instant", 0},
    "Delay" -> {"Delay", 0}, "Seasonal" -> {"Delay", 1/2}|>;
  main = Association @ Flatten @ Table[
    With[{label = key <> "-q" <> ToString[flow], args = group[key]},
      label -> SolveCase[args[[1]], flow, args[[2]], 20, evaluationHorizon]],
    {flow, {1500, 2500}}, {key, Keys[group]}];
  long = Association @ Table[
    "Seasonal-q" <> ToString[flow] -> phaseRun[flow, 0],
    {flow, {1500, 2500}}];
  perturbations = {1/1000, 1/10000};
  perturbed = phaseRun[2500, #] & /@ perturbations;
  refined = Association @ Table["Seasonal-q" <> ToString[flow] ->
    SolveCase["Delay", flow, 1/2, 20, evaluationHorizon, WorkingPrecision -> 30,
      AccuracyGoal -> 16, PrecisionGoal -> 16, MaxStepSize -> 1/4], {flow, {1500, 2500}}];
  grid = Flatten[Table[
    With[{trajectory = SolveCase["Delay", flow, amplitude, period, evaluationHorizon]},
      summary[trajectory]], {flow, {1500, 2500}}, {amplitude, {1/4, 3/4}}, {period, {10, 40}}], 2];
  If[MemberQ[Join[Values[main], Values[long], Values[refined], perturbed], $Failed], Return[$Failed]];
  phaseTimes = {200, 400, 800, 1200, phaseHorizon};
  phases = Association @ KeyValueMap[Function[{label, trajectory},
    label -> (phaseCycle[trajectory, #] & /@ phaseTimes)], long];
  perturbationGaps = MapThread[Function[{perturbation, trajectory},
    <|"initial_relative_worm_perturbation" -> perturbation,
      "samples" -> Table[<|"phase_time_years" -> time,
        "scaled_history_gap" -> scaledHistoryGap[long["Seasonal-q2500"], trajectory, time, time]|>,
        {time, phaseTimes}]|>
  ], {perturbations, perturbed}];
  positiveSamples = Min[Flatten[Table[
    Cases[StateAt[simulation, time], _?NumberQ],
    {simulation, Values[main]}, {time, 0, evaluationHorizon, sampleStep}]]] > 0;
  checks = Association @ KeyValueMap[Function[{label, high},
    Module[{ordinary = main[label], times, difference, ordinaryMinimum, refinedMinimum},
      times = Range[0, evaluationHorizon, sampleStep];
      difference = Max[Abs[Flatten[Table[(StateAt[ordinary, t] - StateAt[high, t])/baseline, {t, times}]]]];
      ordinaryMinimum = First[wormExtrema[ordinary, 0, evaluationHorizon]];
      refinedMinimum = First[wormExtrema[high, 0, evaluationHorizon]];
      label -> <|"max_scaled_trajectory_difference" -> difference,
        "absolute_minimum_worms_difference" -> Abs[ordinaryMinimum - refinedMinimum],
        "relative_dormant_history_identity_error" -> historyIdentityError[ordinary],
        "refined_solve_seconds" -> high["seconds"]|>
    ]], refined];
  result = <|"description" -> "Successively restore dynamic plankton, fixed delay, and multi-year periodic inflow",
    "wolfram_version" -> $Version, "method" -> "NDSolveValue on states scaled by the positive q=0 equilibrium",
    "equilibrium_order" -> {"P", "T", "I", "A", "E"}, "pre_irrigation_equilibrium" -> baseline,
    "settings" -> <|"h_years" -> evaluationHorizon, "delay_years" -> delay,
      "phase_extension_years" -> phaseHorizon, "sample_step_years" -> sampleStep,
      "phase_accuracy_and_precision_goals" -> phaseGoal, "phase_max_step_years" -> phaseMaxStep,
      "primary_accuracy_and_precision_goals" -> 9, "primary_max_step_years" -> 1/2,
      "refinement_working_precision" -> 30, "refinement_accuracy_and_precision_goals" -> 16,
      "refinement_max_step_years" -> 1/4, "minimum_worms" -> populationFloor,
      "drainage_fraction" -> drainageFraction,
      "minimum_mean_effective_irrigation_m3_per_year" -> minimumMeanIrrigation|>,
    "comparisons" -> Map[summary, main], "seasonal_amplitude_period_grid" -> grid,
    "phase_comparison" -> phases,
    "phase_perturbation" -> <|"mean_q_m3_per_year" -> 2500, "runs" -> perturbationGaps|>,
    "validation" -> checks,
    "all_sampled_main_trajectories_positive" -> positiveSamples|>;
  csvRows = Flatten[KeyValueMap[xyRows[#1, #2, Range[0, evaluationHorizon, sampleStep]] &, main], 1];
  phaseRows = Flatten[KeyValueMap[
      xyRows[#1, #2, Range[phaseHorizon - 2 #2["period"], phaseHorizon, sampleStep]] &, long], 1];
  path[name_] := FileNameJoin[{data, name}];
  writeCSV[path["m3_trajectories.csv"], Prepend[csvRows,
    {"case", "time_years", "input_m3_per_year", "P", "T", "I", "A", "E"}]];
  writeCSV[path["m3_late_cycles.csv"], Prepend[phaseRows,
    {"case", "time_years", "input_m3_per_year", "P", "T", "I", "A", "E"}]];
  normalized = jsonForm[result];
  If[Export[path["m3_metrics.json"], normalized, "RawJSON"] === $Failed, Return[$Failed]];
  normalized
];

End[];
EndPackage[];
