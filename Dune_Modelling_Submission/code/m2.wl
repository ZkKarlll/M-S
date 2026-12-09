(* Three-state M2: ecological water and recruitment feedback. Time is in years. *)
BeginPackage["DuneM2`"];

RunM2::usage = "RunM2[folder] recomputes M2 equilibria, trajectories, basin and supply tests; writes data/m2_results.json and data/m2_basin.csv.";
M2Trajectory::usage = "M2Trajectory[q, {A0,T0,E0}, horizon] returns a function of time with state order {A,T,E}. A0,T0 must be positive.";
M2Equilibria::usage = "M2Equilibria[q] returns nonnegative three-state equilibria and Jacobian stability.";
M2Plots::usage = "M2Plots[results] draws the equilibrium and staircase comparisons.";

Begin["`Private`"];

(* Exact parameters avoid loss of precision when refining the numerical solve. *)
beta = 1/5;
gamma = Exp[-(1/25) 6]/20;
adultScale = 200;
troutExit = 1/5;
troutScale = beta adultScale/troutExit;
adultLoss = 1/100;
waterDeath = 1/20000;
backgroundWater = 1000;
waterLoss = 5;
seal = 1/10;
recruitment = beta gamma/troutExit;
designFloor = 40;
functionalExtinctionFloor = 1;

qOfS[s_, feedback_: seal] :=
  (waterLoss + feedback troutScale (1 - s)) (recruitment s - adultLoss)/waterDeath - backgroundWater;
foldS[feedback_] := ((waterLoss + feedback troutScale) recruitment + feedback troutScale adultLoss)/
  (2 feedback troutScale recruitment);
qCritical = qOfS[1];
sFold = foldS[seal];
qFold = qOfS[sFold];
kCritical = waterLoss recruitment/(troutScale (recruitment - adultLoss));

positiveState[s_] := {
  adultScale (1/s - 1), troutScale (1 - s),
  (recruitment s - adultLoss)/waterDeath
};

positiveEquilibria[q_] := Module[{a, b, c, discriminant, candidates},
  a = -seal troutScale recruitment;
  b = (waterLoss + seal troutScale) recruitment + seal troutScale adultLoss;
  c = -(waterLoss + seal troutScale) adultLoss - waterDeath (q + backgroundWater);
  discriminant = b^2 - 4 a c;
  If[discriminant < 0, Return[{}]];
  candidates = {(-b + Sqrt[discriminant])/(2 a), (-b - Sqrt[discriminant])/(2 a)};
  positiveState /@ Select[DeleteDuplicates[candidates], adultLoss/recruitment <= # < 1 &]
];

rhs[q_, {a_, tr_, e_}] := {
  gamma tr - (adultLoss + waterDeath e) a,
  beta a/(1 + a/adultScale) - troutExit tr,
  q + backgroundWater - (waterLoss + seal tr) e
};

jacobian[{a_, tr_, e_}] := {
  {-(adultLoss + waterDeath e), gamma, -waterDeath a},
  {beta/(1 + a/adultScale)^2, -troutExit, 0},
  {0, -seal e, -(waterLoss + seal tr)}
};

equilibriumRow[q_, state_] := Module[{rates, dominant, numericState = N[state, 45]},
  rates = Re[Eigenvalues[N[jacobian[numericState], 35]]];
  dominant = Max[rates];
  <|"state" -> N[state, 35], "maxRealEigenvalue" -> dominant,
    "type" -> Which[Abs[dominant] < 10^-12, "critical", dominant < 0, "stable", True, "saddle"],
    "residualMax" -> Max[Abs[rhs[q, numericState]]]|>
];

M2Equilibria[q_?NumericQ] := equilibriumRow[q, #] & /@
  Prepend[positiveEquilibria[q], {0, 0, (backgroundWater + q)/waterLoss}];

(* E stays continuous at each input switch. Logarithms preserve the strictly
   positive biological state during long high-water dwells. *)
solveDynamic[q_, initial_, horizon_, waterTime_, feedback_, precision_, goal_, step_, stopAtA_: None] :=
  Module[{aLog, trLog, water, t, start, equations},
    (* Freeze the already computed end state between solves at its available precision. *)
    start = Rationalize[N[{Log[initial[[1]]], Log[initial[[2]]], initial[[3]]}, precision + 8], 0];
    equations = {
      aLog'[t] == gamma Exp[trLog[t] - aLog[t]] - adultLoss - waterDeath water[t],
      trLog'[t] == beta Exp[aLog[t] - trLog[t]]/(1 + Exp[aLog[t]]/adultScale) - troutExit,
      waterTime water'[t] == q + backgroundWater - (waterLoss + feedback Exp[trLog[t]]) water[t],
      aLog[0] == start[[1]], trLog[0] == start[[2]], water[0] == start[[3]]
    };
    If[stopAtA =!= None, AppendTo[equations, WhenEvent[aLog[t] == Log[stopAtA], "StopIntegration"]]];
    NDSolveValue[equations, {aLog, trLog, water}, {t, 0, horizon}, WorkingPrecision -> precision,
      AccuracyGoal -> goal, PrecisionGoal -> goal, MaxStepSize -> step,
      MaxSteps -> Infinity, Method -> "BDF"]
  ];

solveQS[q_, initial_, horizon_, feedback_, precision_, goal_, step_] :=
  Module[{aLog, trLog, t, start},
    start = Rationalize[N[Log[initial[[1 ;; 2]]], precision + 8], 0];
    NDSolveValue[{
      aLog'[t] == gamma Exp[trLog[t] - aLog[t]] - adultLoss -
        waterDeath (q + backgroundWater)/(waterLoss + feedback Exp[trLog[t]]),
      trLog'[t] == beta Exp[aLog[t] - trLog[t]]/(1 + Exp[aLog[t]]/adultScale) - troutExit,
      aLog[0] == start[[1]], trLog[0] == start[[2]]
    }, {aLog, trLog}, {t, 0, horizon}, WorkingPrecision -> precision,
      AccuracyGoal -> goal, PrecisionGoal -> goal, MaxStepSize -> step,
      MaxSteps -> Infinity, Method -> "BDF"]
  ];

stateAt[solution_, t_] := {Exp[solution[[1]][t]], Exp[solution[[2]][t]], solution[[3]][t]};
qsStateAt[solution_, t_, q_, feedback_] := With[{trout = Exp[solution[[2]][t]]},
  {Exp[solution[[1]][t]], trout, (q + backgroundWater)/(waterLoss + feedback trout)}
];

M2Trajectory[q_?NumericQ, initial_List, horizon_?NumericQ] :=
  With[{solution = solveDynamic[q, initial, horizon, 1, seal, 28, 15, 4]},
    Function[{time}, stateAt[solution, time]]
  ];

compareStates[reference_, candidate_, scale_] :=
  Max[Abs[Flatten[(# / scale) & /@ (reference - candidate)]]];

stepRun[q_, horizon_, initial_] := Module[{times, fineTimes, duration, run, ref, points, finePoints},
  times = Range[0, horizon, 1/4];
  {duration, run} = AbsoluteTiming[solveDynamic[q, initial, horizon, 1, seal, 28, 15, 4]];
  ref = solveDynamic[q, initial, horizon, 1, seal, 36, 20, 2];
  points = stateAt[run, #] & /@ times;
  finePoints = stateAt[ref, #] & /@ times;
  fineTimes = Range[0, horizon, 1/8];
  <|"q" -> q, "J" -> 4 q, "tEnd" -> horizon, "initial" -> points[[1]],
    "end" -> Last[points], "minimumA" -> Min[points[[All, 1]]],
    "refinedMinimumA" -> Min[(stateAt[ref, #][[1]] &) /@ fineTimes],
    "refinementMaxAbsoluteScaledDifference" -> compareStates[points, finePoints, {200, 200, 200}],
    "runtimeSeconds" -> duration, "minimumWaterM3" -> Min[points[[All, 3]]]|>
];

noFeedbackCheck[horizon_, q_: 1500] := Module[{initial, times, sol, reference, matched, water},
  water = (q + backgroundWater)/waterLoss;
  initial = {adultScale (recruitment/(adultLoss + waterDeath backgroundWater/waterLoss) - 1), 0, water};
  initial[[2]] = troutScale initial[[1]]/(adultScale + initial[[1]]);
  times = Range[0, horizon, 1/4];
  sol = solveDynamic[q, initial, horizon, 1, 0, 28, 15, 4];
  reference = solveQS[q, initial, horizon, 0, 28, 15, 4];
  matched = stateAt[sol, #] & /@ times;
  <|"q" -> q, "initial" -> initial, "end" -> Last[matched], "minimumA" -> Min[matched[[All, 1]]],
    "maxWaterDeparture" -> Max[Abs[matched[[All, 3]] - water]],
    "maxScaledDifferenceVersusM1" -> compareStates[matched,
      (qsStateAt[reference, #, q, 0] &) /@ times, {200, 200, 200}]|>
];

waterTimeCheck[q_, horizon_, initial_] := Module[{epsilons, times, qs, reference, late},
  epsilons = {1, 1/10, 1/100};
  times = Range[0, horizon, 1/20];
  late = First[FirstPosition[times, 1]];
  qs = solveQS[q, initial, horizon, seal, 28, 15, 4];
  reference = (qsStateAt[qs, #, q, seal] &) /@ times;
  <|"q" -> q, "QS_minimumA" -> Min[reference[[All, 1]]],
    "runs" -> Table[Module[{sol, path, rel},
      sol = solveDynamic[q, initial, horizon, eps, seal, 28, 15, 4];
      path = stateAt[sol, #] & /@ times;
      rel = Abs[(path - reference)/reference];
      <|"epsilon" -> eps, "initialWaterRelativeDifferencePct" -> 100 rel[[1, 3]],
        "adultMaxRelativeDifferencePct" -> 100 Max[rel[[All, 1]]],
        "waterMaxRelativeDifferencePctYear1Onward" -> 100 Max[rel[[late ;;, 3]]],
        "minimumA" -> Min[path[[All, 1]]]|>
    ], {eps, epsilons}]|>
];

staircase[initial_, dwell_, precision_, goal_, step_] :=
  Module[{up = Range[1300, 3100, 200], down = Range[2900, 1300, -200],
    current = initial, duration, rows},
    {duration, rows} = AbsoluteTiming[Table[Module[{solution, sampled, first},
      first = current;
      solution = solveDynamic[q, current, dwell, 1, seal, precision, goal, step];
      current = stateAt[solution, dwell];
      sampled = (stateAt[solution, #] &) /@ Range[0, dwell, 1/4];
      <|"q" -> q, "initial" -> first, "end" -> current, "minimumA" -> Min[sampled[[All, 1]]]|>
    ], {q, Join[up, down]}]];
    <|"dwellYears" -> dwell, "runtimeSeconds" -> duration,
      "up" -> Take[rows, Length[up]], "down" -> Drop[rows, Length[up]],
      "minimumA" -> Min[Lookup[rows, "minimumA"]],
      "upAt2500" -> SelectFirst[Take[rows, Length[up]], #["q"] == 2500 &]["end"][[1]],
      "downAt2500" -> SelectFirst[Drop[rows, Length[up]], #["q"] == 2500 &]["end"][[1]]|>
  ];

staircaseRefinement[base_, strict_] := Module[{baseStates, strictStates},
  baseStates = Lookup[Join[base["up"], base["down"]], "end"];
  strictStates = Lookup[Join[strict["up"], strict["down"]], "end"];
  <|"maxLogPopulationDifference" -> Max[Abs[Flatten[
      Log[baseStates[[All, 1 ;; 2]]] - Log[strictStates[[All, 1 ;; 2]]]
    ]]], "maxAbsoluteScaledStateDifference" -> compareStates[baseStates, strictStates, {200, 200, 200}],
    "fineMinimumA" -> strict["minimumA"], "fineRuntimeSeconds" -> strict["runtimeSeconds"]|>
];

basinCheck[q_, horizon_] := Module[{high, multipliers, rows, time, examples},
  high = First[MaximalBy[positiveEquilibria[q], First]];
  multipliers = {1/20, 1/10, 3/20, 1/5, 1/4, 3/10, 1/2, 7/10, 1};
  time = Range[0, horizon, 2];
  rows = Table[Module[{initial, sol, atH, atLate, tailChange, result, path},
    initial = high {factor, factor, 1};
    sol = solveDynamic[q, initial, horizon, 1, seal, 28, 15, 4];
    atH = stateAt[sol, 200];
    atLate = stateAt[sol, horizon];
    tailChange = Abs[atLate[[1]] - stateAt[sol, horizon - 500][[1]]];
    result = Which[atLate[[1]] < 1/100 && tailChange < 1/100, "near extinction",
      Abs[atLate[[1]] - high[[1]]] < 1 && tailChange < 1, "near positive", True, "unresolved"];
    path = If[MemberQ[{1/20, 7/10}, factor], ({#, stateAt[sol, #][[1]]} &) /@ time, {}];
    <|"multiplier" -> factor, "initial" -> initial, "atH" -> atH, "late" -> atLate,
      "adultChangeLast500y" -> tailChange, "outcome" -> result, "example" -> path|>
  ], {factor, multipliers}];
  examples = Select[rows, #["example"] =!= {} &];
  <|"q" -> q, "horizon" -> horizon, "fixedInitialE" -> Last[high],
    "highEquilibrium" -> high, "trials" -> (KeyDrop[#, "example"] & /@ rows),
    "exampleTrajectories" -> examples|>
];

(* Integrate in physical variables so the grid can include zero populations. *)
basinEndpointSolver[q_, initialWater_, horizon_, goal_, step_] :=
  Module[{a, tr, e, time, a0, tr0},
    ParametricNDSolveValue[
      Join[Thread[{a'[time], tr'[time], e'[time]} == rhs[q, {a[time], tr[time], e[time]}]],
        {a[0] == a0, tr[0] == tr0, e[0] == initialWater}],
      {{a[horizon - 500], tr[horizon - 500], e[horizon - 500]},
        {a[horizon], tr[horizon], e[horizon]}},
      {time, 0, horizon}, {a0, tr0}, Method -> "BDF",
      AccuracyGoal -> goal, PrecisionGoal -> goal, MaxStepSize -> step, MaxSteps -> Infinity]
  ];

basinOutcome[samples_, extinction_, high_] := Module[{within},
  (* Each state must be within 0.02 of the same equilibrium at both times. *)
  within[target_] := Max[Abs[Flatten[(# - target) & /@ samples]]] <= 1/50;
  Which[within[extinction], "extinction", within[high], "high", True, "unresolved"]
];

returnHold[staircaseRuns_, q_, horizon_] := Module[{extinction, high, cases},
  extinction = {0, 0, (q + backgroundWater)/waterLoss};
  high = First[MaximalBy[positiveEquilibria[q], First]];
  cases = Flatten[Table[Module[{start, solution, samples},
    start = SelectFirst[ramp[direction], #["q"] == q &]["end"];
    solution = solveDynamic[q, start, horizon, 1, seal, 28, 15, 4];
    samples = (stateAt[solution, #] &) /@ {horizon - 500, horizon};
    <|"dwellYears" -> ramp["dwellYears"], "direction" -> direction, "initial" -> start,
      "end" -> Last[samples], "outcome" -> basinOutcome[samples, extinction, high]|>
  ], {ramp, staircaseRuns}, {direction, {"up", "down"}}], 1];
  <|"q" -> q, "additionalYears" -> horizon, "cases" -> cases|>
];

designFloorTimes[initial_] := Module[{horizon = 4000, cases},
  cases = Table[Module[{solution, endTime, endA},
    solution = solveDynamic[q, initial, horizon, 1, seal, 28, 15, 4, designFloor];
    endTime = solution[[1]]["Domain"][[1, -1]];
    endA = stateAt[solution, endTime][[1]];
    <|"q" -> q, "yearsToFloor" -> If[Abs[endA - designFloor] < 10^-8, endTime, Null],
      "endA" -> endA|>
  ], {q, {3000, 3100, 3300}}];
  <|"floorA" -> designFloor, "initial" -> initial, "horizonYears" -> horizon, "cases" -> cases|>
];

writeBasinCSV[path_, rows_] := Module[{stream, field},
  stream = OpenWrite[path, CharacterEncoding -> "UTF-8"];
  If[stream === $Failed, Return[$Failed]];
  field[value_String] := value;
  field[value_?NumericQ] := StringReplace[ToString[value, InputForm], "*^" -> "e"];
  WriteString[stream, "initial_A,initial_T,outcome,final_A,final_T,final_E\n",
    StringRiffle[(StringRiffle[field /@ #, ","] &) /@ rows, "\n"], "\n"];
  Close[stream]
];

basinGrid[q_, folder_, intervals_: 50] := Module[
  {high, extinction, horizon = 8000, size = intervals + 1, adults, trout,
    solver, strict, samples, labels, edges, refinements, line, rows, path, valid},
  high = N[First[MaximalBy[positiveEquilibria[q], First]]];
  extinction = N[{0, 0, (q + backgroundWater)/waterLoss}];
  adults = Subdivide[0., high[[1]], intervals];
  trout = Subdivide[0., high[[2]], intervals];
  solver = basinEndpointSolver[q, high[[3]], horizon, 9, 100];
  strict = basinEndpointSolver[q, high[[3]], horizon, 11, 25];
  samples = Table[solver[a0, tr0], {a0, adults}, {tr0, trout}];
  valid[values_] := MatrixQ[values, NumericQ] && Dimensions[values] == {2, 3};
  If[!AllTrue[Flatten[samples, 1], valid], Return[$Failed]];
  labels = Map[basinOutcome[#, extinction, high] &, samples, {2}];
  edges = DeleteDuplicates @ Flatten[Table[Join[
    If[i < size && labels[[i, j]] != labels[[i + 1, j]], {{i, j}, {i + 1, j}}, {}],
    If[j < size && labels[[i, j]] != labels[[i, j + 1]], {{i, j}, {i, j + 1}}, {}]],
    {i, size}, {j, size}], 2];
  refinements = (strict[adults[[#[[1]]]], trout[[#[[2]]]]] &) /@ edges;
  line = strict @@ (0.15 high[[1 ;; 2]]);
  If[!AllTrue[Append[refinements, line], valid], Return[$Failed]];
  rows = Flatten[Table[{adults[[i]], trout[[j]], labels[[i, j]],
    Sequence @@ Last[samples[[i, j]]]}, {i, size}, {j, size}], 1];
  path = FileNameJoin[{folder, "data", "m2_basin.csv"}];
  If[!StringQ[writeBasinCSV[path, rows]], Return[$Failed]];
  <|"q" -> q, "fixedInitialE" -> high[[3]], "highEquilibrium" -> high,
    "gridSize" -> {size, size}, "horizonYears" -> horizon,
    "classificationYears" -> {horizon - 500, horizon}, "coordinateTolerance" -> 1/50,
    "method" -> "ParametricNDSolveValue BDF", "solverGoals" -> {9, 11}, "maxStepsYears" -> {100, 25},
    "counts" -> AssociationMap[Count[Flatten[labels], #] &, {"extinction", "high", "unresolved"}],
    "refinementSites" -> Length[edges],
    "changedUnderRefinement" -> Count[MapThread[Unequal, {
      Extract[labels, edges], (basinOutcome[#, extinction, high] &) /@ refinements}], True],
    "extended15Percent" -> <|"finalState" -> Last[line], "outcome" -> basinOutcome[line, extinction, high]|>|>
];

branches[] := Module[{lowerS, highS, lowS},
  lowerS = (1 + First[First[MaximalBy[positiveEquilibria[0], First]]]/adultScale)^-1;
  highS = Subdivide[lowerS, sFold, 240];
  lowS = Subdivide[sFold, 1, 175];
  <|"stablePositive" -> ({qOfS[#], positiveState[#][[1]]} & /@ highS),
    "unstablePositive" -> ({qOfS[#], positiveState[#][[1]]} & /@ lowS),
    "stableExtinction" -> {{qCritical, 0}, {3300, 0}},
    "unstableExtinction" -> {{0, 0}, {qCritical, 0}}|>
];

sealingSensitivity[q_] := Module[{feedback, threshold, weaker = 2/25, lowerFold},
  threshold = feedback /. FindRoot[qOfS[foldS[feedback], feedback] == q,
    {feedback, kCritical, seal}, Method -> "Brent", WorkingPrecision -> 32];
  lowerFold = qOfS[foldS[weaker], weaker];
  <|"q" -> q, "foldThreshold" -> kCritical, "highBranchThresholdAtQ" -> threshold,
    "baselineSeal" -> seal, "baselineFoldQ" -> qFold,
    "weakerSeal" -> weaker, "weakerFoldQ" -> lowerFold, "weakerMarginAtQ" -> lowerFold - q|>
];

jsonReady[value_Association] := Map[jsonReady, value];
jsonReady[value_List] := jsonReady /@ value;
jsonReady[value : (_Integer | _String | True | False | Null)] := value;
jsonReady[value_?NumericQ] := SetPrecision[N[value], MachinePrecision];

RunM2[folder_] := Module[{initial, data, staircaseRuns, grid, matched, sealed},
  initial = First[MaximalBy[positiveEquilibria[0], First]];
  grid = basinGrid[2500, folder];
  If[!AssociationQ[grid], Return[$Failed]];
  staircaseRuns = Table[Module[{base, strict},
    base = staircase[initial, dwell, 28, 15, 4];
    strict = staircase[initial, dwell, 36, 20, 2];
    Append[base, "refinement" -> staircaseRefinement[base, strict]]
  ], {dwell, {100, 800}}];
  matched = noFeedbackCheck[200, 2500];
  sealed = stepRun[matched["q"], 200, matched["initial"]];
  matched = Join[matched, <|"sealingOnEnd" -> sealed["end"], "sealingOnMinimumA" -> sealed["minimumA"]|>];
  data = <|"model" -> "M2 dynamic water", "kernel" -> $Version,
    "assumptions" -> <|"effectiveIrrigationFactor" -> 4, "irrigationThreshold" -> 4800,
      "adultThreshold" -> designFloor, "functionalExtinctionFloor" -> functionalExtinctionFloor,
      "evaluationYears" -> 200, "branchFeedback" -> seal|>,
    "settings" -> <|"workingPrecision" -> 28, "accuracyGoal" -> 15, "precisionGoal" -> 15,
      "maxStepYears" -> 4, "strictWorkingPrecision" -> 36, "strictGoals" -> 20,
      "strictMaxStepYears" -> 2, "minimumSamplingYears" -> 1/4,
      "method" -> "NDSolve BDF", "staircaseReintroduction" -> False,
      "waterTimeSamplingYears" -> 1/20|>,
    "criticalFlow" -> qCritical, "foldFlow" -> qFold, "foldAdults" -> First[positiveState[sFold]],
    "criticalSeal" -> kCritical, "initialQ0" -> initial,
    "equilibria" -> Table[<|"q" -> q, "branches" -> M2Equilibria[q]|>,
      {q, {0, 1200, 1500, 2500, 2800, 3000}}], "branchCurves" -> branches[],
    "constantSteps" -> (stepRun[#, 200, initial] & /@ {0, 1200, 1500, 2500, 3000}),
    "noFeedbackCheck" -> noFeedbackCheck[200], "matchedSealingCheck" -> matched,
    "fastWater" -> waterTimeCheck[2500, 200, initial],
    "basin" -> basinCheck[2500, 4000], "basinGrid" -> grid, "staircases" -> staircaseRuns,
    "returnHold" -> returnHold[staircaseRuns, 2500, 4000],
    "sealingSensitivity" -> sealingSensitivity[2500], "designFloorTimes" -> designFloorTimes[initial]|>;
  data = jsonReady[data];
  If[!StringQ[Export[FileNameJoin[{folder, "data", "m2_results.json"}], data, "RawJSON"]],
    Return[$Failed]
  ];
  data
];

M2Plots[data_Association] := Module[{curves, examples, staircasePlots, navy, teal, gold, grey},
  {navy, teal, gold, grey} = RGBColor @@@ {{.12, .19, .28}, {.01, .49, .49}, {.75, .48, .09}, {.47, .52, .58}};
  curves = data["branchCurves"];
  examples = Lookup[data["basin"]["exampleTrajectories"], "example"];
  staircasePlots = Table[With[{extract = Function[{row}, {row["q"], row["end"][[1]]}]},
    ListLogPlot[{extract /@ staircaseData["up"],
      Prepend[extract /@ staircaseData["down"], extract[Last[staircaseData["up"]]]],
      {{1300, designFloor}, {3100, designFloor}},
      {{1300, functionalExtinctionFloor}, {3100, functionalExtinctionFloor}}},
      Joined -> True, Frame -> True,
      FrameLabel -> {"Ecological inflow q (m^3/year)", "Dwell-end A (individuals)"},
      PlotStyle -> {Directive[teal, Thick], Directive[gold, Thick, Dashed],
        Directive[grey, Dotted], Directive[navy, Dashed]},
      PlotLabel -> Row[{staircaseData["dwellYears"], "-year dwells (teal up, gold down)"}],
      ImageSize -> 380]
  ], {staircaseData, data["staircases"]}];
  Grid[{
    {ListLinePlot[Lookup[curves, {"stablePositive", "unstablePositive", "stableExtinction", "unstableExtinction"}],
      Frame -> True, FrameLabel -> {"Ecological inflow q (m^3/year)", "Equilibrium A (individuals)"},
      PlotStyle -> {Directive[teal, Thick], Directive[gold, Dashed], Directive[navy, Thick], Directive[grey, Dashed]},
      PlotRange -> {{0, 3300}, {-12, 430}}, PlotLabel -> "Equilibrium branches (solid stable)",
      ImageSize -> 380],
    ListLinePlot[examples, Frame -> True, FrameLabel -> {"Years", "A (individuals)"},
      PlotStyle -> {Directive[gold, Thick], Directive[teal, Thick]}, PlotRange -> All,
      PlotLabel -> "q = 2500 (5% gold, 70% teal)", ImageSize -> 380]},
    staircasePlots
  }]
];

End[];
EndPackage[];
