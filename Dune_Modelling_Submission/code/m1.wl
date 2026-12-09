(* M1: fixed water, with year, individual, and cubic-metre units. *)

ClearAll[
  M1Parameters, M1Rates, M1RHS, M1PositiveBranch, M1Equilibrium, M1Jacobian,
  M1Solve, M1PhasePlot, M1Interactive, M1BranchPlot, M1Ensemble,
  M1Run, m1Colour, m1Frame, m1Summary, m1CsvField, m1WriteCsv
];

M1Parameters[] := <|
  "b" -> 20, "kP" -> 1/100, "muP" -> 99/100, "kT" -> 1/20,
  "muT" -> 3/20, "muI" -> 1/25, "tau" -> 6, "muA" -> 1/100,
  "c" -> 1/200, "lambda" -> 5, "alpha" -> 1/20000, "r0" -> 1000
|>;

M1Rates[q_, p_Association] := Module[{dP, dT, beta, gamma, aScale, water},
  dP = p["kP"] + p["muP"];
  dT = p["kT"] + p["muT"];
  beta = p["kP"] p["b"]/dP;
  gamma = Exp[-p["muI"] p["tau"]] p["kT"];
  aScale = dP/p["c"];
  water = (q + p["r0"])/p["lambda"];
  <|"beta" -> beta, "gamma" -> gamma, "AScale" -> aScale,
    "TScale" -> beta aScale/dT, "dT" -> dT, "E" -> water,
    "death" -> p["muA"] + p["alpha"] water|>
];

M1RHS[{a_, trout_}, rates_Association] := {
  rates["gamma"] trout - rates["death"] a,
  rates["beta"] a/(1 + a/rates["AScale"]) - rates["dT"] trout
};

(* The algebraic branch extends to negative populations beyond the bifurcation. *)
M1PositiveBranch[q_, p_: Automatic] := Module[{r, reproduction, adult},
  r = M1Rates[q, If[p === Automatic, M1Parameters[], p]];
  reproduction = r["beta"] r["gamma"]/(r["dT"] r["death"]);
  adult = r["AScale"] (reproduction - 1);
  {adult, r["TScale"] adult/(r["AScale"] + adult)}
];

M1Equilibrium[q_, p_: Automatic] := Module[{branch = M1PositiveBranch[q, p]},
  If[First[branch] > 0, branch, {0, 0}]
];

M1Jacobian[adult_, rates_Association] := {
  {-rates["death"], rates["gamma"]},
  {rates["beta"]/(1 + adult/rates["AScale"])^2, -rates["dT"]}
};

M1Solve[q_?NumericQ, initial : {_?NumericQ, _?NumericQ},
    horizon_: 200, accuracy_Integer : 8, p_: Automatic] :=
 Module[{r, a, trout, t},
  r = N[M1Rates[q, If[p === Automatic, M1Parameters[], p]]];
  NDSolveValue[
    Join[Thread[{a'[t], trout'[t]} == M1RHS[{a[t], trout[t]}, r]],
      Thread[{a[0], trout[0]} == N[initial]]],
    {a, trout}, {t, 0, horizon},
    Method -> "StiffnessSwitching", AccuracyGoal -> accuracy,
    PrecisionGoal -> accuracy, MaxStepSize -> If[accuracy >= 11, 1/2, 2]
  ]
];

(* Shared report colours, with a contrasting, dashed population floor. *)
m1Colour = <|"navy" -> RGBColor[.10, .19, .30],
  "teal" -> RGBColor[.01, .46, .45], "gold" -> RGBColor[.69, .43, .09],
  "red" -> RGBColor[.68, .23, .26], "muted" -> RGBColor[.38, .44, .52],
  "grid" -> RGBColor[.89, .91, .93]|>;
m1Frame = {Frame -> True, Axes -> False, FrameStyle -> m1Colour["navy"],
  BaseStyle -> {FontFamily -> "Helvetica", FontSize -> 13,
    FontColor -> m1Colour["navy"]}, Background -> White};

M1PhasePlot[q_?NumericQ, initial_: Automatic] := Module[
  {r, a, trout, flow, nullclines, trajectory, points, start, solution, equilibrium},
  r = N[M1Rates[q, M1Parameters[]]];
  start = N[If[initial === Automatic, M1Equilibrium[0], initial]];
  solution = M1Solve[q, start];
  equilibrium = N[M1Equilibrium[q]];
  flow = With[{direction = M1RHS[{a, trout}, r]},
    StreamPlot[Evaluate[direction], {a, 0, 225}, {trout, 0, 125},
      StreamStyle -> Directive[m1Colour["grid"], Thin], StreamPoints -> Coarse,
      StreamScale -> Small, PerformanceGoal -> "Speed"]
  ];
  nullclines = Plot[
    Evaluate[{r["death"] a/r["gamma"],
      r["beta"] a/(r["dT"] (1 + a/r["AScale"]))}], {a, 0, 225},
    PlotStyle -> {Directive[m1Colour["gold"], Dashed, Thick],
      Directive[m1Colour["muted"], Dashed, Thick]}
  ];
  trajectory = ParametricPlot[
    Evaluate[{solution[[1]][t], solution[[2]][t]}], {t, 0, 200},
    PlotStyle -> Directive[m1Colour["teal"], Thick]
  ];
  points = Graphics[{
    {m1Colour["navy"], PointSize[.017], Point[equilibrium]},
    {m1Colour["teal"], PointSize[.014], Point[start]},
    If[First[equilibrium] > 0,
      {m1Colour["red"], AbsoluteThickness[1.5],
        Line[{{0, 5}, {5, 0}}], Line[{{0, 0}, {5, 5}}]}, Nothing]
  }];
  Show[flow, nullclines, trajectory, points, Evaluate[Sequence @@ m1Frame],
    PlotRange -> {{-4, 225}, {-3, 125}},
    FrameLabel -> {"Sandworms A (individuals)", "Sandtrout T (individuals)"},
    PlotLabel -> Row[{"q = ", NumberForm[N[q], {5, 0}], " m³/year"}],
    ImageSize -> 390]
];

M1Interactive[] := Manipulate[
  M1PhasePlot[flow, {adultStart, troutStart}],
  {{flow, 1200, "Ecological inflow (m³/year)"}, 0, 3000, 25},
  {{adultStart, N[First[M1Equilibrium[0]]], "Initial sandworms"}, 0, 220, 1},
  {{troutStart, N[Last[M1Equilibrium[0]]], "Initial sandtrout"}, 0, 125, 1},
  TrackedSymbols :> {flow, adultStart, troutStart},
  ContinuousAction -> False, SaveDefinitions -> True
];

M1BranchPlot[] := Module[{r, p, threshold, q, branch},
  p = M1Parameters[];
  r = N[M1Rates[0, p]];
  threshold = N[(p["lambda"]/p["alpha"]) (
    r["beta"] r["gamma"]/r["dT"] - p["muA"]) - p["r0"]];
  branch = r["AScale"] (r["beta"] r["gamma"]/
    (r["dT"] (p["muA"] + p["alpha"] (q + p["r0"])/p["lambda"])) - 1);
  Show[
    Plot[Evaluate[branch], {q, 0, threshold},
      PlotStyle -> Directive[m1Colour["teal"], Thick]],
    Plot[0, {q, 0, threshold},
      PlotStyle -> Directive[m1Colour["red"], Dashed, Thick]],
    Plot[0, {q, threshold, 3000},
      PlotStyle -> Directive[m1Colour["navy"], Thick]],
    Graphics[{m1Colour["navy"], PointSize[.018], Point[{threshold, 0}],
      Text[Style["q_c = 1933.14", 11], {threshold + 270, 22}]}],
    Evaluate[Sequence @@ m1Frame], PlotRange -> {{0, 3000}, {-6, 205}},
    FrameLabel -> {"Ecological inflow q (m³/year)", "Equilibrium A (individuals)"},
    PlotLabel -> "Transcritical bifurcation", ImageSize -> 390
  ]
];

M1Ensemble[flows_List, count_Integer, seed_Integer, horizon_: 200] := Module[
  {keys, p, parameterFactors, initialFactors, baseline, times, result, perturbed,
    initial, solution, sampled, factors},
  p = M1Parameters[];
  keys = {"b", "kP", "kT", "muI", "muA", "alpha"};
  baseline = N[M1Equilibrium[0, p]];
  times = Range[0., N[horizon], .5];
  {parameterFactors, initialFactors} = BlockRandom[
    SeedRandom[seed, Method -> "MersenneTwister"];
    {RandomReal[{.9, 1.1}, {count, Length[keys]}],
      RandomReal[{.5, 1.5}, {count, 2}]}
  ];
  result = Reap[
    Do[
      factors = If[kind == "parameters", parameterFactors[[i]], initialFactors[[i]]];
      perturbed = If[kind == "parameters",
        Join[p, AssociationThread[keys, Lookup[p, keys] factors]], p];
      initial = If[kind == "parameters",
        N[M1Equilibrium[0, perturbed]], baseline factors];
      solution = M1Solve[q, initial, horizon, 8, perturbed];
      sampled = solution[[1]] /@ times;
      Sow[<|"group" -> kind, "q" -> q, "draw" -> i,
        "A0" -> First[initial], "T0" -> Last[initial],
        "minimum_A" -> Min[sampled], "A_H" -> Last[sampled],
        "factors" -> factors|>],
      {kind, {"parameters", "initial populations"}}, {q, flows}, {i, count}
    ]
  ][[2, 1]];
  result
];

m1Summary[rows_List, floor_] := Map[
  Function[group, With[{minimum = Lookup[group, "minimum_A"]},
    <|"q" -> group[[1, Key["q"]]], "group" -> group[[1, Key["group"]]],
      "samples" -> Length[group], "meeting_A_floor" -> Count[minimum, value_ /; value >= floor],
      "minimum_A_quantiles_5_50_95" -> Quantile[minimum, {.05, .5, .95}],
      "minimum_A_range" -> MinMax[minimum]|>
  ]],
  GatherBy[rows, {#["group"], #["q"]} &]
];

(* Plain CSV keeps batch exports independent of the Wolfram front end. *)
m1CsvField[value_String] := "\"" <> StringReplace[value, "\"" -> "\"\""] <> "\"";
m1CsvField[value_?NumericQ] := StringReplace[ToString[value, InputForm], "*^" -> "e"];
m1WriteCsv[path_String, rows_List] := Module[{stream},
  stream = OpenWrite[path, CharacterEncoding -> "UTF-8"];
  If[stream === $Failed, Return[$Failed]];
  WriteString[stream, StringRiffle[(StringRiffle[m1CsvField /@ #, ","] &) /@ rows, "\n"], "\n"];
  Close[stream]
];

(* Reproduce the report outputs from any directory containing code, data and figures. *)
M1Run[root_String] := Module[
  {p, start, flows, horizon = 200, extension = 1200, floor = 40, tGrid,
    timings, solves, strict, long, cases, r, eq, baseGrid, strictGrid,
    residual, period, qCritical, qUpperEq, qUpperFinite, bisect,
    traces, records, ensemble, n = 128, seed = 71019, ensembleFlows,
    ensembleHeader, paths, ensembleTiming, summary},
  p = M1Parameters[];
  start = N[M1Equilibrium[0, p]];
  flows = {0, 1200, 1500, 2500};
  tGrid = Range[0., horizon, .5];
  timings = (AbsoluteTiming[M1Solve[#, start, horizon, 8, p]] &) /@ flows;
  solves = timings[[All, 2]];
  strict = (M1Solve[#, start, horizon, 11, p] &) /@ flows;
  long = (M1Solve[#, start, extension, 11, p] &) /@ flows;
  cases = Table[
    r = N[M1Rates[q, p]];
    eq = N[M1Equilibrium[q, p]];
    residual = M1RHS[eq, r];
    baseGrid = Table[{solves[[i, 1]][t], solves[[i, 2]][t]}, {t, tGrid}];
    strictGrid = Table[{strict[[i, 1]][t], strict[[i, 2]][t]}, {t, tGrid}];
    period = -1/Max[Eigenvalues[M1Jacobian[First[eq], r]]];
    <|"q" -> q, "J" -> 4 q, "water" -> r["E"],
      "attracting_equilibrium" -> eq, "equilibrium_residual" -> residual,
      "equilibrium_eigenvalues" -> Sort[Eigenvalues[M1Jacobian[First[eq], r]]],
      "slow_e_folding_years" -> period, "minimum_A_H" -> Min[baseGrid[[All, 1]]],
      "state_H" -> Last[baseGrid], "state_extended_H" -> {long[[i, 1]][extension], long[[i, 2]][extension]},
      "A_change_over_last_20_years" -> (solves[[i, 1]][horizon] - solves[[i, 1]][horizon - 20]),
      "max_sampled_abs_difference_stricter" -> Max[Abs[Flatten[baseGrid - strictGrid]]],
      "solve_seconds" -> timings[[i, 1]],
      "pass_joint_at_H" -> (4 q >= 4800 && Min[baseGrid[[All, 1]]] >= floor)|>,
    {i, Length[flows]}, {q, {flows[[i]]}}
  ];
  cases = Flatten[cases, 1];
  r = N[M1Rates[0, p]];
  qCritical = N[(p["lambda"]/p["alpha"]) (
    r["beta"] r["gamma"]/r["dT"] - p["muA"]) - p["r0"]];
  qUpperEq = N[(p["lambda"]/p["alpha"]) (
    r["beta"] r["gamma"]/(r["dT"] (1 + floor/r["AScale"])) - p["muA"]) - p["r0"]];
  (* After an upward step from q=0 equilibrium, A(t) is nonincreasing
     by order preservation, so its minimum on [0,H] is A(H). *)
  bisect = Nest[Function[pair, Module[{q = Mean[pair], sol},
      sol = M1Solve[q, start, horizon, 11, p];
      If[sol[[1]][horizon] >= floor, {q, Last[pair]}, {First[pair], q}]
    ]], {0., 5000.}, 29];
  qUpperFinite = Mean[bisect];
  traces = Table[
    Table[{flows[[i]], t, solves[[i, 1]][t], solves[[i, 2]][t]}, {t, tGrid}],
    {i, Length[flows]}
  ];
  records = Flatten[traces, 1];

  ensembleFlows = Rest[flows];
  {ensembleTiming, ensemble} = AbsoluteTiming[M1Ensemble[ensembleFlows, n, seed, horizon]];
  ensembleHeader = {"group", "q_m3_per_year", "draw", "initial_A", "initial_T",
    "minimum_A", "A_at_H", "sampled_multipliers_in_summary_order"};
  summary = <|"wolfram_version" -> $Version, "solver" -> "NDSolveValue StiffnessSwitching",
    "default_goal" -> 8, "strict_goal" -> 11, "default_max_step_years" -> 2,
    "strict_max_step_years" -> .5, "sample_spacing_years" -> .5,
    "H_years" -> horizon, "extension_years" -> extension, "A_min" -> floor,
    "return_fraction" -> .2, "J_min" -> 4800, "q_lower" -> 1200,
    "q_transcritical" -> qCritical, "q_upper_for_A_equilibrium" -> qUpperEq,
    "q_upper_for_A_200" -> qUpperFinite, "q_upper_bracket" -> bisect,
    "parameters" -> N[p], "derived_rates_at_q0" -> r,
    "baseline_initial" -> start, "cases" -> cases,
    "ensemble_seed" -> seed, "ensemble_rng" -> "MersenneTwister",
    "ensemble_total_seconds" -> ensembleTiming,
    "parameter_factor_order" -> {"b", "kP", "kT", "muI", "muA", "alpha"},
    "parameter_factor_range" -> {.9, 1.1}, "initial_factor_order" -> {"A0", "T0"},
    "initial_factor_range" -> {.5, 1.5}, "ensemble" -> m1Summary[ensemble, floor]|>;
  If[!DirectoryQ[FileNameJoin[{root, "data"}]],
    CreateDirectory[FileNameJoin[{root, "data"}], CreateIntermediateDirectories -> True]];
  paths = {
    Export[FileNameJoin[{root, "data", "m1_summary.json"}], summary, "RawJSON"],
    m1WriteCsv[FileNameJoin[{root, "data", "m1_trajectories.csv"}],
      Prepend[records, {"q_m3_per_year", "year", "A_individuals", "T_individuals"}]],
    m1WriteCsv[FileNameJoin[{root, "data", "m1_ensemble.csv"}],
      Prepend[(Append[Lookup[#, {"group", "q", "draw", "A0", "T0", "minimum_A", "A_H"}],
          StringRiffle[m1CsvField /@ #["factors"], " "]] &) /@ ensemble,
        ensembleHeader]]
  };
  <|"outputs" -> paths, "summary" -> summary|>
];
