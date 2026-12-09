(* Run the same compute cells as the notebook from a fresh kernel. *)
submission = DirectoryName[DirectoryName[ExpandFileName[$InputFileName]]];
SetDirectory[submission];
notebook = Get[FileNameJoin[{submission, "Dune_Modelling.nb"}]];
computeBoxes = Cases[
  notebook,
  Cell[BoxData[boxes_], "Input", ___, CellTags -> "Compute", ___] :> boxes,
  Infinity
];
If[Length[computeBoxes] != 5,
  Print["Expected five compute cells, found ", Length[computeBoxes], "."];
  Exit[1]
];
Do[
  Print["Computing cell ", index, " of ", Length[computeBoxes], "."];
  CheckAbort[
    Print[ReleaseHold[MakeExpression[computeBoxes[[index]], StandardForm]]],
    Print["Calculation aborted in cell ", index, "."];
    Exit[1]
  ],
  {index, Length[computeBoxes]}
];
