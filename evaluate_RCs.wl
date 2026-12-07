(* ::Package:: *)

(* Evaluate the renormalization constants at the benchmark point and compare them with the stored values of
   rcs/reference.wl. Every number is the RC itself, with couplings and loop factors (README.md).
   Run with  WolframKernel -script evaluate_RCs.wl  or open this file in Mathematica and choose
   Evaluation > Evaluate Notebook. *)

(* ::Section:: *)
(*Load*)

(* The directory containing this file, when run as a script or in the front end. *)
rcDirectory = If[FileExistsQ[FileNameJoin[{DirectoryName[$InputFileName], "kernel", "RCFunctions.wl"}]],
  DirectoryName[$InputFileName], NotebookDirectory[]];
load[path__] := Get[FileNameJoin[{rcDirectory, path}]];

load["kernel", "RCFunctions.wl"];
rcExpressions             = load["rcs", "analytic.wl"];
rcReference               = load["rcs", "reference.wl"];
masterIntegralDefinitions = load["master-integrals", "definitions.wl"];
masterIntegralValues      = load["master-integrals", "values.wl"];
benchmarkPoint            = load["inputs", "point.wl"];

(* ::Section:: *)
(*Evaluate at the benchmark point*)

rcValues = EvaluateRCs[rcExpressions, <|"Point" -> benchmarkPoint, "Integrals" -> masterIntegralValues|>];

(* ::Section:: *)
(*Compare with the stored values*)

(* rcReference holds the values of rcValues at the benchmark point, stored to at most 20 significant digits.
   rcComparison holds {order, RC, sector, d} for every entry: d is the largest difference of the Laurent
   coefficients eps^-2 ... eps^2, relative to the largest coefficient of rcReference (absolute for a zero
   entry), or the Missing[...] of an entry that could not be evaluated. *)
deviation[v_, r_] := If[MissingQ[v], v, Module[{c = Table[{Coefficient[v, eps, n], Coefficient[r, eps, n]}, {n, -2, 2}] /.
     {CF -> 1, GS -> 1, Nc -> 1}, s},
  s = Max[Abs[c[[All, 2]]]]; Max[Abs[c[[All, 1]] - c[[All, 2]]]]/If[s == 0, 1, s]]];
rcComparison = Join[
  Flatten[KeyValueMap[Function[{k, a}, KeyValueMap[{"one-loop", k, #1, deviation[#2, rcReference["OneLoop"][k][#1]]} &, a]],
    rcValues["OneLoop"]], 1],
  Flatten[KeyValueMap[Function[{k, a}, KeyValueMap[{"two-loop", k, #1, deviation[#2, rcReference["TwoLoop"][k][#1]]} &, a]],
    rcValues["TwoLoop"]], 1],
  KeyValueMap[{"mixed", #1, "", deviation[#2, rcReference["MixedEWQCD"][#1]]} &, rcValues["MixedEWQCD"]],
  KeyValueMap[{"subloop", ToString[#1, InputForm], "", deviation[#2, rcReference["SubloopExpressions"][#1]]} &,
    rcValues["SubloopExpressions"]]];

sci[x_] := ToString[NumberForm[N[x], {2, 1}, ExponentFunction -> (# &), NumberFormat -> (Row[{#1, "e", #3}] &)]];
Do[d = Cases[rcComparison, {order, _, _, x_?NumberQ} :> x];
  Print[order <> ": " <> ToString[Length[d]] <> " entries, largest relative difference " <> sci[Max[d]] <>
    ", not evaluated: " <> ToString[Count[rcComparison, {order, _, _, _Missing}]]],
  {order, {"one-loop", "two-loop", "mixed", "subloop"}}];

(* ::Section:: *)
(*Example: the two-loop charge counterterm*)

(* The same keys address the formula, its value and the reference value. The sum of the sectors is
   Total[Values[rcValues["TwoLoop"]["dZe2"]]]. Mixed results keep CF GS^2 Nc (dMt2: CF GS^2); mixedQCDRules gives
   alphas. *)
Print["dZe2 2f formula:   " <> RCExpressionText[rcExpressions["TwoLoop"]["dZe2"]["2f"]]];
Print["dZe2 2f value:     " <> RCExpressionText[rcValues["TwoLoop"]["dZe2"]["2f"]]];
Print["dZe2 2f reference: " <> RCExpressionText[rcReference["TwoLoop"]["dZe2"]["2f"]]];
mixedQCDRules = {CF -> 4/3, Nc -> 3, GS^2 -> 4 Pi alphas};
Print["dZe2 O(alpha alphas): " <> RCExpressionText[Collect[rcValues["MixedEWQCD"]["dZe2"] /. mixedQCDRules, alphas, Expand]]];

(* ::Section:: *)
(*Other parameter points*)

(* Give the point in exact numbers, compute the integrals listed by RequiredIntegrals there, for example
   with TVID, in the format of master-integrals/values.wl, and evaluate:
     newPoint = <|"MW" -> 80334/1000, "MZ" -> 91154/1000, "MH" -> 12513/100, "MT" -> 1726/10, "MB" -> 0,
                  "alpha0" -> 1000000000/137035999177, "DeltaAlpha" -> 590779/10000000, "Mu" -> 1|>;
     RequiredIntegrals[rcExpressions, newPoint]
     EvaluateRCs[rcExpressions, <|"Point" -> newPoint, "Integrals" -> newIntegralValues|>]
   At the benchmark point: *)
Print["integrals needed: " <> ToString[Length[RequiredIntegrals[rcExpressions, benchmarkPoint]]]];
