(* EvaluateRCs[formulas, <|"Point" -> point, "Integrals" -> integrals|>] evaluates the formulas of
   rcs/analytic.wl at a point given in exact numbers (keys as in inputs/point.wl; Mu enters only through
   the integrals). Each integral is looked up in `integrals` by its exact arguments, and its value must be 0
   or a Laurent series SeriesData[eps, 0, ...]. A one-loop insertion SubstRec[RC, sector] takes the value of
   the one-loop formula. Re and Im act on each Laurent coefficient. One-loop RCs are expanded through eps^2,
   two-loop and mixed RCs through eps^0. An entry that cannot be evaluated or is not real is returned as
   Missing[reason, item]. The Re and Im of the integrals in the formulas correspond to the absorptive
   parts present for MB = 0 and MW < MZ < MH < 2 MW < MT, as for the SM masses; other points give a Failure.
   RequiredIntegrals[formulas, point] lists the integrals, with exact arguments, that a point needs. *)

RCPointRules[p_Association] := {MW -> p["MW"], MZ -> p["MZ"], MH -> p["MH"], MT -> p["MT"], MB -> p["MB"],
  CW -> p["MW"]/p["MZ"], SW -> Sqrt[1 - p["MW"]^2/p["MZ"]^2], EL -> Sqrt[4 Pi p["alpha0"]],
  deltaAlpha -> p["DeltaAlpha"]};

RequiredIntegrals[formulas_Association, p_Association] := Union[Cases[
  {Values /@ Values[formulas["OneLoop"]], Values /@ Values[formulas["TwoLoop"]],
   Values[formulas["MixedEWQCD"]], Values[formulas["SubloopExpressions"]]} /. B0Re -> B0 /. RCPointRules[p],
  (A0 | B0 | C0 | T3 | T3a | T3a1 | T4a | T4a1 | T5a)[___], Infinity]];

EvaluateRCs[formulas_Association, input_Association] := Module[
  {p = input["Point"], integrals = input["Integrals"], params, seriesQ, part, value, compute, normal,
   one, two, qcd, mixed, v},
  If[!TrueQ[p["MB"] == 0 && p["MW"] < p["MZ"] < p["MH"] < 2 p["MW"] < p["MT"]],
    Return[Failure["ThresholdStructure", <|"Required" -> "MB = 0 and MW < MZ < MH < 2 MW < MT"|>]]];
  params = RCPointRules[p];
  seriesQ[x_] := Head[x] === SeriesData && x[[1]] === eps && x[[2]] === 0 && VectorQ[x[[3]], NumericQ];
  part[f_, x_] := If[x === 0, 0, MapAt[f, x, {3, All}]];   (* Re or Im of each coefficient *)
  normal[x_] := If[MissingQ[x], x, Normal[x]];

  (* Value of an integral, or of a one-loop insertion: "dZfL1[3,3,3]" is the key of dZfL1[3, 3, 3]. *)
  value[s_SubstRec] := Lookup[Lookup[one, StringDelete[ToString[s[[1]], InputForm], " "], <||>],
    SymbolName[s[[2]]], Missing["Insertion", s]];
  value[c_] := Lookup[integrals, Key[c], Missing["Integral", c]];

  (* Laurent series of one formula through eps^order (with Re taken), or Missing[reason, item]. *)
  compute[expr_, order_] := If[MissingQ[expr], expr, Catch[Module[{x, rules},
    x = expr /. B0Re[a__] :> Re[B0[a]] /. params;
    rules = Flatten[Function[c, With[{y = value[c]},
        If[!(y === 0 || seriesQ[y]), Throw[If[MissingQ[y], y, Missing["NotASeries", c]], "rc"]];
        {Re[c] -> part[Re, y], Im[c] -> part[Im, y], c -> y}]] /@
      DeleteDuplicates[Cases[x, (A0 | B0 | C0 | T3 | T3a | T3a1 | T4a | T4a1 | T5a)[___] | _SubstRec, {0, Infinity}]]];
    x = x /. Dispatch[Append[rules, $D -> 4 - 2 (eps + O[eps]^7)]];
    x = (x /. {Re[s_SeriesData] :> part[Re, s], Im[s_SeriesData] :> part[Im, s]}) + O[eps]^(order + 1);
    Which[!seriesQ[x] || x[[5]] <= order, Missing["NotEvaluated", order],
      Max[0, Abs[Im[x[[3]]]]] > 10^-10 Max[0, Abs[x[[3]]]], Missing["NotReal", Normal[x]],
      True, part[Re, x]]], "rc"]];

  one = Map[compute[#, 2] &, formulas["OneLoop"], {2}];
  two = Map[compute[#, 0] &, formulas["TwoLoop"], {2}];

  (* The QCD top-mass insertion is proportional to CF GS^2, the mixed RCs to CF GS^2 Nc (dMt2: CF GS^2);
     they are evaluated at CF = GS = Nc = 1 and multiplied by these factors. *)
  qcd = Map[(v = compute[# /. {CF -> 1, GS -> 1}, 2]; If[MissingQ[v], v, CF GS^2 Normal[v]]) &,
    formulas["SubloopExpressions"]];
  mixed = <||>;
  Do[v = compute[formulas["MixedEWQCD"][k] /. Normal[formulas["SubloopExpressions"]] /. {CF -> 1, GS -> 1, Nc -> 1}, 0];
    mixed[k] = If[MissingQ[v], v, CF GS^2 If[k === "dMt2", 1, Nc] Normal[v]], {k, Keys[formulas["MixedEWQCD"]]}];

  <|"OneLoop" -> Map[normal, one, {2}], "TwoLoop" -> Map[normal, two, {2}], "MixedEWQCD" -> mixed,
    "SubloopExpressions" -> qcd|>
];

(* One-line Wolfram Language text of an expression, with inexact numbers shown to about 10 digits. *)
RCExpressionText[expr_] := ToString[Map[If[InexactNumberQ[#], SetPrecision[#, Min[Precision[#], 10]], #] &, expr, {-1}],
  InputForm, NumberMarks -> False, PageWidth -> Infinity];
