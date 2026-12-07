(* Get this file to obtain a function f: f[T3a1[s,a,b,c]] returns the definition of that integral
   (masterIntegralDefinitions in evaluate_RCs.wl).
   All mass arguments are squared masses. Q^2 denotes the Minkowski square of Q.
   Inactive[MomentumIntegral][f,k,d] denotes the formal integral of f over d^d k.
   Take eta to zero from above after integration. mu is the scale in GeV. *)
Module[{family, define, bubble, q = Global`q, k1 = Global`k1, k2 = Global`k2,
        p = Global`p, p1 = Global`p1, p2 = Global`p2,
        eps = Global`eps, mu = Global`mu, eta = Global`eta, x = Global`x},

  family[loops_, lines_, masses_, powers_, invariants_] := Module[
    {dim = 4-2 eps, normalization, integrand},
    normalization = mu^(2 eps)/(I Pi^(2-eps));
    integrand = Times @@ MapThread[(#1^2 - #2 + I eta)^(-#3) &, {lines, masses, powers}];
    <|"LoopMomenta" -> loops, "LineMomenta" -> lines, "SquaredMasses" -> masses,
      "Powers" -> powers, "Invariants" -> invariants, "Dimension" -> dim,
      "LoopMeasureFactor" -> normalization, "Prescription" -> "eta -> 0+",
      "Integrand" -> integrand, "Expression" ->
        Fold[Inactive[Global`MomentumIntegral][normalization #1, #2, dim] &, integrand, loops]|>
  ];

  define[Global`A0[a_]] := Append[family[{q}, {q}, {a}, {1}, {}],
    "ClosedForm" -> If[TrueQ[a == 0], 0, -Gamma[eps-1] mu^(2 eps) a^(1-eps)]];
  bubble[s_, a_, b_] := Append[family[{q}, {q,q+p}, {a,b}, {1,1}, {p^2 -> s}],
    "FeynmanParameters" -> Gamma[eps] mu^(2 eps) Inactive[Integrate][
      ((1-x) a + x b - s x (1-x) - I eta)^(-eps), {x,0,1}]];
  define[Global`B0[s_,a_,b_]] := bubble[s,a,b];
  define[Global`B0Re[s_,a_,b_]] := With[{full = bubble[s,a,b]},
    Join[full, <|"Projection" -> "Real part of each Laurent coefficient",
      "Expression" -> Inactive[Re][full["Expression"]],
      "FeynmanParameters" -> Inactive[Re][full["FeynmanParameters"]]|>]];
  define[Global`C0[s1_,s2_,s3_,a_,b_,c_]] := family[{q}, {q,q+p1,q+p1+p2},
    {a,b,c}, {1,1,1}, {p1^2 -> s1,p2^2 -> s2,(p1+p2)^2 -> s3}];

  define[Global`T3[a_,b_,c_]] := family[{k1,k2}, {k1,k1-k2,k2}, {a,b,c}, {1,1,1}, {}];
  define[Global`T3a[s_,a_,b_,c_]] := family[{k1,k2}, {k1+p,k1-k2,k2},
    {a,b,c}, {1,1,1}, {p^2 -> s}];
  define[Global`T3a1[s_,a_,b_,c_]] := family[{k1,k2}, {k1+p,k1-k2,k2},
    {a,b,c}, {2,1,1}, {p^2 -> s}];
  define[Global`T4a[s_,a_,b_,c_,h_]] := family[{k1,k2}, {k1,k1+p,k1-k2,k2},
    {a,b,c,h}, {1,1,1,1}, {p^2 -> s}];
  define[Global`T4a1[s_,a_,b_,c_,h_]] := family[{k1,k2}, {k1,k1+p,k1-k2,k2},
    {a,b,c,h}, {2,1,1,1}, {p^2 -> s}];
  define[Global`T5a[s_,a_,b_,c_,h_,j_]] := family[{k1,k2}, {k1,k1+p,k1-k2,k2,k2+p},
    {a,b,c,h,j}, {1,1,1,1,1}, {p^2 -> s}];
  define[call_] := Missing["UnknownIntegral", call];

  Function[call, define[call]]
]
