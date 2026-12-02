(* ::Package:: *)

(* ::Section:: *)
(* Analytical summation of associated Legendre series with integer-pole rational weights *)


(*
   Definitions:
     S_i^m(x,t)   = Sum[n^i P_n^m(x) t^n, {n,m,Infinity}]
     T_{j,z}^m    = Sum[P_n^m(x) t^n/(n-z)^j, {n>=m, n!=z}]
     R(x,t)       = Sum[R(n) P_n^m(x) t^n, {n>=m, R(n) finite}]

   Default mathematical domain:
     m >= 0, j >= 1, z an integer, -1 <= x <= 1, 0 < t < 1.

   IMPORTANT:
   - The symbol n must remain unassigned: it is the degree variable in R(n).
   - For genuinely high-precision reference values, supply x and t as exact
     rationals (e.g. 3/5, 19/20), rather than machine-precision decimals.
*)

ClearAll[
  myPower, Cm, s, Gm, Qim,
  DetermineTruncatOrder, Sseries, Sanaly, SanalyForm,
  Uj, Vj, Tjzm, Tanaly, TanalyForm, Tseries, RanalyForm, Ranaly, Rseries
];
(* Load the external MPL implementation *)
Get[FileNameJoin[{NotebookDirectory[],"package\\NumPolyLog.wl"}]];


(* ::Section:: *)
(*Generating function and power-weighted series S_i^m(x,t)*)


(* Power function to define 0^0 = 1*)
myPower[0, 0] = 1;
myPower[x_, y_] := x^y;

(* Condon-Shortley normalization coefficient for P_n^m. *)
Cm[m_Integer?NonNegative, x_]:=(-1)^m(2 m)!myPower[1 - x^2, m / 2] / (2^m m!);

(* Generating function: G_m = Sum[P_n^m(x) t^n, {n,m,Infinity}]. *)
s[x_, t_] := Sqrt[t^2 - 2x t + 1];
Gm[0, x_, t_]:= 1 / s[x, t];
Gm[m_Integer?Positive, x_, t_]:= If[TrueQ[Abs[x]==1], 0, Cm[m, x] t^m / s[x, t] ^ (2m + 1)];

(* Power weighted series S_i^m = G_m Q_i^m/s^(2i). *)
Qim[0, m_, x_, t_] := 1;
Qim[1, m_, x_, t_] := m(1 - t^2) + t(x - t);
(* Apply the Theta operator t d/dt to obtain the next numerator. *)
Qim[i_Integer?Positive, m_Integer?NonNegative, x_, t_] /; i >= 2 :=
  Qim[i, m, x, t] = Together[s[x, t]^2 t D[Qim[i - 1, m, x, t], t] + Qim[i - 1, m, x, t] (m+(2i-1)x t-(m+2i-1)t^2)];

(* Truncated series for numerical verification *)
DetermineTruncatOrder[k_Integer, m_Integer?NonNegative, t_, tol_:10^(-20)] /; -1 < t < 1 := Module[{low = m, high = m + 1, mid, tt,tail},
  (* Upper bound for the remaining tail *)
  tt = Abs[t];
  tail[n_] := (1 + 1/(2 n + 2))^m tt^(n + 1)LerchPhi[tt, -(k + m), n + 1];
  (* Check the initial truncation order *)
  If[tail[low] <= tol, Return[low]];
  (* Find the upper bound by exponential search *)
  While[tail[high] > tol, high = 2 high;];
  (* Binary search *)
  While[high - low > 1, mid = Quotient[low + high, 2];
   If[tail[mid] <= tol, high = mid, low = mid];];
  high]

(* Direct finite series, evaluated with the requested working precision of Sim. *)   
Sseries[i_Integer?NonNegative, m_Integer?NonNegative, x_, t_, nmax_:300, wp_:34] :=
Module[{xx = SetPrecision[x, wp], tt = SetPrecision[t, wp]}, 
Sum[myPower[tt, n]LegendreP[n, m, xx]myPower[n, i], {n, m, nmax}]
]

(* Analytical summation of S_i^m. *)
Sanaly[i_Integer?NonNegative, m_Integer?NonNegative, x_, t_] :=
 Module[{result, v}, 
 If[m >= 1 && TrueQ[Abs[x] == 1], Return[0]];
 result = Gm[m, x, v]Qim[i, m, x, v] / s[x, v]^(2 i);
 result = FullSimplify[result, Assumptions -> {-1 <= x <= 1, 0 < Abs[v] <= 1}];
 result /. v->t];
 
(* Format the analytical expression of S_i^m using s and u as abbreviations. *) 
SanalyForm[i_Integer?NonNegative, m_Integer?NonNegative] := Module[{expr, rules, compactForm, vars},
  (* Analytical expression *)
  expr = Sanaly[i, m, x, t];
  (* Replacement rules *)
  rules={(1+t^2-2 t x)^p_.:>s^(2 p),(1-x^2)^p_.:>u^(2 p),(x^2-1)^p_.:>(-1)^p u^(2 p)};
  (*Simplification*)
  expr = FullSimplify[expr/. rules, ComplexityFunction->(LeafCount[#]+5 Depth[#]&),Assumptions->-1<=x<=1 && 0<Abs[t]<=1 && s>0 && u>0];
  expr = expr /. rules
  ]


(* ::Section:: *)
(*Inverse-power-weighted series T^m_{j,z}(x,t)*)


(* Seeds U_j and V_j *)
(* U_j = Sum[t^n P_n(x)/n^j, {n,1,Infinity}]            *)
(* V_j = Sum[t^(n+1) P_n(x)/(n+1)^j, {n,0,Infinity}]   *)
(* ---------- j = 1 ---------- *)
Uj[1, x_, t_] := Log[2/(1 - x t + s[x,t])];
Vj[1, x_, t_] := Log[(1 + t + s[x,t])/(1 - t + s[x,t])];
(*--------x = 1----------------*)
Uj[j_Integer?Positive, x_?NumericQ, t_] /; j >= 2 && TrueQ[x == 1] := PolyLog[j, t];
Vj[j_Integer?Positive, x_?NumericQ, t_] /; j >= 2 && TrueQ[x == 1] := PolyLog[j, t];
(*--------x = -1----------------*)
Uj[j_Integer?Positive, x_?NumericQ, t_] /; j >= 2 && TrueQ[x == -1] := PolyLog[j, -t];
Vj[j_Integer?Positive, x_?NumericQ, t_] /; j >= 2 && TrueQ[x == -1] := -PolyLog[j, -t];
(* ---------- j = 2 ---------- *)
Uj[2, x_, t_] := -PolyLog[2, (t - x t)/(1 - x t + s[x,t])] - PolyLog[2, (t + x t)/(x t - s[x,t] - 1)] - 1/2 Uj[1, x, t] ^ 2;
Vj[2, x_, t_] := PolyLog[2, (t + x t)/(x t - s[x,t] - 1)] - PolyLog[2, (t - x t)/(1 - x t + s[x,t])] + 2 PolyLog[2, (2 t)/(1 + t + s[x,t])] + 1/2 Vj[1, x, t] ^ 2 ;			 
(* ---------- j >= 3 ---------- *)
(* General GPL evaluation for j >= 3:
     xi = t/(1 - x t + s),
     alphabet B = {0, 1/(1-x), -1/(1+x)},
     signs epsilon = {+1,-1,-1}.
*)
Uj[j_Integer?Positive, x_, t_] /; j >= 3 := Module[{B, eps, xi, expr, indices, lp, lm},
	lp = 1 / (1 - x); lm = 1 / (-1 - x);
	B = {0, lp, lm}; eps = {1, -1, -1};
	indices = Tuples[Range[Length[B]], j - 1];
	xi = t / (1 - x t + s[x, t]);
	expr = Table[With[{prefix = B[[ind]], coeff = Times @@ eps[[ind]]},
	       coeff (MPLG[Join[prefix, {lp}], xi] + MPLG[Join[prefix, {lm}], xi])], {ind, indices}];
	expr = Total[expr]
];

Vj[j_Integer?Positive, x_, t_] /; j >= 3 := Module[{B, eps, xi, expr, indices, lp, lm},
	lp = 1 / (1 - x); lm = 1 / (-1 - x);
	B = {0, lp, lm}; eps = {1, -1, -1};
	indices = Tuples[Range[Length[B]], j - 1];
	xi = t / (1 - x t + s[x, t]);
	expr = Table[With[{prefix = B[[ind]], coeff = Times @@ eps[[ind]]},
	       coeff (MPLG[Join[prefix, {lm}], xi] - MPLG[Join[prefix, {lp}], xi])], {ind, indices}];
	expr = Total[expr]
];

(* Recurrence relations *)
(* j = 0 *)
Tjzm[0, m_Integer?NonNegative, z_Integer, x_, t_, calUjVj_: True] :=
  If[m >= 1 && TrueQ[Abs[x] == 1], 0,
    Gm[m, x, t] - If[z < m, 0, t^z LegendreP[z, m, x]]
  ];

(* Base cases at m = 0 for z = 0 and z = -1. *)
(* T^0_{j, 0} = U_j           *)
(* T^0_{j, -1} = V_j/t        *)
Tjzm[j_Integer?Positive, 0, 0, x_, t_, calUjVj_:True] := If[calUjVj, Uj[j, x, t], Inactive[Uj][j, x, t]];
Tjzm[j_Integer?Positive, 0, -1, x_, t_, calUjVj_:True] := If[calUjVj, Vj[j, x, t], Inactive[Vj][j, x, t]] / t;

(* Rightward recurrence in z, for z = 1,2,3,... *)
Tjzm[j_Integer?Positive, 0, z_Integer?Positive, x_, t_, calUjVj_:True] := Module[{q = z - 1},
	Tjzm[j, 0, z, x, t, calUjVj] = 1 / (q + 1) ((2 q + 1) x t Tjzm[j, 0, q, x, t, calUjVj]
	-q t^2 Tjzm[j, 0, q - 1, x, t, calUjVj] + 2 x t Tjzm[j - 1, 0, q, x, t, calUjVj]
	- t^2 Tjzm[j - 1, 0, q - 1, x, t, calUjVj] - Tjzm[j - 1, 0, q + 1, x, t, calUjVj])];

(* Leftward recurrence in z, for z = -2,-3,-4,... *)
Tjzm[j_Integer?Positive, 0, z_Integer /; z <= -2, x_, t_, calUjVj_:True] :=
	Tjzm[j, 0, z, x, t, calUjVj] = Module[{q = z + 1},
       1/(q t^2) ((2 q + 1) x t Tjzm[j, 0, q, x, t, calUjVj] - (q + 1) Tjzm[j, 0, q + 1, x, t, calUjVj]
       + 2 x t Tjzm[j - 1, 0, q, x, t, calUjVj] - t^2 Tjzm[j - 1, 0, q - 1, x, t, calUjVj] - Tjzm[j - 1, 0, q + 1, x, t, calUjVj])];

(* Recurrence in the order m *)
Tjzm[j_Integer?Positive, m_Integer?Positive, z_Integer, x_, t_, calUjVj_:True] := Module[{q = m - 1, uu = Sqrt[1 - x^2]},
If[TrueQ[Abs[x] == 1], 0, 
Tjzm[j, m, z, x, t, calUjVj] = 1 / uu(x (Tjzm[j - 1, q, z, x, t, calUjVj] + (z - q) Tjzm[j, q, z, x, t, calUjVj])
     - t (Tjzm[j - 1, q, z - 1, x, t, calUjVj] + (z + q) Tjzm[j, q, z - 1, x, t, calUjVj]))]]

(* Calculate a T series analytically, optionally leaving U_j and V_j inactive. *) 
Tanaly[j_Integer?Positive, m_Integer?NonNegative, z_Integer, x_, t_, calUjVj_:True] := Module[{v},
	If[NumericQ[x] && NumericQ[t] && TrueQ[Abs[t] != 1], Tjzm[j, m, z, x, t, calUjVj],
	Simplify[Tjzm[j, m, z, x, v, calUjVj], Assumptions -> {-1 <= x <= 1 && 0 < Abs[v] <= 1}] /. v->t]
	]

(* Generate a compact symbolic formula with u=sqrt(1-x^2) and s=sqrt(1-2xt+t^2). *)
TanalyForm[j_Integer?Positive, m_Integer?NonNegative, z_Integer] := Module[{expr, rules1, rules2, compactForm},
  (* Analytical expression *)
  expr = Simplify[Tjzm[j, m, z, x, t, False], Assumptions -> -1 < x < 1 && 0 < Abs[t] <= 1];
  (* Replacement rules *)
  rules1 = {(1 - x^2)^p_. :> u^(2 p), (x^2 - 1)^p_. :> (-1)^p u^(2 p), (1 + t^2 - 2 t x)^p_. :> s^(2 p)};
  (* Keep U_j and V_j symbolic to make the output manageable. *)
  rules2 = {Inactive[Uj][k_Integer, x, t] :> Subscript[U, k], Inactive[Vj][k_Integer, x, t] :> Subscript[V, k]};
  (* Simplification *)
  expr = expr /. rules1;
  expr = FullSimplify[expr, Assumptions -> -1 < x < 1 && 0 < Abs[t] <= 1 && s > 0 && u > 0];
  expr = expr /. rules1 /. rules2;
  (* Gather the symbolic seed functions and collect the numerator. *)
  compactForm[expression_] := Module[{f, num, den, vars},
    f = Cancel[Together[expression]];
    num = Numerator[f];
    den = Denominator[f];
    (* Automatically identify all U_k and V_k *)
    vars = DeleteDuplicates[Cases[num, Subscript[U, _Integer] | Subscript[V, _Integer], Infinity]];
    Collect[num, Join[vars, {s}], Factor]/den
    ];
  (* Return result *)
  compactForm[expr]
  ]

(* Direct finite series, evaluated with the requested working precision of Tjzm. *)  
Tseries[j_Integer?Positive, m_Integer?NonNegative, z_Integer, x_, t_, nmax_Integer:300, wp_:34] :=
 Module[{xx = SetPrecision[x, wp], tt = SetPrecision[t, wp]}, 
  Sum[If[n == z, 0, tt^n LegendreP[n, m, xx]/(n - z)^j], {n, m, nmax}]
 ]


(* ::Section:: *)
(*Rationally weighted series with only integer poles*)


checkRationalWeight::notrat =
  "The weight must be a rational function of the degree variable n.";
checkRationalWeight::noninteger =
  "The rational weight has poles that are not fixed integers.";
checkRationalWeight::assignedN =
  "Clear the degree variable n before defining or checking R(n).";
checkRationalWeight::factor =
  "Exact denominator factorization failed; check whether R(n) contains approximate or unsupported parameters.";

(*
  Determine whether the reduced denominator consists only of linear
  factors n-z with integer z.  The check is performed before calling
  PartialFractionElements, avoiding unnecessary complex-root expansion.

  Exact polynomial/rational coefficients are recommended. Symbolic poles
  (e.g. n-a) are rejected unless they simplify to explicit integers.
*)
checkRationalWeight[weight_] := Module[
  {rn, den, factors, nonintegerFactors},
  If[OwnValues[n] =!= {},
    Message[checkRationalWeight::assignedN]; Return[$Failed]
  ];
  rn = Cancel[Together[weight]];
  If[
    ! PolynomialQ[Numerator[rn], n] ||
    ! PolynomialQ[Denominator[rn], n],
    Message[checkRationalWeight::notrat];
    Return[$Failed]
  ];
  den = Denominator[rn];
  factors = Quiet@Check[FactorList[den], $Failed];
  If[factors === $Failed,
    Message[checkRationalWeight::factor]; Return[$Failed]
  ];
  factors = Select[factors, Exponent[First[#], n] > 0 &];
  nonintegerFactors = Select[
    factors,
    Function[item,
      Exponent[item[[1]], n] != 1 ||
      ! IntegerQ[-Coefficient[item[[1]], n, 0]/
                    Coefficient[item[[1]], n, 1]]
    ]
  ];
  If[nonintegerFactors =!= {},
    Message[checkRationalWeight::noninteger];
    Return[$Failed]
  ];
  <|"RationalFunction" -> rn,
    "Decomposition" -> PartialFractionElements[rn, n]|>
];

(*
  Reduce R(n) to its polynomial and partial-fraction components:
     R(n) = sum_i a_i n^i + sum_(z,j) b_(z,j)/(n-z)^j.
  Let K be the set of integer poles z >= m.  All degrees in K must be
  removed from the polynomial part; in each T_(j,z) term, z is already
  excluded, so contributions at the other poles in K are removed.
*)  
RanalyForm[Rn_, m_Integer?NonNegative,isExp_:False] := Module[{checked, dec, poles, polyCoeff, fracCoeff, Kset, Spart, Tpart, finitePart, expr},
  checked = checkRationalWeight[Rn];
  If[checked === $Failed, Return[$Failed]];
  (* Partial fraction decomposition *)
  dec = checked["Decomposition"];
  poles = dec["Poles"];

  (* Extract coefficients and excluded degrees *)
  polyCoeff = CoefficientList[dec["PolynomialPart"], n];
  fracCoeff = MapThread[{#1, #2, Table[SeriesCoefficient[dec["FractionalPart"], {n, #1, -j}], {j, #2}]} &, {poles, dec["PoleMultiplicities"]}];
  Kset = Select[poles, # >= m &];

  (* Polynomial contribution *)
  Spart = Sum[polyCoeff[[i + 1]] Inactive[SanalyForm][i, m], {i, 0, Length[polyCoeff] - 1}];

  (* Partial-fraction contribution *)
  Tpart = Sum[Sum[fracCoeff[[l, 3, j]] Inactive[TanalyForm][j, m, fracCoeff[[l, 1]]], {j, 1, fracCoeff[[l, 2]]}], {l, 1, Length[fracCoeff]}];

  (* Correction for excluded degrees *)
  finitePart = Sum[(dec["PolynomialPart"] /. n -> k) Inactive[LegendreP][k, m, x] t^k, {k, Kset}] + Sum[Sum[fracCoeff[[l, 3, j]] Sum[Inactive[LegendreP][k, m, x] t^k/(k - fracCoeff[[l, 1]])^j,
        {k, Complement[Kset, {fracCoeff[[l, 1]]}]}], {j, 1, fracCoeff[[l, 2]]}], {l, 1, Length[fracCoeff]}];
  (* Simplify the final analytical expression *)
  expr = Spart + Tpart - finitePart;
  If[isExp, 
  Cancel[Together[Activate[expr] /. {(1-x^2)^p_.:>u^(2 p),(x^2-1)^p_.:>(-1)^p u^(2 p)}]],
  Simplify[expr]]
]

(* Evaluate the general analytical expression at numerical x and t. *)
Ranaly[Rn_, m_Integer?NonNegative, xx_, tt_] := Module[{expr, rules, checked},
 (* Validate BEFORE the endpoint shortcut; invalid R(n) is never accepted. *)
checked = checkRationalWeight[Rn];
If[checked === $Failed, Return[$Failed]];
(* Endpoint vanishing applies to positive orders only, not to m = 0. *)
If[TrueQ[Abs[xx] == 1] && m >= 1, Return[0]];
expr = RanalyForm[Rn, m];
If[expr === $Failed, Return[$Failed]];
expr = Activate[expr];
rules = {s->s[x, t], u->Sqrt[1-x^2], Subscript[U, k_]:>Inactive[Uj][k, x, t], Subscript[V, k_]:>Inactive[Vj][k, x, t]};
expr = expr /. rules;
Activate[expr /. {x->xx, t->tt}]
];

(* Direct finite sum for an arbitrary integer-pole rational weight. *)
Rseries[Rn_, m_Integer?NonNegative, x_, t_, nmax_Integer:300, wp_:34] :=
 Module[{xx = SetPrecision[x, wp], tt = SetPrecision[t, wp], checked, rn, dec, poles, Nset},
  checked = checkRationalWeight[Rn];
  If[checked === $Failed, Return[$Failed]]; 
  rn = checked["RationalFunction"];
  dec = checked["Decomposition"];
  poles = dec["Poles"];
  (* Omit every degree at which the reduced rational weight has a pole. *)
  Nset = Complement[Range[m, nmax], Select[poles, # >= m &]];
  Sum[rn tt^n LegendreP[n, m, xx], {n, Nset}]
 ]
