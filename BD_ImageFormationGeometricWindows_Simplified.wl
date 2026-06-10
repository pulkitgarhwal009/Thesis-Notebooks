(* ::Package:: *)

ClearAll["Global`*"];

finiteRealQ[x_] := Quiet @ Check[
  NumericQ[x] &&
    FreeQ[N[x], Complex] &&
    x =!= Indeterminate &&
    x =!= ComplexInfinity &&
    x =!= Infinity &&
    x =!= -Infinity,
  False
];

cLight = 1.0;
M = 1.0;
GInfinity = 1.0;

omegaCrit = -4.0/3.0;
omegaBranchMin = -3.0/2.0;

omegaList = {-1.48, -1.47, -1.45, -1.40, -1.38, -1.36, -1.35, -1.34, -1.33332, -1.0, 0.0, 1.0, 3.0, 6.0};
rObs = 5000.0 M;
rSource = 9.0 M;
observerInclination = 80.0 Degree;

impactParameterMin = 0.01;
directSamples = 90;
turningSamples = 110;
etaSamples = 1400;
displayOrderMax = 2;
epsRadius = 10^-20;
epsTag = "eps1em20";
epsU = 10^-6;
yClipMax = 10.0;
nearSingularityLogSamples = 90;
nearSingularityLogMaxOffset = 0.35;

imageFormationFigures = Reap[
Do[
omega = N[omegaCase, 20];

Phi0OfOmega[w_?NumericQ] := (2.0 w + 4.0)/(2.0 w + 3.0);
AOfOmega[w_?NumericQ] := Sqrt[(2.0 w + 4.0)/(2.0 w + 3.0)];
BOfOmega[w_?NumericQ] := -((w + 1.0)/(w + 2.0)) AOfOmega[w];
EtaOfOmega[w_?NumericQ] := M/AOfOmega[w];

rSing[w_?NumericQ] := 2.0 EtaOfOmega[w];
XOf[r_?NumericQ, w_?NumericQ] := 1.0 - rSing[w]/r;

fMetric[r_?NumericQ, w_?NumericQ] := XOf[r, w]^AOfOmega[w];
gMetric[r_?NumericQ, w_?NumericQ] := XOf[r, w]^BOfOmega[w];
hMetric[r_?NumericQ, w_?NumericQ] := r^2 XOf[r, w]^(1.0 + BOfOmega[w]);

QOf[r_?NumericQ, w_?NumericQ] := Sqrt[hMetric[r, w]/fMetric[r, w]];
rPhoton[w_?NumericQ] := EtaOfOmega[w] (1.0 + AOfOmega[w] - BOfOmega[w]);
bPhoton[w_?NumericQ] := Module[{rph = rPhoton[w]}, QOf[rph, w]];

SupportedOmegaQ[w_?NumericQ] := w > omegaBranchMin;
PhysicalThesisRegimeQ[w_?NumericQ] := w > omegaCrit;

CurrentRegimeLabel[w_?NumericQ] := Which[
  PhysicalThesisRegimeQ[w], "external photon-sphere regime",
  SupportedOmegaQ[w], "subcritical no-external-photon-sphere regime",
  True, "outside supported branch"
];

If[!SupportedOmegaQ[omega],
  Continue[]
];

OmegaSq[r_?NumericQ, w_?NumericQ] := Module[{eta, a, b, x},
  eta = EtaOfOmega[w];
  a = AOfOmega[w];
  b = BOfOmega[w];
  x = XOf[r, w];
  (a eta x^(a - b - 1.0))/(r^2 (r + eta (b - 1.0)))
];

OrbitDenominator[r_?NumericQ, w_?NumericQ] := fMetric[r, w] - OmegaSq[r, w] hMetric[r, w];

PhysicalCircularOrbitQ[r_?NumericQ, w_?NumericQ] := Module[{x, osq, den},
  x = Quiet @ Check[N[XOf[r, w], 30], Indeterminate];
  osq = Quiet @ Check[N[OmegaSq[r, w], 30], Indeterminate];
  den = Quiet @ Check[N[OrbitDenominator[r, w], 30], Indeterminate];
  NumericQ[x] && NumericQ[osq] && NumericQ[den] && x > 0 && osq > 0 && den > 0
];

If[!PhysicalCircularOrbitQ[rSource, omega],
  Continue[]
];

TurningImpactParameter[r0_?NumericQ, w_?NumericQ] := Module[{x, exponent},
  If[r0 <= rSing[w], Return[Indeterminate]];
  x = XOf[r0, w];
  If[!NumericQ[x] || x <= 0, Return[Indeterminate]];
  exponent = (1.0 + BOfOmega[w] - AOfOmega[w])/2.0;
  r0 Exp[exponent Log[x]]
];

PhotonRadicand[r_?NumericQ, b_?NumericQ, w_?NumericQ] := 1.0/(b^2 fMetric[r, w]) - 1.0/hMetric[r, w];
validRadicandQ[arg_?NumericQ, tol_: 10^-30] := arg >= -tol;

PhiIntegrand[r_?NumericQ, b_?NumericQ, w_?NumericQ] := Module[{arg, val},
  If[r <= rSing[w] || !finiteRealQ[b] || b <= 0, Return[Indeterminate]];
  arg = PhotonRadicand[r, b, w];
  If[!NumericQ[arg] || !validRadicandQ[arg], Return[Indeterminate]];
  val = Sqrt[gMetric[r, w]]/(hMetric[r, w] Sqrt[Max[arg, 0]]);
  If[finiteRealQ[val] && val >= 0, val, Indeterminate]
];

PhiDirect[b_?NumericQ] := Quiet @ Check[
  NIntegrate[
    PhiIntegrand[r, b, omega],
    {r, rSource, rObs},
    Method -> "LocalAdaptive",
    MaxRecursion -> 20
  ],
  Indeterminate
];

PhiTurning[r0_?NumericQ] := Module[{b, uMax1, uMax2, int1, int2},
  If[r0 >= rSource, Return[Indeterminate]];
  b = TurningImpactParameter[r0, omega];
  If[!finiteRealQ[b] || b <= 0, Return[Indeterminate]];
  uMax1 = Sqrt[rSource - r0];
  uMax2 = Sqrt[rObs - r0];
  int1 = Quiet @ Check[
    NIntegrate[
      (2.0 u PhiIntegrand[u^2 + r0, b, omega]),
      {u, epsU, uMax1},
      Method -> "LocalAdaptive",
      MaxRecursion -> 20
    ],
    Indeterminate
  ];
  int2 = Quiet @ Check[
    NIntegrate[
      (2.0 u PhiIntegrand[u^2 + r0, b, omega]),
      {u, epsU, uMax2},
      Method -> "LocalAdaptive",
      MaxRecursion -> 20
    ],
    Indeterminate
  ];
  If[finiteRealQ[int1] && finiteRealQ[int2], int1 + int2, Indeterminate]
];

CosineCluster[min_?NumericQ, max_?NumericQ, n_Integer?Positive] := Table[
  min + (max - min) (1.0 - Cos[Pi step/n])/2.0,
  {step, 0, n}
];

LogOffsetCluster[min_?NumericQ, max_?NumericQ, n_Integer?Positive] := Module[{lo, hi},
  If[min <= 0 || max <= min || n < 2, Return[{}]];
  lo = Log[min];
  hi = Log[max];
  Table[Exp[lo + (hi - lo) step/(n - 1)], {step, 0, n - 1}]
];

bAtSource = TurningImpactParameter[rSource, omega];
rLowerTurning = If[PhysicalThesisRegimeQ[omega], rPhoton[omega] + epsRadius, rSing[omega] + epsRadius];

directBValues = Most @ CosineCluster[impactParameterMin, bAtSource - 10^-4, directSamples];
turningR0CosineValues = Reverse @ Rest @ Most @ CosineCluster[rLowerTurning, rSource - 10^-4, turningSamples];
turningR0LogValues = If[
  PhysicalThesisRegimeQ[omega],
  {},
  Module[{maxOffset},
    maxOffset = Min[nearSingularityLogMaxOffset, rSource - rSing[omega] - 10^-4];
    rSing[omega] + LogOffsetCluster[epsRadius, maxOffset, nearSingularityLogSamples]
  ]
];
turningR0Values = Sort[
  DeleteDuplicates[
    Select[
      Join[turningR0CosineValues, turningR0LogValues],
      rLowerTurning <= # <= rSource - 10^-4 &
    ],
    Abs[#1 - #2] < 10^-12 &
  ],
  Greater
];

directBranch = Cases[
  Table[Module[{phiVal = PhiDirect[b]}, If[finiteRealQ[phiVal], {b, phiVal}, Nothing]], {b, directBValues}],
  {_?NumericQ, _?NumericQ}
];

turningBranch = Cases[
  Table[
    Module[{bVal, phiVal},
      bVal = TurningImpactParameter[r0, omega];
      phiVal = PhiTurning[r0];
      If[finiteRealQ[bVal] && finiteRealQ[phiVal], {bVal, phiVal, r0}, Nothing]
    ],
    {r0, turningR0Values}
  ],
  {_?NumericQ, _?NumericQ, _?NumericQ}
];

turningBranchPlot = If[turningBranch === {}, {}, turningBranch[[All, {1, 2}]]];

If[directBranch === {} && turningBranch === {},
  Continue[]
];

phiObsFamily[k_Integer?NonNegative, etaAng_?NumericQ] := k Pi + ArcCos[
  -(Sin[etaAng] Tan[observerInclination])/
    Sqrt[1.0 + Sin[etaAng]^2 Tan[observerInclination]^2]
];

(* Use the same full observer-screen angular domain as BuildScreenSegments.
   Restricting this to [0, Pi] hides the lower-half image-window range and can
   make valid k-order screen curves look inconsistent with the left panel. *)
etaWindowValues = Subdivide[0.0, 2.0 Pi, etaSamples];

windowTable = Table[
  Module[{vals, minVal, maxVal},
    vals = phiObsFamily[k, #] & /@ etaWindowValues;
    minVal = Min[vals];
    maxVal = Max[vals];
    <|
      "Order" -> k,
      "Label" -> "k = " <> ToString[k],
      "PhiMin" -> minVal,
      "PhiMax" -> maxVal,
      "PhiMinLabel" -> "\[Phi]min^(k=" <> ToString[k] <> ")",
      "PhiMaxLabel" -> "\[Phi]max^(k=" <> ToString[k] <> ")",
      "LineColor" -> Which[
        k == 0, RGBColor[0.90, 0.40, 0.10],
        k == 1, RGBColor[0.18, 0.35, 0.90],
        k == 2, GrayLevel[0.25],
        True, GrayLevel[0.45]
      ],
      "FillColor" -> Which[
        k == 0, RGBColor[0.95, 0.90, 0.84],
        k == 1, RGBColor[0.87, 0.91, 0.98],
        k == 2, GrayLevel[0.92],
        True, GrayLevel[0.95]
      ]
    |>
  ],
  {k, 0, displayOrderMax}
];

allBValues = Join[
  If[directBranch === {}, {}, directBranch[[All, 1]]],
  If[turningBranchPlot === {}, {}, turningBranchPlot[[All, 1]]]
];

xPlotRangeLeft = {0.0, 1.02 Max[allBValues]};
yPlotRangeLeft = {0.0, yClipMax};

windowRectangles = Flatten @ Table[
  If[
    window["PhiMax"] > yPlotRangeLeft[[1]] && window["PhiMin"] < yPlotRangeLeft[[2]],
    {
      Directive[Opacity[0.22], window["FillColor"]],
      Rectangle[
        {xPlotRangeLeft[[1]], Max[yPlotRangeLeft[[1]], window["PhiMin"]]},
        {xPlotRangeLeft[[2]], Min[yPlotRangeLeft[[2]], window["PhiMax"]]}
      ]
    },
    Nothing
  ],
  {window, windowTable}
];

windowLines = Flatten @ Table[
  {
    Directive[window["LineColor"], Dashed, AbsoluteThickness[1.2]],
    Line[{{xPlotRangeLeft[[1]], window["PhiMin"]}, {xPlotRangeLeft[[2]], window["PhiMin"]}}],
    Line[{{xPlotRangeLeft[[1]], window["PhiMax"]}, {xPlotRangeLeft[[2]], window["PhiMax"]}}]
  },
  {window, windowTable}
];

windowText = Flatten @ Table[
  If[
    window["PhiMax"] > yPlotRangeLeft[[1]] && window["PhiMin"] < yPlotRangeLeft[[2]],
    {
      Inset[
        Style[window["Label"], 13, FontFamily -> "Times", Background -> White],
        {0.35 xPlotRangeLeft[[2]], 0.5 (window["PhiMin"] + window["PhiMax"])}
      ],
      Inset[
        Style[window["PhiMinLabel"], 11, FontFamily -> "Times", Background -> White],
        {0.94 xPlotRangeLeft[[2]], window["PhiMin"]},
        Right
      ],
      Inset[
        Style[window["PhiMaxLabel"], 11, FontFamily -> "Times", Background -> White],
        {0.94 xPlotRangeLeft[[2]], window["PhiMax"]},
        Right
      ]
    },
    Nothing
  ],
  {window, windowTable}
];

pointPEpilog = If[
  directBranch === {},
  {},
  {
    Directive[GrayLevel[0.55], Dashed, AbsoluteThickness[1.1]],
    Line[{{Last[directBranch][[1]], yPlotRangeLeft[[1]]}, {Last[directBranch][[1]], yPlotRangeLeft[[2]]}}],
    Black, PointSize[0.016], Point[Last[directBranch]],
    Inset[
      Style["P", 18, FontFamily -> "Times", Italic, Background -> White],
      Last[directBranch] + {-0.09 xPlotRangeLeft[[2]], 0.05 yPlotRangeLeft[[2]]}
    ],
    Inset[
      Style["b_max", 16, FontFamily -> "Times", Italic, Background -> White],
      {Last[directBranch][[1]] - 0.015 xPlotRangeLeft[[2]], 0.96 yPlotRangeLeft[[2]]},
      Right
    ]
  }
];

leftPanelAnnotations = {
  Inset[
    Style["(a)", 18, FontFamily -> "Times", Italic, Background -> White],
    Scaled[{0.5, 1.05}]
  ],
  Inset[
    Style[
      "\[Omega] = " <> ToString @ NumberForm[N[omega, 8], {Infinity, 5}],
      22, FontFamily -> "Times", Italic, Background -> White
    ],
    Scaled[{0.23, 0.93}]
  ],
  Inset[
    Style[
      "r = " <> ToString @ NumberForm[N[rSource/M, 8], {Infinity, 2}],
      22, FontFamily -> "Times", Italic, Background -> White
    ],
    Scaled[{0.23, 0.84}]
  ],
  Inset[
    Style[
      "\[Epsilon] = " <> epsTag,
      15, FontFamily -> "Times", Italic, Background -> White
    ],
    Scaled[{0.23, 0.77}]
  ],
  Inset[
    Style["turning-point", 20, FontFamily -> "Times", Italic, RGBColor[0.10, 0.52, 0.20], Background -> White],
    Scaled[{0.30, 0.36}]
  ],
  Inset[
    Style["direct", 20, FontFamily -> "Times", Italic, RGBColor[0.86, 0.14, 0.14], Background -> White],
    Scaled[{0.74, 0.10}]
  ]
};

leftPanel = ListLinePlot[
  {directBranch, turningBranchPlot},
  PlotStyle -> {
    Directive[RGBColor[0.86, 0.14, 0.14], AbsoluteThickness[2]],
    Directive[RGBColor[0.10, 0.52, 0.20], AbsoluteThickness[2]]
  },
  PlotRange -> {xPlotRangeLeft, yPlotRangeLeft},
  Frame -> True,
  Axes -> False,
  Background -> White,
  FrameStyle -> Directive[Black, AbsoluteThickness[0.8]],
  FrameTicksStyle -> Directive[Black, 14, FontFamily -> "Times"],
  LabelStyle -> Directive[Black, 15, FontFamily -> "Times"],
  BaseStyle -> Directive[Black, 13, FontFamily -> "Times"],
  ImageSize -> 520,
  AspectRatio -> 1.15,
  ImagePadding -> {{68, 18}, {56, 18}},
  PlotRangePadding -> {{Scaled[0.015], Scaled[0.015]}, {Scaled[0.012], Scaled[0.015]}},
  Prolog -> windowRectangles,
  Epilog -> Join[windowLines, windowText, pointPEpilog, leftPanelAnnotations],
  FrameLabel -> {
    Style["b, [M]", 18, FontFamily -> "Times", Italic],
    Style["\[Phi](b), [rad]", 18, FontFamily -> "Times", Italic]
  },
  PlotLabel -> Style["Geometric image windows", 20, FontFamily -> "Times", Bold]
];

BuildPhiInterpolations[branchPoints_List] := Module[
  {clean, chunks, current, currentSign, tol, signOf, data},
  clean = Cases[branchPoints, {_?NumericQ, _?NumericQ}];
  If[Length[clean] < 2, Return[{}]];
  tol = 10^-8;
  signOf[x_?NumericQ] := Which[x > tol, 1, x < -tol, -1, True, 0];
  chunks = {};
  current = {First[clean]};
  currentSign = 0;
  Do[
    Module[{prev = clean[[i - 1]], now = clean[[i]], s},
      s = signOf[now[[1]] - prev[[1]]];
      If[currentSign != 0 && s != 0 && s != currentSign,
        If[Length[current] >= 2, chunks = Append[chunks, current]];
        current = {prev, now};
        currentSign = s,
        current = Append[current, now];
        If[currentSign == 0 && s != 0, currentSign = s]
      ]
    ],
    {i, 2, Length[clean]}
  ];
  If[Length[current] >= 2, chunks = Append[chunks, current]];
  Cases[
    Table[
      data = DeleteDuplicatesBy[
        SortBy[chunks[[j]], First],
        Round[#[[1]], 10^-10] &
      ];
      If[
        Length[data] >= 2 &&
          Abs[data[[-1, 1]] - data[[1, 1]]] > tol,
        <|
          "Domain" -> {data[[1, 1]], data[[-1, 1]]},
          "Interpolation" -> Interpolation[data, InterpolationOrder -> 1],
          "PointCount" -> Length[data]
        |>,
        Nothing
      ],
      {j, Length[chunks]}
    ],
    _Association
  ]
];

BranchBAtPhi[interpInfo_, phiReq_?NumericQ] := Module[{domain, interp, bVal},
  If[!AssociationQ[interpInfo], Return[Indeterminate]];
  domain = interpInfo["Domain"];
  If[phiReq < domain[[1]] || phiReq > domain[[2]], Return[Indeterminate]];
  interp = interpInfo["Interpolation"];
  bVal = Quiet @ Check[interp[phiReq], Indeterminate];
  If[finiteRealQ[bVal] && bVal >= 0, bVal, Indeterminate]
];

BuildScreenSegments[interpInfo_, k_Integer?NonNegative, etaSamplesLocal_: etaSamples] := Module[
  {
    etaVals, rows, validRows, splitThreshold, maxB,
    bJumpThreshold, spatialJumpThreshold, rawSegments
  },
  If[MatchQ[interpInfo, _Missing], Return[{}]];
  etaVals = Subdivide[0.0, 2.0 Pi, etaSamplesLocal];
  rows = Table[
    Module[{phiReq, bVal},
      phiReq = phiObsFamily[k, etaAng];
      bVal = BranchBAtPhi[interpInfo, phiReq];
      If[finiteRealQ[bVal],
        {etaAng, bVal, bVal Cos[etaAng], bVal Sin[etaAng]},
        Nothing
      ]
    ],
    {etaAng, etaVals}
  ];
  validRows = Cases[rows, {_?NumericQ, _?NumericQ, _?NumericQ, _?NumericQ}];
  If[validRows === {}, Return[{}]];
  splitThreshold = 3.0 Pi/etaSamplesLocal;
  maxB = Max[validRows[[All, 2]]];
  bJumpThreshold = Max[0.25, 0.15 maxB];
  spatialJumpThreshold = Max[0.25, 0.18 maxB];
  rawSegments = Cases[
    (#[[All, {3, 4}]] &) /@ Split[
      validRows,
      (
        #2[[1]] - #1[[1]] <= splitThreshold &&
        Abs[#2[[2]] - #1[[2]]] <= bJumpThreshold &&
        EuclideanDistance[#2[[{3, 4}]], #1[[{3, 4}]]] <= spatialJumpThreshold
      ) &
    ],
    seg_ /; Length[seg] >= 3
  ];
  rawSegments
];

BuildScreenSegmentsFromInterpolations[interpList_List, k_Integer?NonNegative] :=
  Flatten[BuildScreenSegments[#, k] & /@ interpList, 1];

directPhiInterpolations = BuildPhiInterpolations[directBranch[[All, {2, 1}]]];
turningPhiInterpolations = BuildPhiInterpolations[turningBranchPlot[[All, {2, 1}]]];

directSegmentsByOrder = Table[
  BuildScreenSegmentsFromInterpolations[directPhiInterpolations, k],
  {k, 0, displayOrderMax}
];

turningSegmentsByOrder = Table[
  BuildScreenSegmentsFromInterpolations[turningPhiInterpolations, k],
  {k, 0, displayOrderMax}
];

OrderColor[k_Integer] := Which[
  k == 0, RGBColor[0.90, 0.35, 0.05],
  k == 1, RGBColor[0.18, 0.18, 0.90],
  k == 2, GrayLevel[0.1],
  True, GrayLevel[0.35]
];

OrderStyle[k_Integer] := Directive[
  OrderColor[k],
  AbsoluteThickness[2.1],
  JoinForm["Round"],
  CapForm["Round"]
];

OrderLabel[k_Integer] := Which[
  k == 0, "Primary image (k=0)",
  k == 1, "Secondary image (k=1)",
  k == 2, "Tertiary image (k=2)",
  True, "Higher-order image (k=" <> ToString[k] <> ")"
];

segmentRecords = Flatten[
  Table[
    Join[
      ({"turning", k, #} &) /@ turningSegmentsByOrder[[k + 1]],
      ({"direct", k, #} &) /@ directSegmentsByOrder[[k + 1]]
    ],
    {k, 0, displayOrderMax}
  ],
  1
];

presentIndices = If[
  segmentRecords === {},
  {},
  Sort[DeleteDuplicates[(#[[2]] + 1) & /@ segmentRecords]]
];

legendRecords = If[
  segmentRecords === {},
  {},
  Sort[DeleteDuplicates[segmentRecords[[All, 2]]]]
];

allSegments2D = If[segmentRecords === {}, {}, segmentRecords[[All, 3]]];
allStyles2D = If[
  segmentRecords === {},
  {},
  OrderStyle[#[[2]]] & /@ segmentRecords
];

plotRange2D = If[
  allSegments2D === {},
  {{-1.0, 1.0}, {-1.0, 1.0}},
  Module[{xs, ys, maxExtent},
    xs = Flatten[allSegments2D[[All, All, 1]]];
    ys = Flatten[allSegments2D[[All, All, 2]]];
    maxExtent = 1.05 Max[Abs@Join[xs, ys]];
    {{-maxExtent, maxExtent}, {-maxExtent, maxExtent}}
  ]
];

rightPanelAnnotations = {
  Inset[
    Style["(b)", 18, FontFamily -> "Times", Italic, Background -> White],
    Scaled[{0.5, 1.05}]
  ],
  Inset[
    Style[
      "\[Omega] = " <> ToString @ NumberForm[N[omega, 8], {Infinity, 5}],
      22, FontFamily -> "Times", Italic, Background -> White
    ],
    Scaled[{0.22, 0.93}]
  ],
  Inset[
    Style[
      "r = " <> ToString @ NumberForm[N[rSource/M, 8], {Infinity, 2}],
      22, FontFamily -> "Times", Italic, Background -> White
    ],
    Scaled[{0.22, 0.84}]
  ],
  Inset[
    Style[
      "\[Epsilon] = " <> epsTag,
      15, FontFamily -> "Times", Italic, Background -> White
    ],
    Scaled[{0.22, 0.77}]
  ]
};

rightPanelCore = ListLinePlot[
  allSegments2D,
  PlotStyle -> allStyles2D,
  PlotRange -> plotRange2D,
  AspectRatio -> 1,
  Axes -> False,
  Frame -> True,
  Background -> White,
  FrameStyle -> Directive[Black, AbsoluteThickness[1.0]],
  FrameTicksStyle -> Directive[Black, 14, FontFamily -> "Times"],
  LabelStyle -> Directive[Black, 15, FontFamily -> "Times"],
  BaseStyle -> Directive[Black, 13, FontFamily -> "Times"],
  ImageSize -> 520,
  ImagePadding -> {{62, 22}, {56, 34}},
  PlotRangePadding -> Scaled[0.02],
  Epilog -> rightPanelAnnotations,
  FrameLabel -> {
    Style["\[Alpha], [M]", 18, FontFamily -> "Times", Italic],
    Style["\[Beta], [M]", 18, FontFamily -> "Times", Italic]
  },
  PlotLabel -> Style["Observable image curves", 20, FontFamily -> "Times", Bold]
];

rightPanelLegend = If[
  legendRecords === {},
  Nothing,
  Placed[
    LineLegend[
      OrderStyle /@ legendRecords,
      OrderLabel /@ legendRecords,
      LabelStyle -> Directive[Black, 13, FontFamily -> "Times"],
      LegendLayout -> "Column",
      Spacings -> 0.85,
      LegendMarkerSize -> 34,
      LegendFunction -> (Framed[
        #,
        Background -> White,
        FrameStyle -> None,
        FrameMargins -> {{10, 10}, {8, 8}}
      ] &)
    ],
    Below
  ]
];

rightPanel = If[legendRecords === {}, rightPanelCore, Legended[rightPanelCore, rightPanelLegend]];

combinedFigure = GraphicsRow[
  {leftPanel, rightPanel},
  Spacings -> Scaled[0.03],
  ImageSize -> 1180
];

Sow[<|
  "omega" -> omega,
  "regime" -> CurrentRegimeLabel[omega],
  "rPhotonFormal" -> rPhoton[omega],
  "bPhotonFormal" -> If[PhysicalThesisRegimeQ[omega], bPhoton[omega], "not external"],
  "epsRadius" -> epsRadius,
  "epsTag" -> epsTag,
  "rLowerTurning" -> rLowerTurning,
  "sourceOrbitRadius" -> rSource,
  "observerRadius" -> rObs,
  "observerInclinationDeg" -> N[observerInclination/Degree, 8],
  "directPointCount" -> Length[directBranch],
  "turningPointCount" -> Length[turningBranch],
  "turningSampleCandidateCount" -> Length[turningR0Values],
  "ordersPresent2D" -> If[presentIndices === {}, {}, ("k = " <> ToString[# - 1] &) /@ presentIndices],
  "directInverseBranchCount" -> Length[directPhiInterpolations],
  "turningInverseBranchCount" -> Length[turningPhiInterpolations],
  "CombinedFigure" -> combinedFigure,
  "LeftPanel" -> leftPanel,
  "RightPanel" -> rightPanel,
  "DirectBranch" -> directBranch,
  "TurningBranch" -> turningBranch,
  "WindowTable" -> windowTable
|>]
,
{omegaCase, omegaList}
]
][[2, 1]];

KeyTake[#, {"omega", "regime", "CombinedFigure"}] & /@ imageFormationFigures





