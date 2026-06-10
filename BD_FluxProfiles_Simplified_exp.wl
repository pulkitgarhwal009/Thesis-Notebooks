(* ::Package:: *)

ClearAll["Global`*"];

scriptDirectory = If[
  StringQ[$InputFileName] && StringLength[$InputFileName] > 0,
  DirectoryName[$InputFileName],
  Directory[]
];
exportDirectory = FileNameJoin[{scriptDirectory, "outputs"}];
If[!DirectoryQ[exportDirectory], CreateDirectory[exportDirectory, CreateIntermediateDirectories -> True]];

M = 1.0;

omegaList = N[{-1.33332, -1, 0.0, 1.0, 3, 6.0}, 20];
referenceOmega = 0.0;

diskOuterRadius = 60.0;
plotUpperRadius = 60.0;
plotLowerY = 10^-8;
profileLowerCut = 10^-18;

integrationStep = 0.01;
diskInnerOffset = 10^-5;
fluxInnerOffset = 10^-5;
fluxNearInnerSamples = 70;
fluxNearInnerSpan = 0.40;

Phi0OfOmega[w_?NumericQ] := (2.0 w + 4.0)/(2.0 w + 3.0);
AOfOmega[w_?NumericQ] := Sqrt[(2.0 w + 4.0)/(2.0 w + 3.0)];
BOfOmega[w_?NumericQ] := -((w + 1.0)/(w + 2.0)) AOfOmega[w];
EtaOfOmega[w_?NumericQ] := M/AOfOmega[w];

rSingularity[w_?NumericQ] := 2.0 EtaOfOmega[w];
rPhotonSphere[w_?NumericQ] := EtaOfOmega[w] (1.0 + AOfOmega[w] - BOfOmega[w]);

XOf[r_?NumericQ, w_?NumericQ] := 1.0 - rSingularity[w]/r;
fMetric[r_?NumericQ, w_?NumericQ] := XOf[r, w]^AOfOmega[w];
gMetric[r_?NumericQ, w_?NumericQ] := XOf[r, w]^BOfOmega[w];
hMetric[r_?NumericQ, w_?NumericQ] := r^2 XOf[r, w]^(1.0 + BOfOmega[w]);

AdmissibleLowerBound[w_?NumericQ] := Max[rSingularity[w], rPhotonSphere[w]];
SubcriticalOmegaQ[w_?NumericQ] := -3.0/2.0 < N[w, 20] < -4.0/3.0;

finiteRealQ[x_] := Quiet @ Check[
  NumericQ[x] &&
    FreeQ[N[x], Complex] &&
    x =!= Indeterminate &&
    x =!= ComplexInfinity &&
    x =!= Infinity &&
    x =!= -Infinity,
  False
];

OmegaSq[r_?NumericQ, w_?NumericQ] :=
  (AOfOmega[w] EtaOfOmega[w] XOf[r, w]^(AOfOmega[w] - BOfOmega[w] - 1.0))/
    (r^2 (r + EtaOfOmega[w] (BOfOmega[w] - 1.0)));

Omega[r_?NumericQ, w_?NumericQ] := Sqrt[OmegaSq[r, w]];
OrbitDenominator[r_?NumericQ, w_?NumericQ] := fMetric[r, w] - OmegaSq[r, w] hMetric[r, w];
SpecificEnergy[r_?NumericQ, w_?NumericQ] := fMetric[r, w]/Sqrt[OrbitDenominator[r, w]];
SpecificAngularMomentum[r_?NumericQ, w_?NumericQ] :=
  Sqrt[OmegaSq[r, w]] hMetric[r, w]/Sqrt[OrbitDenominator[r, w]];

PhysicalCircularOrbitQ[r_?NumericQ, w_?NumericQ] := Module[{x, osq, den, lVal},
  x = Quiet @ Check[N[XOf[r, w], 30], Indeterminate];
  osq = Quiet @ Check[N[OmegaSq[r, w], 30], Indeterminate];
  den = Quiet @ Check[N[OrbitDenominator[r, w], 30], Indeterminate];
  lVal = Quiet @ Check[N[SpecificAngularMomentum[r, w], 30], Indeterminate];
  NumericQ[x] && NumericQ[osq] && NumericQ[den] && NumericQ[lVal] &&
    x > 0 && osq > 0 && den > 0 && lVal > 0
];

MetricFactorFGH[r_?NumericQ, w_?NumericQ] := Module[{val},
  val = Quiet @ Check[N[Sqrt[fMetric[r, w] gMetric[r, w] hMetric[r, w]], 30], Indeterminate];
  If[finiteRealQ[val] && val > 0, val, Indeterminate]
];

FixedLTimelikeEffectivePotential[rEval_?NumericQ, rOrbit_?NumericQ, w_?NumericQ] := Module[{l0, val},
  l0 = Quiet @ Check[N[SpecificAngularMomentum[rOrbit, w], 30], Indeterminate];
  If[!finiteRealQ[l0] || l0 <= 0, Return[Indeterminate]];
  val = Quiet @ Check[N[fMetric[rEval, w] (1.0 + l0^2/hMetric[rEval, w]), 30], Indeterminate];
  If[finiteRealQ[val], val, Indeterminate]
];

StabilitySecondDerivative[rOrbit_?NumericQ, w_?NumericQ] := Module[
  {delta, r1, r2, r3, v1, v2, v3, val},
  delta = Max[10^-4, 10^-4 rOrbit];
  r1 = rOrbit - delta;
  r2 = rOrbit;
  r3 = rOrbit + delta;
  If[r1 <= AdmissibleLowerBound[w] + 10^-6, Return[Indeterminate]];
  v1 = FixedLTimelikeEffectivePotential[r1, rOrbit, w];
  v2 = FixedLTimelikeEffectivePotential[r2, rOrbit, w];
  v3 = FixedLTimelikeEffectivePotential[r3, rOrbit, w];
  If[!finiteRealQ[v1] || !finiteRealQ[v2] || !finiteRealQ[v3], Return[Indeterminate]];
  val = (v1 - 2.0 v2 + v3)/(delta^2);
  If[finiteRealQ[val], val, Indeterminate]
];

StableCircularOrbitQ[r_?NumericQ, w_?NumericQ] := Module[{val},
  If[!PhysicalCircularOrbitQ[r, w], Return[False]];
  val = StabilitySecondDerivative[r, w];
  finiteRealQ[val] && val > 0
];

GetInnerEdgeFromMinimumL[w_?NumericQ, rSearchMax_: 40.0] := Module[
  {rMinLimit, fallback, grid, pairs},
  rMinLimit = N[AdmissibleLowerBound[w], 30];
  fallback = rMinLimit + 10^-3;
  grid = Subdivide[fallback, rSearchMax, 1000];
  pairs = Cases[
    Table[
      If[PhysicalCircularOrbitQ[r, w],
        Module[{lVal = Quiet @ Check[N[SpecificAngularMomentum[r, w], 30], Indeterminate]},
          If[finiteRealQ[lVal] && lVal > 0, {r, lVal}, Nothing]
        ],
        Nothing
      ],
      {r, grid}
    ],
    {_?NumericQ, _?NumericQ}
  ];
  If[pairs === {}, fallback, First[First[SortBy[pairs, Last]]]]
];

GetOuterStableBranchInnerEdge[w_?NumericQ, rSearchMax_: 40.0] := Module[
  {fallback, coarseGrid, stableRadii, coarseEdge, refineGrid, stableRefine},
  fallback = GetInnerEdgeFromMinimumL[w, rSearchMax];
  coarseGrid = Subdivide[fallback, rSearchMax, 1200];
  stableRadii = Select[coarseGrid, StableCircularOrbitQ[#, w] &];
  If[stableRadii === {}, Return[fallback]];
  coarseEdge = Min[stableRadii];
  refineGrid = Subdivide[
    Max[AdmissibleLowerBound[w] + 10^-3, coarseEdge - 0.3],
    Min[rSearchMax, coarseEdge + 0.3],
    800
  ];
  stableRefine = Select[refineGrid, StableCircularOrbitQ[#, w] &];
  If[stableRefine === {}, coarseEdge, Min[stableRefine]]
];

NearInnerDiskEdge[w_?NumericQ] := Module[{bound, stableEdge},
  bound = N[AdmissibleLowerBound[w], 30];
  If[
    SubcriticalOmegaQ[w],
    bound + diskInnerOffset,
    stableEdge = GetOuterStableBranchInnerEdge[w];
    If[finiteRealQ[stableEdge], stableEdge, bound + diskInnerOffset]
  ]
];

LogOffsetCluster[min_?NumericQ, max_?NumericQ, n_Integer?Positive] := Module[{lo, hi},
  If[min <= 0 || max <= min || n < 2, Return[{}]];
  lo = Log[min];
  hi = Log[max];
  Table[Exp[lo + (hi - lo) step/(n - 1)], {step, 0, n - 1}]
];

NearInnerRadiusGrid[rIn_?NumericQ, rUpper_?NumericQ] := Module[
  {nearMaxOffset, nearGrid, linearGrid},
  nearMaxOffset = Min[fluxNearInnerSpan, rUpper - rIn];
  nearGrid = rIn + LogOffsetCluster[fluxInnerOffset, nearMaxOffset, fluxNearInnerSamples];
  linearGrid = If[rIn + nearMaxOffset < rUpper, Range[rIn + nearMaxOffset, rUpper, integrationStep], {}];
  Sort[DeleteDuplicates[Select[Join[nearGrid, linearGrid, {rUpper}], rIn < # <= rUpper &], Abs[#1 - #2] < 10^-10 &]]
];

EmittedFluxProfile[w_?NumericQ] := Module[
  {
    rIn, rUpper, rGrid, orbitRows, rVals, eVals, lVals, oVals, mVals,
    lInterp, oInterp, dLVals, dOVals, elVals, intVals, cumulativeIntVals, fluxVals
  },
  rIn = NearInnerDiskEdge[w];
  If[!finiteRealQ[rIn], Return[{}]];
  rUpper = Max[diskOuterRadius + 0.5, rIn + 1.0];
  rGrid = NearInnerRadiusGrid[rIn, rUpper];

  orbitRows = Cases[
    Table[
      If[PhysicalCircularOrbitQ[r, w],
        Module[
          {
            eVal = Quiet @ Check[N[SpecificEnergy[r, w], 30], Indeterminate],
            lVal = Quiet @ Check[N[SpecificAngularMomentum[r, w], 30], Indeterminate],
            oVal = Quiet @ Check[N[Omega[r, w], 30], Indeterminate],
            mVal = MetricFactorFGH[r, w]
          },
          If[
            finiteRealQ[eVal] && finiteRealQ[lVal] && finiteRealQ[oVal] && finiteRealQ[mVal] &&
              eVal > 0 && lVal > 0 && oVal > 0 && mVal > 0,
            {r, eVal, lVal, oVal, mVal},
            Nothing
          ]
        ],
        Nothing
      ],
      {r, rGrid}
    ],
    {_?NumericQ, _?NumericQ, _?NumericQ, _?NumericQ, _?NumericQ}
  ];

  If[Length[orbitRows] < 5, Return[{}]];

  rVals = orbitRows[[All, 1]];
  eVals = orbitRows[[All, 2]];
  lVals = orbitRows[[All, 3]];
  oVals = orbitRows[[All, 4]];
  mVals = orbitRows[[All, 5]];

  lInterp = Interpolation[Transpose[{rVals, lVals}], InterpolationOrder -> 3];
  oInterp = Interpolation[Transpose[{rVals, oVals}], InterpolationOrder -> 3];
  dLVals = Quiet @ Check[lInterp' /@ rVals, ConstantArray[Indeterminate, Length[rVals]]];
  dOVals = Quiet @ Check[oInterp' /@ rVals, ConstantArray[Indeterminate, Length[rVals]]];
  elVals = eVals - oVals lVals;

  intVals = Table[
    If[finiteRealQ[elVals[[i]]] && finiteRealQ[dLVals[[i]]] && elVals[[i]] > 0,
      elVals[[i]] dLVals[[i]],
      Indeterminate
    ],
    {i, Length[rVals]}
  ];

  If[Count[intVals, _?finiteRealQ] < 5, Return[{}]];

  cumulativeIntVals = FoldList[
    Plus,
    0.0,
    Table[
      Module[{dr = rVals[[i + 1]] - rVals[[i]], v1 = intVals[[i]], v2 = intVals[[i + 1]]},
        If[finiteRealQ[v1] && finiteRealQ[v2], 0.5 dr (v1 + v2), 0.0]
      ],
      {i, 1, Length[rVals] - 1}
    ]
  ];

  fluxVals = Table[
    Module[{prefix},
      If[
        !finiteRealQ[mVals[[i]]] || !finiteRealQ[elVals[[i]]] ||
          !finiteRealQ[dOVals[[i]]] || !finiteRealQ[cumulativeIntVals[[i]]] ||
          elVals[[i]] <= 0 || mVals[[i]] <= 0,
        Indeterminate,
        prefix = -(1.0/(4.0 Pi mVals[[i]])) (dOVals[[i]]/(elVals[[i]]^2));
        If[finiteRealQ[prefix], prefix cumulativeIntVals[[i]], Indeterminate]
      ]
    ],
    {i, Length[rVals]}
  ];

  Cases[
    Transpose[{rVals, fluxVals}],
    {r_?NumericQ, flux_?NumericQ} /; finiteRealQ[flux] && flux > profileLowerCut :> {r, flux}
  ]
];

omegaColors = {
  RGBColor[0.95, 0.52, 0.02],
  RGBColor[0.55, 0.08, 0.08],
  RGBColor[0.10, 0.24, 0.88],
  RGBColor[0.60, 0.12, 0.66],
  GrayLevel[0.08],
  RGBColor[0.78, 0.10, 0.10]
};

rawCurves = Cases[
  Table[
    Module[
      {
        data = EmittedFluxProfile[w],
        cutoff = If[SubcriticalOmegaQ[w], rSingularity[w], NearInnerDiskEdge[w]]
      },
      If[
        Length[data] >= 2 && finiteRealQ[cutoff],
        {w, omegaColors[[i]], cutoff, Select[data, #[[1]] <= plotUpperRadius &]},
        Nothing
      ]
    ],
    {i, Length[omegaList]},
    {w, {omegaList[[i]]}}
  ],
  {w_?NumericQ, color_, cutoff_?NumericQ, data_List} /; Length[data] >= 2 :> {w, color, cutoff, data},
  Infinity
];

referenceCurve = SelectFirst[rawCurves, Chop[#[[1]] - referenceOmega, 10^-10] == 0 &];
If[MissingQ[referenceCurve], referenceCurve = First[rawCurves]];

referenceFluxMax = Max[referenceCurve[[4, All, 2]]];

fluxCurves = Table[
  {
    rawCurves[[i, 1]],
    rawCurves[[i, 2]],
    rawCurves[[i, 3]],
    rawCurves[[i, 4]] /. {r_, f_} :> {r, f/referenceFluxMax}
  },
  {i, Length[rawCurves]}
];

curveData = fluxCurves[[All, 4]];
curveStyles = Directive[#[[2]], AbsoluteThickness[2.35]] & /@ fluxCurves;
cutoffGridLines = Select[
  {#[[3]], Directive[#[[2]], AbsoluteThickness[0.85], Dashed, Opacity[0.65]]} & /@ fluxCurves,
  0 <= #[[1]] <= plotUpperRadius &
];
yMaxPlot = 1.08 Max[Flatten[curveData[[All, All, 2]]]];

fluxLegend = Placed[
  LineLegend[
    curveStyles,
    Table[Row[{"\[Omega] = ", NumberForm[fluxCurves[[i, 1]], {Infinity, 3}]}], {i, Length[fluxCurves]}],
    LabelStyle -> Directive[Black, 12, FontFamily -> "Times"],
    LegendLayout -> "Column",
    LegendFunction -> (Framed[#, Background -> White, FrameStyle -> None, FrameMargins -> Tiny] &)
  ],
  Right
];

finout = ListLinePlot[
  curveData,
  PlotStyle -> curveStyles,
  PlotLegends -> fluxLegend,
  ScalingFunctions -> {"Linear", "Log"},
  PlotRange -> {{0, plotUpperRadius}, {plotLowerY, yMaxPlot}},
  Frame -> True,
  Axes -> False,
  FrameStyle -> Directive[Black, AbsoluteThickness[1.0]],
  FrameTicksStyle -> Directive[Black, 15, FontFamily -> "Times"],
  GridLines -> {cutoffGridLines, Table[10.^n, {n, -8, 8}]},
  GridLinesStyle -> Directive[GrayLevel[0.86], Dashed],
  FrameLabel -> {
    Style["r, [G_\[Infinity] M]", 20, FontFamily -> "Times", Italic],
    Style["F/F_ref,max", 20, FontFamily -> "Times", Italic]
  },
  BaseStyle -> Directive[Black, 13, FontFamily -> "Times"],
  AspectRatio -> 0.75,
  ImageSize -> 980,
  ImagePadding -> {{92, 20}, {70, 20}},
  Epilog -> {
    Inset[
      Style[
        Row[{
          "\[Omega]_ref = ",
          NumberForm[referenceCurve[[1]], {Infinity, 5}],
          ", F_ref,max = ",
          NumberForm[referenceFluxMax, {Infinity, 5}]
        }],
        12,
        FontFamily -> "Times",
        Background -> White
      ],
      Scaled[{0.54, 0.95}]
    ],
    Inset[
      Style[
        "dashed vertical lines: r_in for \[Omega] > -4/3; 2\[Eta] for formal subcritical curves",
        11,
        FontFamily -> "Times",
        Background -> White
      ],
      Scaled[{0.30, 0.08}]
    ]
  }
]

Export[FileNameJoin[{exportDirectory, "fluxplot.png"}], finout, ImageResolution -> 600]



