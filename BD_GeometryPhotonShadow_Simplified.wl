(* ::Package:: *)

ClearAll["Global`*"];

cLight = 1.0;
M = 1.0;
GInfinity = 1.0;

omegaBranchMin = -3.0/2.0;
omegaCrit = -4.0/3.0;

omegaFullRange = {-1.50, 30.0};
omegaZoomRange = {-1.50, 8.0};
yRange = {0.0, 6.0};

Phi0OfOmega[omega_?NumericQ] := (2.0 omega + 4.0)/(2.0 omega + 3.0);
AOfOmega[omega_?NumericQ] := Sqrt[(2.0 omega + 4.0)/(2.0 omega + 3.0)];
BOfOmega[omega_?NumericQ] := -((omega + 1.0)/(omega + 2.0)) AOfOmega[omega];
EtaOfOmega[omega_?NumericQ] := M/AOfOmega[omega];

rSing[omega_?NumericQ] := 2.0 EtaOfOmega[omega];
XOf[r_?NumericQ, omega_?NumericQ] := 1.0 - rSing[omega]/r;

fMetric[r_?NumericQ, omega_?NumericQ] := XOf[r, omega]^AOfOmega[omega];
gMetric[r_?NumericQ, omega_?NumericQ] := XOf[r, omega]^BOfOmega[omega];
hMetric[r_?NumericQ, omega_?NumericQ] := r^2 XOf[r, omega]^(1.0 + BOfOmega[omega]);

PhiScalar[r_?NumericQ, omega_?NumericQ] :=
  Phi0OfOmega[omega] XOf[r, omega]^(-(AOfOmega[omega] + BOfOmega[omega])/2.0);

rPhotonFormal[omega_?NumericQ] := EtaOfOmega[omega] (1.0 + AOfOmega[omega] - BOfOmega[omega]);
bShadowFormal[omega_?NumericQ] := Module[{rph = rPhotonFormal[omega]},
  Sqrt[hMetric[rph, omega]/fMetric[rph, omega]]
];

rPhotonPhysical[omega_?NumericQ] := If[omega > omegaCrit, rPhotonFormal[omega], Indeterminate];
bShadowPhysical[omega_?NumericQ] := If[omega > omegaCrit, bShadowFormal[omega], Indeterminate];

rPhotonContinuation[omega_?NumericQ] := If[omegaBranchMin < omega < omegaCrit, rPhotonFormal[omega], Indeterminate];
bShadowContinuation[omega_?NumericQ] := If[omegaBranchMin < omega < omegaCrit, bShadowFormal[omega], Indeterminate];

rPhotonGR = 3.0 M;
bShadowGR = 3.0 Sqrt[3.0] M;

geometryStyle = {
  Directive[RGBColor[0.12, 0.36, 0.86], AbsoluteThickness[2.4]],
  Directive[RGBColor[0.88, 0.18, 0.18], AbsoluteThickness[2.4]],
  Directive[RGBColor[0.12, 0.36, 0.86], Dashed, AbsoluteThickness[1.5]],
  Directive[RGBColor[0.88, 0.18, 0.18], Dashed, AbsoluteThickness[1.5]]
};

criticalLine[xRange_] := {
  Directive[GrayLevel[0.35], Dashed, AbsoluteThickness[1.1]],
  Line[{{omegaCrit, yRange[[1]]}, {omegaCrit, yRange[[2]]}}],
  Text[
    Style["\[Omega] = -4/3", 12, FontFamily -> "Times", GrayLevel[0.35]],
    {omegaCrit + 0.18, yRange[[2]] - 0.25},
    {-1, 0}
  ]
};

geometryPlot[xRange_, title_] := Plot[
  {
    rPhotonPhysical[omega],
    bShadowPhysical[omega],
    rPhotonGR,
    bShadowGR
  },
  {omega, xRange[[1]], xRange[[2]]},
  PlotRange -> {xRange, yRange},
  PlotStyle -> geometryStyle,
  Frame -> True,
  Axes -> False,
  GridLines -> Automatic,
  GridLinesStyle -> Directive[GrayLevel[0.88], Dashed, AbsoluteThickness[0.45]],
  FrameStyle -> Directive[Black, AbsoluteThickness[1.0]],
  FrameTicksStyle -> Directive[Black, 12, FontFamily -> "Times"],
  LabelStyle -> Directive[Black, 13, FontFamily -> "Times"],
  BaseStyle -> Directive[Black, 12, FontFamily -> "Times"],
  ImageSize -> 520,
  ImagePadding -> {{62, 20}, {46, 20}},
  PlotPoints -> 80,
  MaxRecursion -> 5,
  PerformanceGoal -> "Quality",
  Epilog -> criticalLine[xRange],
  FrameLabel -> {
    Style["\[Omega]", 16, FontFamily -> "Times", Italic],
    Style["Scale [G_\[Infinity] M]", 16, FontFamily -> "Times"]
  },
  PlotLabel -> Style[title, 18, FontFamily -> "Times", Bold]
];

geometryLegend = LineLegend[
  geometryStyle,
  {
    "BD: r_ph(\[Omega])",
    "BD: b_sh(\[Omega])",
    "GR: r_ph = 3M",
    "GR: b_sh = 3\[Sqrt]3 M"
  },
  LabelStyle -> Directive[Black, 12, FontFamily -> "Times"],
  LegendLayout -> {"Row", 2},
  LegendMarkerSize -> 34
];

Legended[
  GraphicsRow[
    {
      geometryPlot[omegaFullRange, "Photon sphere and shadow scale"],
      geometryPlot[omegaZoomRange, "Near the critical regime"]
    },
    Spacings -> Scaled[0.06],
    ImageSize -> 1120
  ],
  Placed[geometryLegend, Below]
]
