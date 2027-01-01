import Challenge.MAAdjugate
import Challenge.MAAdjugateDiff
import Challenge.MATheoremA1
import Challenge.MATheoremA2
import Challenge.MATheoremA3
import Challenge.MATheoremA5
import Challenge.MATheoremA5Sig
import Challenge.MALemma41
import Challenge.MATheoremB
import Challenge.MACor42
import Challenge.MATheoremC23
import Challenge.MAProp71
import Challenge.MALemma73
import Challenge.MAProp76
import Challenge.MATheorem78
import Challenge.MAProp81
import Challenge.MAProp82
import Challenge.MATheorem86
import Challenge.MATheorem91
import Challenge.MACor92
import Challenge.MAProp93
import Challenge.MBProp515
import Challenge.MBProp518
import Challenge.MBCor520a
import Challenge.MBTheorem32
import Challenge.MBProp81
import Challenge.MBHomogeneousTable
import Challenge.MBExample49
import Challenge.MBExample411
import Challenge.MBBianchiIX
import Challenge.MBExample54
import Challenge.MBExample62
import Challenge.MBTheorem520
import Challenge.MBProp521
import Challenge.MBTheorem64
import Challenge.ZetaCeiling
import Challenge.LastBit
import Challenge.TensionAlgebra
import Challenge.ConformalFisherLadder
import Challenge.S3ScalarHarmonics
import Challenge.S3TTHarmonics
import Challenge.S3Volume
import Challenge.ZetaTTZero
import KS.MB.FoldBirth

/-
Root module for standalone headline challenge statements (`Challenge/<Name>.lean`).

Each challenge file imports only Mathlib (and audited `KS/Defs/*.lean` where needed),
states the headline theorem standalone with a docstring quoting canon, includes a vacuity
instance example, and ends in `sorry` for `lake comparator` checking against `KS/`.
-/
