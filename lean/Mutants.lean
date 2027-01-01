import Mutants.MATheoremA5Sig
import Mutants.MALemma41
import Mutants.MATheoremB
import Mutants.MACor42
import Mutants.MATheoremC23
import Mutants.MAProp71
import Mutants.MALemma73
import Mutants.MAProp76
import Mutants.MATheorem78
import Mutants.MAProp81
import Mutants.MAProp82
import Mutants.MATheorem86
import Mutants.MATheorem91
import Mutants.MACor92
import Mutants.MAProp93
import Mutants.MBProp515
import Mutants.MBProp518
import Mutants.MBCor520a
import Mutants.MBTheorem32
import Mutants.MBProp81
import Mutants.MBHomogeneousTable
import Mutants.MBExample49
import Mutants.MBExample411
import Mutants.MBBianchiIX
import Mutants.MBExample54
import Mutants.MBExample62
import Mutants.MBTheorem520
import Mutants.MBProp521
import Mutants.MBTheorem64
import Mutants.ZetaCeiling
import Mutants.LastBit
import Mutants.TensionAlgebra
import Mutants.ConformalFisherLadder
import Mutants.S3ScalarHarmonics
import Mutants.S3TTHarmonics
import Mutants.S3Volume
import Mutants.ZetaTTZero

/-
Root module for the mutation suite (`Mutants/<Name>.lean`).

Per `LEAN_PLAN.md`, every hypothesis dropped, inequality reversed, or constant perturbed
produces a mutant proved false (or counterexampled) in Lean, confirming statement sharpness.
True drop-mutants noted by C-03 (Lemma 4.1(2a) `hK`; Prop 8.1(1) `hMs`, `hdMs`; `det K ≠ 0`
in Theorem B and Cor 4.2) are documented in the corresponding mutant modules.
-/
