/-
Root module for the Kinematic Selection (KS) Lean 4 formalisation.

Per `working docs/current/ai_system_24nov26/LEAN_PLAN.md`:
- Claude and Gemini write Challenge statements and sketches; Leanstral 1.5 closes `sorry`s in Colab jobs (`lab/jobs/lean_loop.py`).
- Every proved module under `KS/` is imported here once it passes `static_check.py`,
  `lake comparator`, `Audit.lean` (`#print axioms`), `lake check` / `leanchecker`, and `Mutants/`.
-/
import KS.Defs
