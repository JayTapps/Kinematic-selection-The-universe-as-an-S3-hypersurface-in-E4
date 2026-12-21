# Kinematic Selection: the universe as an $S^3$ hypersurface in $E^4$

**J. Thrussell** (ORCID [0009-0004-7707-7871](https://orcid.org/0009-0004-7707-7871)). Archive concept DOI:
[10.5281/zenodo.21264118](https://doi.org/10.5281/zenodo.21264118). Website: [research.jtapps.co.uk](https://research.jtapps.co.uk).

Kinematic Selection (KS) rests on one postulate:

> Space is flat $E^4$ with no time in it; matter lies on its proper-time level sets, which are hypersurfaces of $E^4$
> (the leaf); Osterwalder–Schrader (OS) reconstruction is the only bridge to physics.

This repository is the public copy of the KS archive: the papers, each in its own folder with its verification scripts
and run log, inside the framework they come from: the master derivation, the status ledger, the open problems, the
record of failed ideas and the full test suite. It is updated automatically from the working archive. Every paper is
also deposited at Zenodo, and its DOI is in the table below and in its folder's README.

## Where to start

| file | what it is |
|---|---|
| [`PROGRAMME_SUMMARY_sep26.md`](PROGRAMME_SUMMARY_sep26.md) | the results by topic, and what standard physics assumes that KS derives |
| [`STATUS_LEDGER.md`](STATUS_LEDGER.md) | the status of every result, with its section and test |
| [`derivation/KS_complete_mathematical_derivation_v4.md`](derivation/KS_complete_mathematical_derivation_v4.md) | the master derivation, with every proof |
| [`derivation/KS_synthesis_sep26.md`](derivation/KS_synthesis_sep26.md) | the synthesis |
| [`OPEN_PROBLEMS.md`](OPEN_PROBLEMS.md) | the problems not yet solved, and the leads |
| [`RETRACTIONS_sep26.md`](RETRACTIONS_sep26.md) | the ideas that failed, recorded as they were made |
| [`TEST_INDEX_sep26.md`](TEST_INDEX_sep26.md) | where each test is and what it checks; the tests are in [`scripts/`](scripts) |
| [`INDEX_FOR_AI.md`](INDEX_FOR_AI.md) | one file with every paper's title, folder, DOI and abstract |
| [`lean/`](lean) | the Lean 4 statements, proofs and statement audit (`lean/AUDIT.md`) |
| [`rh/`](rh) | the Riemann hypothesis layer: the routes, the positivity tests and their scripts |
| [`software/`](software) | leafgeom, with its README |
| [`AI_DISCLOSURE.txt`](AI_DISCLOSURE.txt) | how AI tools were used |

Every script prints `[PASS]` or `[FAIL]` against its stated criteria and exits 0 only when all pass; run it with
`python3 -I <script>` from its own folder. Each paper folder's `RUN_LOG.txt` records its scripts' last run.

## The papers

Each folder holds the paper (`paper/<ID>.md` and its PDF), its verification scripts, their run log and a README.

| paper | title | Zenodo (concept DOI) |
|---|---|---|
| [MA](papers/maths/MA) | Riemannian three-manifolds as hypersurfaces of Euclidean four-space: the realizability operator, its symbol, and its linearisation at the round sphere | [10.5281/zenodo.23765514](https://doi.org/10.5281/zenodo.23765514) |
| [MB](papers/maths/MB) | Closed three-manifolds as hypersurfaces of Euclidean four-space: compactness, the homogeneous geometries, and total absolute curvature | [10.5281/zenodo.23805266](https://doi.org/10.5281/zenodo.23805266) |
| [M1](papers/maths/M1) | The Einstein volume of three-manifolds: topological floors, global variational bounds, chiral helicity, and the Gauss-map Skyrme bound | [10.5281/zenodo.25017108](https://doi.org/10.5281/zenodo.25017108) |
| [M2](papers/maths/M2) | The conformal Codazzi equation on three-dimensional space forms: Ferus potentials, triply orthogonal systems, and global rigidity | [10.5281/zenodo.25017110](https://doi.org/10.5281/zenodo.25017110) |
| [M3](papers/maths/M3) | The quermassintegral ladder of convex hypersurfaces in Euclidean four-space: exact Alexandrov–Fenchel deficits, the depressed Steiner cubic, and Noether conservation laws | [10.5281/zenodo.25017112](https://doi.org/10.5281/zenodo.25017112) |
| [M4](papers/maths/M4) | The linearised realizability operator at the round odd sphere is Branson's intertwiner: Cotton–York duality, $\zeta_{TT}^{(n)}(0) = \dim SO(n+1, 1)$, exact functional determinants, and spin-2/spin-0 trace duality | [10.5281/zenodo.25017114](https://doi.org/10.5281/zenodo.25017114) |
| [M5](papers/maths/M5) | The conformal Fisher ladder $d^2/(d+1)$: spherical Cauchy families, $d$-leg tripod extrema, spectral bathtub inequalities, and characterisations of dimension three | [10.5281/zenodo.25017116](https://doi.org/10.5281/zenodo.25017116) |
| [M6](papers/maths/M6) | Kubota's integral-geometric formulas on hypersurfaces of Euclidean four-space: exact projection constants, the signed non-convex extension, fold excesses, and intrinsic branch signs | [10.5281/zenodo.25017118](https://doi.org/10.5281/zenodo.25017118) |
| [M7](papers/maths/M7) | The total scalar curvature quermassintegral inequalities on non-convex hypersurfaces of Euclidean four-space | [10.5281/zenodo.25017120](https://doi.org/10.5281/zenodo.25017120) |
| [M8](papers/maths/M8) | Local geometry of the realizable set, variational stability of the Einstein volume, and the DeWitt cone on three-manifolds | [10.5281/zenodo.25017122](https://doi.org/10.5281/zenodo.25017122) |
| [M9](papers/maths/M9) | Three-manifolds as hypersurfaces of four-dimensional space forms: the shifted Einstein adjugate, unimodular Lie groups, and the eight Thurston geometries | [10.5281/zenodo.25017124](https://doi.org/10.5281/zenodo.25017124) |
| [M10](papers/maths/M10) | Degenerate and folded realizations in Euclidean four-space: nonnegative scalar curvature and 2-convexity, the chiral spinor Weitzenböck identity, 1-jet fold-seam recovery, and the $A_{2m-1}$ fold-birth hierarchy | [10.5281/zenodo.25017126](https://doi.org/10.5281/zenodo.25017126) |
| [R1](papers/physics/R1) | Szekeres's dipole function is a Doppler factor: the shells of a quasi-spherical Szekeres slice as observers in velocity space | [10.5281/zenodo.24322815](https://doi.org/10.5281/zenodo.24322815) |
| [R2](papers/physics/R2) | Clocks inside a star: the tilt of the Flamm embedding times the focusing of radial light | [10.5281/zenodo.24322811](https://doi.org/10.5281/zenodo.24322811) |
| [R3](papers/physics/R3) | Free fall around a slowly rotating star: the meridional drift at second order measures the departure from Kerr, and the frame-dragging weight is the inverse focusing of radial light | [10.5281/zenodo.24322819](https://doi.org/10.5281/zenodo.24322819) |
| [G1](papers/physics/G1) | Thermodynamics of a convex hypersurface in flat four-space: Steiner's chain as a first law, and Smarr's relation as the Alexandrov–Fenchel equality | [10.5281/zenodo.24322813](https://doi.org/10.5281/zenodo.24322813) |
| [S1](papers/physics/S1) | The round three-sphere in flat four-space: one operator fixes its Jacobi operator, Branson's conformal powers, the trace of the ambient free field and the Fisher metric of its conformal family | [10.5281/zenodo.24322817](https://doi.org/10.5281/zenodo.24322817) |
| [S2](papers/physics/S2) | What two round spheres share: the free field of flat four-space gives half a thermal partition function, whose three terms are Stefan–Boltzmann, the entropy of one sphere and the Casimir energy | [10.5281/zenodo.24322823](https://doi.org/10.5281/zenodo.24322823) |
| [S4](papers/physics/S4) | One logarithm in flat four-space: the biharmonic propagator on a round three-sphere is a log-correlated field, Dyson's circular ensemble, free fermions, Voiculescu's free entropy and Haldane's lowest Landau level | [10.5281/zenodo.24322825](https://doi.org/10.5281/zenodo.24322825) |
| [S5](papers/physics/S5) | Nodes, density and potential on a closed three-sphere: the Poisson equation of a closed universe as a collective field | [10.5281/zenodo.24322827](https://doi.org/10.5281/zenodo.24322827) |
| [Q1](papers/physics/Q1) | Bohm's quantum potential on an embedded hypersurface: one Jacobian, three consequences, and why a fold is not a node | [10.5281/zenodo.24322829](https://doi.org/10.5281/zenodo.24322829) |
| [W1](papers/physics/W1) | Induced gravity from one field and one wall: Newton's constant, the tension and the least stiffness on a stack of round three-spheres | [10.5281/zenodo.24322831](https://doi.org/10.5281/zenodo.24322831) |
| [W2](papers/physics/W2) | The Weyl curvature hypothesis from a wall: the first leaves of the universe have no shape to have | [10.5281/zenodo.24322841](https://doi.org/10.5281/zenodo.24322841) |
| [W3](papers/physics/W3) | No remnants: the end of evaporation at a causal ceiling, and what follows for cobordism, global symmetries and weak gravity | [10.5281/zenodo.24322843](https://doi.org/10.5281/zenodo.24322843) |
| [W4](papers/physics/W4) | Time from reconstruction: a timeless flat four-space, one advancing hypersurface, and the Lorentzian world it reconstructs | [10.5281/zenodo.24322833](https://doi.org/10.5281/zenodo.24322833) |
| [W5](papers/physics/W5) | A closed universe with a tension: what a flat four-space base excludes in cosmology, and where the data stand in November 2026 | [10.5281/zenodo.24322835](https://doi.org/10.5281/zenodo.24322835) |
| [W6](papers/physics/W6) | Censorship from a causal ceiling: no singularity forms, and the maximal density is visible only below one cutoff length | [10.5281/zenodo.24322839](https://doi.org/10.5281/zenodo.24322839) |
| [W7](papers/physics/W7) | The Einstein–Rosen bridge as one smooth leaf: one entropy, two saddles, and no pinch-off in a flat four-space base | [10.5281/zenodo.24322837](https://doi.org/10.5281/zenodo.24322837) |
| [W8](papers/physics/W8) | Collapse without spontaneous radiation: the conditional wavefunction on one leaf, the Diósi–Penrose energy as two lifts, and the quantum Jeans scale on a closed universe | [10.5281/zenodo.25023874](https://doi.org/10.5281/zenodo.25023874) |
| [G2](papers/physics/G2) | The price of a shared bit is the energy of a hypersurface: Euclidean tensor prices and the Steiner ladder in four dimensions | [10.5281/zenodo.25300589](https://doi.org/10.5281/zenodo.25300589) |
| [S6](papers/physics/S6) | One sphere in thirteen fields: Branson's operators, three involutions, and the coincidences of three dimensions in four | [10.5281/zenodo.25304500](https://doi.org/10.5281/zenodo.25304500) |

Earlier papers (2026, Papers I–XI and the first maths papers), superseded by these, are kept in `papers/physics/` and `papers/maths/` beside them, as in the Zenodo archive; `KS_supersession_manifest_sep26.md` maps them.

