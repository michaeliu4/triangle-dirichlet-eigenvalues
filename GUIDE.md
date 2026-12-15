# Guide to the local proof and its arithmetic

The main paper defines `R=lambda_2/lambda_1` and `S=lambda_3/lambda_1`, with levels counted with multiplicity. All local assertions concern genuine Dirichlet eigenvalues, after the analytic residual and omitted-mode transfer. The determinant signs in different coordinates are reconciled in the main paper and [INNER-ORIENTATION-LEDGER.md](analytic/INNER-ORIENTATION-LEDGER.md). Charts are closed parameter regions; overlap and strict margins handle their interfaces. A sign is never inferred merely by joining injective subsets.

## Inner disk: checks 1–19

Read the ledger first: §1 gives the chart changes, §2 identifies the actual eigenvalue indices without an older radial theorem, §3 proves continuous geometric coverage through cometric radius .962, and §4 supplies the equilateral compression estimates. The following names are the exact `run.py --check NAME` arguments, without `.py`.

| Checks | Detailed argument in analytic/ |
|---|---|
| 1–2: `triangle_inner_compressions`, `triangle_angular_030_replay_v3_optional` | INNER-ORIENTATION-LEDGER; ANGULAR-INVERSE-THREE-TENTHS; ANGULAR-030-OPTIONAL-ADDENDUM. The moment conventions are in the excerpt RADIAL-LOG-GAP-POINT-30. |
| 3–4: `triangle_tall_sector`, `triangle_broad_sector` | TALL-INTERIOR-SECTOR-INJECTIVITY; BOTH-INNER-SECTORS-INJECTIVITY. Only the pointwise signs and local level separation enter. |
| 5–6: `triangle_tall_cluster`, `triangle_tall_tilted` | TALL-CLUSTER-THROUGH-CROSSING; TALL-TILTED-SECTOR-CONTINUATION. Paired cluster differentiation permits the wall crossing without assuming differentiability of the ordered crossing levels there. |
| 7–10: `triangle_tall_eight_fifths`, `triangle_tall_three_halves`, `triangle_tall_seven_fifths`, `triangle_tall_jacobi_barrier` | TALL-EIGHT-FIFTHS-CONTINUATION; TALL-THREE-HALVES-CONTINUATION; TALL-SEVEN-FIFTHS-DUFFY; TALL-JACOBI-FOURTH-LEVEL-BARRIER. The final chart needs both the fourth-level barrier and the odd-sector bound. |
| 11–13: `triangle_broad_sector_extension`, `triangle_trans_seam`, `triangle_broad_tilted` | BROAD-INTERIOR-SECTOR-EXTENSION; TRANS-SEAM-INJECTIVITY-BRIDGE §§2–3; GLOBAL-UNIQUENESS-SEVEN-FOURTHS. Use the tilted sector's local inequality, not its historical global cutoff. |
| 14–19: `triangle_duffy_broad_schur`, `triangle_duffy_broad`, `triangle_duffy_three_halves_schur`, `triangle_duffy_three_halves`, `triangle_duffy_seven_fifths`, `triangle_broad_jacobi_barrier` | BROAD-EIGHT-FIFTHS-DUFFY; BROAD-THREE-HALVES-DUFFY; BROAD-SEVEN-FIFTHS-DUFFY; BROAD-JACOBI-FOURTH-LEVEL-BARRIER. Both Schur checks and the final fourth-level barrier are required. |

The angular generator prints norm bounds but does not itself compare every row with the prose table. `scalar/inner-angular-output-check.py LOG` does that comparison: all 78 norm components and all nine scalar intervals must pass. `scalar/close-links.py LOG` also tests deliberate missing, duplicated and oversized rows, and verifies the short additional scalar links used in the assembly. The full launcher applies these comparisons to the newly generated log, not just the supplied reference output.

## Comparable arms: checks 20–23

| Check | Detailed argument in analytic/ |
|---|---|
| 20: `triangle_welded_finite_slab` | WELDED-COMPARABLE-ARM-SLAB. The exact two-space form is also given in the excerpt WELDED-ARM-ABSOLUTE-ORDER; the graded natural-seam flux in BROAD-WALL-FINITE-WELDED-EXTENSION §3. |
| 21: `triangle_welded_one_ninth` | WELDED-ONE-NINTH-SLAB, together with the standalone two-speed fourth-level comparison largeropening-self-contained and its scalar check. |
| 22: `thin_arm_orientation` | FINITE-THIN-ARM-ORIENTATION; PHYSICAL-THIN-WEDGE-GAPS for physical strip coordinates and spectral isolation. |
| 23: `thin_arm_extended` | WIDER-THIN-ARM-ORIENTATION, with the preceding thin-arm definitions and norming proof. |

The two thin programs load `witnesses/thin_arm_orientation.npz` and `witnesses/thin_arm_extended.npz`, respectively. The tensor `U` contains exact numerators with denominator `2^50`. The loader checks file and source hashes before replacing only the proposal function. All operator, residual, scalar, grid and C++ acceptance tests still run. The raw 39-integer C++ results are captured in the fresh output directory and compared against all 75 required finite input constants by `replay-check-thin-constants.py` (39 for the first wedge and 36 for the extended wedge). The six exact norming-factor checks are in `replay-norming-factors.py`. Those finite comparisons do not replace the differentiated residual and eigenfunction transfer in the notes.

## Larger fixed-apex charts: checks 24–26

| Check | Detailed argument in analytic/ |
|---|---|
| 24: `triangle_fixed_tip_quarters` | FIXED-TIP-QUARTERS-ORIENTATION. |
| 25: `triangle_fixed_tip_fifths` | CENTRAL-FIXED-TIP-FIFTHS-ORIENTATION §§1–3. |
| 26: `triangle_fixed_tip_fifteen` | GLOBAL-UNIQUENESS-23-20 §1 (excerpt) and CENTRAL-FIFTEEN-SECTOR-GAP. |

The two-speed comparison used in the first two charts is supplied in largeropening-self-contained. Its Airy phase constants, including the extra constants needed in the auxiliary arguments, are proved in largeropening-self-contained-airy-extras and checked by `scalar/largeropening-self-contained-check.py`. Only these local comparisons are required; the former global ratio-cutoff assembly is omitted.

## Narrow caps: checks 27–30

| Check | Detailed argument in analytic/ |
|---|---|
| 27: `triangle_central_cap` | CENTRAL-CENTERED-CAP-CURVATURE; SMALL-FIXED-TIP-DIRICHLET-CAP; SMALL-FIXED-TIP-APPELL-SAMPLES; CENTRAL-LOG-CAP-TANGENT-GAP. C++ cofile: triangle_central_cap.cpp. |
| 28: `triangle_central_curvature` | CENTRAL-MIDDLE-SLOPE-CURVATURE, including the antisymmetric-square gap. C++ cofile: thin_pointed_curvature.cpp. |
| 29: `thin_pointed_family` | POINTED-FINITE-SLOPE-FAMILY including its appendix; POINTED-CAP-ENERGY-WINDOW; the moving-sine projection in POINTED-VIRTUAL-CAP-JET; square extension bounds in POINTED-RATIO-COVERAGE-MAP. C++ cofile: thin_pointed_family.cpp. Run all eleven parameter boxes in the program. |
| 30: `triangle_frozen_sector` | POINTED-FROZEN-SECTOR-TAIL §§1–7, with the preceding sample window and appendix; POINTED-OPPOSITE-SECTOR-TRIAL; THIN-TWO-CONE-LIOUVILLE; POINTED-FINITE-AFFINE-SUPPORT; initial Airy derivative bounds in THIN-AIRY-LOG-CONE. |

For checks 28–29, the virtual-zero-free sample identities are in thin_compact_outer_cap §4. FINITE-POINTED-CAP-CURVATURE supplies the underlying infinite edge Gram, scalar pressure integral and exact arithmetic conventions, but its older stand-alone parameter test is not a separate required check. The middle and finite-slope programs execute the needed current windows. POINTED-FIRST-CAP-CORRECTION provides the coefficient identities cited by the scalar support note. The frozen-sector proof includes the high-trace inverse and pressure/dual-norm comparisons; positivity before eliminating high channels and nonzero first trace must be checked at each actual sample. Its small parameter range is `0<k<=.04`; no larger-parameter extension is used.

## Exact scalar checks for the classification

The main paper's rational comparisons are `simpler_tall.py`, `tangent.py` and `opening_tall.py`. They are separate from the 30 regional programs. `close-links.py` additionally verifies the Airy lower constants, the sum of both terms in the pointed appendix, the broad-chain range and the fixed-apex coordinate ceilings. All must run with assertions enabled. Printed decimal diagnostics are not used as acceptance predicates.

The Duffy broad witness consists of three files holding signed-integer `p`, `q`, `a` power arrays with denominator `2^52`. The loader reconstructs exact Ball centers with zero radius. It then executes every remaining Ball, residual, derivative, level and determinant check. The metadata records shape and basis count. The reference thin-kernel outputs and angular log are included solely for quick inspection and table comparison; new runs can and should produce their own outputs.

## Reference conventions and scope

The analytic notes use local coordinates and historical short titles. “Radial tangent note, revision 2” refers here only to the explicit equilateral mode/moment excerpt RADIAL-LOG-GAP-POINT-30. “Welded arm note” means the two-space-form excerpt WELDED-ARM-ABSOLUTE-ORDER. “Welded wall extension” means its graded-flux excerpt BROAD-WALL-FINITE-WELDED-EXTENSION. “Two-speed Airy comparison” means largeropening-self-contained. “Tilted pointed proof” or “thin_pointed_curvature” means FINITE-POINTED-CAP-CURVATURE, whose all-mode kernels are used in the current cap programs. The original program names are retained in GUIDE.md even where an old prose alias has been corrected.

Statements about global radial order, fixed-ratio ray graphs, earlier spectral cutoffs, stability or other index triples in these local notes are contextual and are not inputs to the classification. Only the local estimates identified above are used. The main paper provides the continuous regional cover, coordinate Jacobians, direct wall parity and global winding argument. Four older global replay programs are therefore omitted: compact radial, acute-tail radial, and the two tall-wall radial programs. No required local determinant, spectral labeling, omitted-mode estimate or finite arithmetic check is omitted.

Some unchanged source headers retain earlier descriptive aliases: `triangle_angular_030.md` means ANGULAR-INVERSE-THREE-TENTHS with ANGULAR-030-OPTIONAL-ADDENDUM; `thin_arm_orientation.md` means FINITE-THIN-ARM-ORIENTATION. A header mentioning `thin_pointed_curvature.py` identifies the kernel ancestry: its needed C++ source is included and the current executable is triangle_central_curvature or thin_pointed_family. The prefix ancestry `triangle_angular_030_replay_v3.py` in the compression script refers to the included triangle_angular_030_replay_v3_optional implementation; it is not loaded at runtime. No alias requires an additional executable.
