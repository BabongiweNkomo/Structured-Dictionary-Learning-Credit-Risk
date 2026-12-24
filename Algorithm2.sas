/*
===============================================================================
 BWIR 671/672 - SECTION 4.6 - ALGORITHM 2 (ALLOUCHE ET AL. 2024), COMPLETE
 File   : Algorithm2_INTEGRATED_v4_6.sas
 Build  : A2-v4.6-INT-20261109
 v4.6   : INTEGRATION of the validated A2-SIMPLE-v5 solver fixes into the full
          Algorithm 2 program (lineage v4.0 -> v4.1 ... v4.5 -> v4.6; see the
          change blocks below and Algorithm2_v4_6_MERGE_MAP.md).
          NOT YET EXECUTED IN SAS.
 v4.5   : the dictionary QPs are solved by an interior-point method written
          in SAS/IML (DSOLVER=IPM, default) instead of NLPQUA - see N5-N8.
 v4.4.1 : identical to v4.4 except the defaults RUNMODE=GRID and
          GRIDLAMBDA=TABLE1_63 (all 63 cells K=2..10 x lambda in
          {0.01,0.1,0.5,1,3,5,10}). v4.4 GRIDSMOKE passed in SAS on
          2026-11-08 (K=3, lambda=0.1: objective 11.132223, RawL 85.3637,
          regression check MATCH).
 Status : NOT YET EXECUTED IN SAS. v4.2 GRIDSMOKE was submitted on 2026-11-08
          and did not run (defect M1 below); v4.1 never run. The embedded Algorithm 1 equals the
          paper-literal Algorithm 1 validated in SAS on 2026-11-08
          (Algorithm1_Allouche_Exact_Final_v1.sas: objective 11.132223 after
          500 iterations, w 0.9739/0.9345/0.9434). v4.0 BASELINE executed in
          SAS 2026-11-08 (lecturer order, 90 rows: 447 it., L 84.365295).
          Earlier parents executed in SAS:
          v3.1/v3.2 BASELINE (447 it., objective 11.010632, L 84.363765,
          regression MATCH); v3.3 GRID (54/54 attempted, 12 valid, 24 NLPQUA
          failures, 18 PROC IML stops with SYSERR=9999).
          Parent v3.3 (SHA-256 99e9eb6a...) was executed in SAS on
          2026-11-08 (GRID, one session): 54/54 cells attempted, 12 valid,
          24 NLPQUA failures (reason 1), 18 PROC IML stops with SYSERR=9999
          (reason 9). An earlier v3.3 attempt with two overlapping sessions
          writing to one folder produced duplicate rows (see v3.4 L1).
          Parent v3.2 (SHA-256 d05be9ce...) was executed in SAS: BASELINE
          passed (MATCH); the GRID run recorded ConfigIDs 1-9 (8 valid,
          ConfigID 7 NLPQUA rc=-8) and its PROC IML step ended during
          ConfigID 10 without an ERROR or WARNING (see v3.3 changes F1-F3).
          Parent v3.1 (SHA-256 681c5761...) WAS executed in SAS in BASELINE/TOL
          mode on 2026-11-07: 447 iterations, objective 11.010632, RawL
          84.363765, regression check MATCH. v3.0 also executed (same values).
 Target : SAS 9.4 M3 with SAS/IML, run from SAS Enterprise Guide 7.1.
 Parent : Algorithm2_TEST5_v2_4_FINAL_EXECUTED.sas
          (SHA-256 094eaeabc018d612da74559f04558e157f5d7847f83f141f7252e9af444828fc).
          The parent file and the original Algorithm One file are NOT modified.

 WHAT THIS PROGRAM DOES (paper: Allouche et al. 2024, Computational Statistics
 39(6), 3431-3456; Algorithm 1 on p.3442, Algorithm 2 on p.3444)

   Algorithm 2, line 1  (D, A_train, w_train) <- DL(P_train, K, lambda, N)
        Algorithm 1 (dictionary learning) fitted to the first T = 154 columns.
        The constraint construction, quadratic subproblems, update order
        (A -> D -> w), Remark 1 w estimator, initialisation and solver
        settings are copied VERBATIM from v2.4 (sections S4-S6 below).

   Algorithm 2, line 2  A_test <- Proj_D(P_test)
        Unconstrained ORTHOGONAL projection of each of the 38 test columns
        onto span(D):  A_test = (D'D)^(-1) D' P_test.  NOT the non-negative
        projection used for the Section 4.5 reconstruction RMSE.

   Algorithm 2, line 3  for k = 1..K:
        mu_k     = mean(alpha_k^train) * (1 - w_k)
        sigma2_k = Var(alpha_k^train) * (1 - w_k^2)       [Var divisor T]
        ell_k    = - sum_{t=1}^{T_test-1} (A_test[k,t+1] - mu_k
                                            - w_k*A_test[k,t])^2 / (2 sigma2_k)
                   - (T_test-1) * log(sigma_k)
   Algorithm 2, line 4  L = (1/K) sum_k ell_k

   SIGN CONVENTION: RawL is the log-likelihood form printed in Algorithm 2
   (larger is better; Table 1 of the paper reports this value, e.g. 98.7 for
   K=3, lambda=0.1). MinusL = -RawL is the negative log-likelihood returned
   by the authors' published code; the paper's prose "smallest criterion"
   refers to that quantity. Nothing in this program is selected on L.

 v3.1 ADDS THE PAPER'S HYPERPARAMETER GRID (p.3443-3444, Table 1)
   RUNMODE=GRID       K in {2,...,10} x lambda in {0.01, 0.1, 1, 3, 5, 10}
                      = 54 cells, each fitted with exactly N = 500 outer
                      iterations (Algorithm 2 line 1). STOPRULE/FIXEDN are
                      forced to FIXED/500 in this mode.
   RUNMODE=GRIDSMOKE  the single grid cell K=3, lambda=0.1 through the same
                      grid code path (fixed N = 500); run this first.
   Seed policy (grid): every cell re-initialises the random stream with
   base seed 20261029 (CALL RANDSEED(seed,1)) and starts from fresh D, A, w.
   For K = 3 this is the same starting point as the BASELINE run.
   Criterion: RawL = L (larger is better); MinusL = -L. Cells are ranked by
   RawL among valid cells only; every cell, valid or not, is reported.

 RUN MODES (set in the EDIT HERE block)
   RUNMODE=BASELINE (default)  one fit: K=3, lambda=0.1, seed 20261029.
   RUNMODE=TEST5               optional start-sensitivity diagnostic: the
                               five v2.4 seeds 20261029 20261107 20261108
                               20261109 20261110, in that order, unchanged.
   STOPRULE=TOL (default)      relative objective change < 1e-5, cap 2,000
                               outer iterations (v2.4 rule; reproduces the
                               Section 4.4 baseline, 447 iterations).
   STOPRULE=FIXED              paper-faithful N = 500 outer iterations with
                               no early stop. This is a NEW experiment: its
                               numbers will differ from the baseline.
   RUNMODE=GRID / GRIDSMOKE    see above (added in v3.1).

 v4.6 CHANGES RELATIVE TO v4.5 (integration of A2-SIMPLE-v1..v5, 2026-11-09;
 v4.5 itself was never executed)
   I1  DEFECT FIX (sign): v4.5 called A2DQP with q = +P_k*a_k`. For the
       objective 0.5*s*||x||^2 + q'x the NLPQUA problem (Hessian 2*s*I,
       linear term -2*P_k*a_k`) requires q = -P_k*a_k`. Found when the
       simplified program (same module) gave objective 984 for K=2 in SAS.
   I2  A2DQP robustness (as in A2-SIMPLE-v3..v5, which completed 8 of 9
       cells in SAS with values identical to the Python reference):
       relative diagonal regularisation REG x diag of the normal matrix;
       stop when primal and dual residuals < 1e-10 and relative gap < 1e-12
       (or < 1e-8 and < 1e-14); at most 100 IPM iterations; safe stop if the
       scaling matrix overflows; final residuals returned to the caller.
   I3  If A2DQP does not converge, the atom keeps its current value when
       that value is feasible (cannot increase the objective; counted as
       IPMKeep); otherwise the cell stops (rc=-91, ReasonCode 1).
   I4  Coding Hessian symmetrised, (H+H`)/2, before NLPQUA (SAS v4 run of
       the simplified program: "Hessian matrix is not sufficient symmetric").
   I5  Driver retry (GRIDSMOKE/GRID): with DSOLVER=IPM a cell whose PROC IML
       step ends early is re-run with the next value of REGLIST (default
       1e-8 1e-10 1e-6); with DSOLVER=NLPQUA the v4.4 constraint-layout retry
       is kept. Every attempt is written to DL46_A2_GridAttempts with
       Attempt, RegUsed and EconRowsUsed.
   I6  New checkpoint table DL46_A2_SolverDiag (one row per recorded run):
       Attempt, RegUsed, IPM calls, not-converged solves, kept atoms, largest
       final primal residual, dual residual and relative gap, largest IPM
       iteration count, zero-coding events. Existing table schemas unchanged.
   I7  Selection report: besides the paper rule (largest L among VALID
       cells, DL46_A2_GridSelected, unchanged), DL46_A2_GridSelectedConv
       gives the largest L among valid cells whose objective also reached
       the relative-change tolerance 1e-5 (TolIter not missing), and the
       report prints Status, Converged, TolIter, Valid and the solver
       diagnostics for every cell.
   I8  Output folders A2_V46_...; guard checks A2_V46_.
   UNCHANGED: Algorithm 1 mathematics; A1ORDER (DAW default, ADW option);
   WMETHOD (EQ8 default, REMARK1 option); data split; seed policy;
   projection; variance divisor; likelihood; validity rules; ranking.

 v4.5 CHANGES RELATIVE TO v4.4.1 (after the v4.4.1 GRID run of 2026-11-08:
 23 of 63 cells recorded, 11 valid; NLPQUA rc=-5 in cells 12, 13, 23; the
 PROC IML step ended (SYSERR 9999) in cells 15-22 with BOTH constraint
 layouts; in cell 24 SAS reported "Read Access Violation IML" inside the
 NLP library (sasinlp), which also ended the macro driver, so cells 25-63
 were never attempted. All failures were in DICTIONARY updates; coding
 updates never failed.)
   N5  DSOLVER=IPM (default): each dictionary subproblem (paper Eq. 10-12)
       min ||a||^2 ||d||^2 - 2 (P_k a)'d  s.t.  vec^-1(d) in M^S n M^E
       is solved by a primal-dual interior-point method (Mehrotra
       predictor-corrector) written in SAS/IML (module A2DQP). It uses only
       matrix algebra (SOLVE), so it cannot trigger the NLP-library crash.
       The QP is strictly convex, so its solution is unique and does not
       depend on the solver; Allouche et al. (2024) also use an
       interior-point method. Stopping: relative primal and dual residuals
       and relative duality gap below 1e-12 (at most 200 iterations; if not
       met the cell stops with rc=-91). The 9 redundant jj=1 rows are not
       passed to the IPM (same feasible set). Coding updates still use
       NLPQUA (bounds only), unchanged. DSOLVER=NLPQUA restores v4.4.1.
       Independent check (Python, same algorithm): K=3, lambda=0.1 gives
       objective 11.132223 and L=85.3637, identical to the SAS NLPQUA run;
       K=4 and K=5 (lambda 0.01, 0.1) reproduce the quadprog references.
   N6  If ||a_k||^2 = 0 (atom k unused in the whole training block), its
       dictionary subproblem has no unique solution; the atom is kept
       unchanged (marker A2ZEROCODING in the log). Before v4.5 this case
       stopped the cell or was passed to NLPQUA with a zero Hessian.
   N7  Python references (GridSpec PyRef*) recomputed with the IPM path for
       the EQ8 profile. For K >= 6 the quadprog and IPM paths can reach
       different local minima of the non-convex problem.
   N8  Output folders A2_V45_..._IPM; guard checks A2_V45_.

 v4.4 CHANGES RELATIVE TO v4.3 (after the v4.3 GRIDSMOKE run of 2026-11-08,
 which recorded the single cell K=3, lambda=0.1 as ReasonCode 9 after 0.66 s
 with SYSERR=SYSCC=9999)
   N1  Default ECONROWS=99. The frozen Algorithm 1 program, which ran in SAS
       and was validated (objective 11.132223), uses the 99-row constraint
       layout with the D -> A -> w order and Equation (8). v4.3 ran the same
       order with the 90-row layout, a combination that had never executed
       in SAS; the step ended after 0.66 s, i.e. during the first dictionary
       updates, with SYSERR 9999 (the code NLPQUA failures produced in the
       v3.3 grid). Both layouts define the same feasible set (the 9 extra
       rows follow from the row sums), so the QP solutions are the same.
       This is a diagnosis from the SAS output, not a confirmed cause.
   N2  ECONRETRY=1 (default): in GRIDSMOKE/GRID, if a cell's PROC IML step
       ends before the cell is recorded, the cell is attempted once more
       with the other constraint layout (99 <-> 90). Both attempts are
       written to DL46_A2_GridAttempts with the layout used (EconRowsUsed);
       DL46_A2_Grid holds the attempt that was recorded.
   N3  Error text: v4.3 copied SYSERRORTEXT into ErrText whenever SYSCC > 4,
       but SAS does not reset SYSERRORTEXT between steps, so the text could
       belong to an EARLIER step or submission (the "180-322" text shown for
       the v4.3 cell is very likely the error left by the failed v4.2
       submission in the same session). ErrText now holds only text that
       changed during the cell's step; otherwise it says so.
   N4  Output folders A2_V44_...; guard checks A2_V44_.
   No change to the Algorithm 1 mathematics, update order, w estimator,
   NLPQUA settings, initialisation, seed, data split, projection, AR(1)
   estimates, likelihood, validity rules or ranking.

 v4.3 CHANGES RELATIVE TO v4.2 (after the v4.2 GRIDSMOKE submission)
   M1  Defect: a %PUT text in the preflight macro contained a semicolon,
       "(D, A, w; Equation 8)". The semicolon ended the %PUT inside %IF,
       so the following %ELSE had no matching %IF, SAS compiled a dummy
       A2_PREFLIGHT, and the run continued with macro variables left over
       from an earlier submission in the same session (the report showed
       "grid &GRIDLABEL", GridLambda=PROSE54 and 0 of 1 runs). Text fixed.
   M2  Guard: the run-defining macro variables are cleared before the
       preflight, and the program stops (%ABORT CANCEL) unless the preflight
       has set them for this build (OUTDIR must start with A2_V43_; v4.4: A2_V44_). A
       failed macro compilation can no longer reuse values of an earlier run.
   M3  Output folders A2_V43_...; v4.2 folders are not used.
   No other change.

 v4.2 CHANGES RELATIVE TO v4.1 (user-supplied parent was v4.0, SHA-256
 ce3cac7e...; v4.1 changes A1-A3 below are included). Full list with paper
 references: Algorithm2_v4_2_CHANGELOG.md.
   H1  Section 3.1.2 grid is the default: GRIDLAMBDA=PROSE54 (alias TEXT6),
       lambda in {0.01,0.1,1,3,5,10} x K in {2..10} = 54 configurations,
       exactly the sentence on p.3443. GRIDLAMBDA=TABLE1_63 (alias PAPER7)
       adds lambda=0.5, which appears only as a column of Table 1 (p.3444).
       Mode names appear in the log, RunMeta, GridSpec, GridSelected,
       GridValidation and the output folder name.
   H2  Algorithm 2 line 1 calls Algorithm 1 exactly as in the frozen
       Algorithm 1 program (A1-EXACT-v1-20261108): order D -> A -> w and
       w from Equation (8) (WMETHOD=EQ8, default). Remark 1 (normalised w,
       the authors' implementation) stays available as WMETHOD=REMARK1 and is
       labelled as such. Under Eq. (8) a cell whose fitted |w_k| >= 1 has
       sigma2_k = Var*(1-w_k^2) <= 0, so ell_k in Algorithm 2 line 3 is
       undefined: the cell is recorded INVALID (reason 5), never dropped.
   H3  Default RUNMODE=GRIDSMOKE: the one cell K=3, lambda=0.1 through the
       exact grid code path; it is also checked against the frozen
       Algorithm 1 SAS result (objective 11.132223, RMSE 0.0253948).
   H4  Selection status: FINAL only when every planned cell was attempted
       AND is valid. PROVISIONAL_INVALID_CELLS when all were attempted but
       some are invalid (the winner among valid cells is shown with the
       invalid cells listed). PROVISIONAL_INCOMPLETE while any cell is NOT
       RUN. NO_VALID_CELL when nothing is valid. SMOKE_TEST_ONLY in
       GRIDSMOKE. (v4.0/v4.1 called ATTEMPTED_WITH_INVALID grids FINAL.)
   H5  New DL46_A2_GridFailures: every non-valid cell with reason text,
       solver return code, failing iteration/atom and the SYSERR, SYSCC,
       error and warning text of its last attempt.
   H6  Input fingerprint DL46_A2_InputFingerprint: sum, sum of squares,
       two position-weighted sums, first and last entry of CODE.TMATRIX,
       compared with TMATRIX_110x192.csv (authors' public data file).
   H7  Defect: NMISS() applied to a matrix in SAS/IML returns an elementwise
       0/1 matrix, so "if nmiss(P_all) > 0" and "if nmiss(A_test) > 0" only
       fired when EVERY entry was missing. Replaced by COUNTMISS().
   H8  GridSpec carries Python references for both w estimators (EQ8 and
       REMARK1, paper-order Algorithm 1, exact QP solver, N=500, SAS seed
       emulated); PyRefL is taken from the estimator of the run.
   H9  PRIORDIR is blank by default: the v3.3 folder was fitted with a
       different Algorithm 1 (A,D,w order, Remark 1, 99 rows), so a
       cell-by-cell comparison with it is not a reproducibility test.
   H10 Output folders A2_V42_<RUNMODE>_<STOPRULE>_E<rows>_<DAW|ADW>_
       <EQ8|R1>[_PROSE54|_TABLE1_63], always fully labelled.
   No change to the Algorithm 1 mathematics, constraint set, QP Hessians,
   NLPQUA settings, initialisation, seed, data split, projection,
   AR(1) estimates, likelihood or ranking criterion.

 v4.1 CHANGES RELATIVE TO v4.0
   A1  Algorithm 2 line 1 fits Algorithm 1 in the paper's update order
       (p.3442): dictionary, then codings, then w (A1ORDER=DAW, default).
       w uses the normalised estimator of Remark 1 (WMETHOD=REMARK1, default),
       which the authors state they implement "for better adequacy with the
       expected mean-reversion property". Reason: Algorithm 2 line 3 needs
       1 - w^2 > 0; with Equation (8) 24 of the 63 Table 1 cells end with some
       |w| >= 1 (Python reference), while Table 1 reports a value for every
       cell, so Table 1 was computed with bounded w. WMETHOD=EQ8 (Algorithm 1
       line 8, as in the separate Algorithm 1 program) and A1ORDER=ADW
       (lecturer order, used up to v4.0) remain available. An undefined Eq. (8)
       stops the cell (reason 1, FailType 3); |w| >= 1 makes a cell INVALID
       (reason 5, unchanged rule).
   A2  STOPRULE default FIXED (N = 500, as in Algorithm 1 and Algorithm 2
       line 1). The BASELINE regression check now compares with the
       validated Algorithm 1 SAS run (MATCH within 1e-6, CLOSE within 1e-3
       when ECONROWS=90, since that run used the 99-row layout).
   A3  Python reference values in GridSpec recomputed with the paper-literal
       Algorithm 1 (tools/grid63_daw.py). Output folders A2_V41_..., with
       _ADW / _R1 suffixes for the legacy options.

 v4.0 (FINAL) CHANGES RELATIVE TO v3.4 (ALGORITHM2_CHANGELOG.md)
   V1  Paper grid: GRIDLAMBDA=PAPER7 (default) uses the seven lambda values
       of Table 1 (p.3444): 0.01 0.1 0.5 1 3 5 10, with K = 2..10, i.e.
       63 cells. GRIDLAMBDA=TEXT6 reproduces the six values of the text
       (p.3443), 54 cells. ConfigID = (K-2)*nLambda + lambda position.
   V2  ECONROWS=90 is now the default (authors' 90-row layout; the 9 rows
       dropped are exact linear combinations of the row-sum equalities, so
       the feasible set and the QP solutions are unchanged). ECONROWS=99
       reproduces v3.0-v3.4.
   V3  RUNMODE=MULTISTART: robustness extension, NOT part of the paper's
       selection. Fits one cell (MSK, MSLAMBDA) from the five fixed seeds
       with N=500 and reports each start plus a descriptive summary.
   V4  Selection outputs: DL46_A2_GridSelected (largest L among valid cells,
       margin to the runner-up, FINAL/PROVISIONAL flag) and
       DL46_A2_GridBestPerK (best lambda for each K, as used by the paper to
       choose lambda for K=3), each next to the paper's Table 1 value.
   V5  QPMAXIT / QPMAXFU expose the NLPQUA limits (defaults 2000 / 10000,
       unchanged) and are recorded in RunMeta with EconRows and GridLambda.
   V6  Earlier-run comparison joins on (K, lambda), so a 54-cell earlier run
       is compared correctly with a 63-cell run.
   V7  Output folders A2_V40_<RUNMODE>_<STOPRULE>_E<rows>[_L7|_L6|_K.._L..].

 v3.4 CHANGES RELATIVE TO v3.3 (details in V34_DIAGNOSIS_AND_RUN.md)
   E1  ECONROWS = 99 (default, identical to v3.0-v3.3) or 90. The first 9
       rows of econ (block jj=1) are exact linear combinations of the 10
       row-sum equalities (scon), so they hold with equality at every
       feasible D and remove no point from the feasible set. They make every
       dictionary QP degenerate (9 always-active, linearly dependent
       constraints). ECONROWS=90 drops them, which is the 90-row layout of
       the authors' code; the feasible set and the QP solutions are the same.
       Output folders carry the setting: ..._E99 / ..._E90.
   C1  CELLLIST= (GRID only): fit only the listed ConfigIDs in this run
       (quick check of selected cells; continue later with RESUME=1).
   L1  Run lock DL46_A2_RunLock: a second run on the same output folder
       stops at once instead of writing duplicate rows. FORCEUNLOCK=1 clears
       a lock left by a run that was stopped.
   D1  Duplicate result rows are counted (validation check) and removed
       from the grid tables (first row per ConfigID kept); _LABEL_ column
       dropped from the K x lambda tables.
   P1  The prior-run import is generic: PRIORDIR / PRIORBUILD name the
       earlier run (default: the v3.3 E99-equivalent folder A2_V33_GRID_FIXED);
       DL46_A2_GridRepro compares outcome and L cell by cell (exact: 1e-6,
       close: 1e-3).
   No other change to Algorithm 1, solver settings (tc, opt, LCEPS),
   initialisation, seed, split, projection, AR(1) estimates, likelihood,
   validity rules or ranking.

 v3.3 CHANGES RELATIVE TO v3.2 (details in AUDIT_TRACEABILITY_v3_3.md)
   F1  Grid modes run every cell in its OWN PROC IML step (macro driver
       %a2_run). If a step ends early for any reason, only that cell is
       affected; the driver continues with the next cell.
   F2  After each cell the driver checks that the cell's DL46_A2_Grid row
       exists. If not, partial rows are removed and the cell is recorded as
       INVALID with ReasonCode 9 ("PROC IML step ended before the cell was
       recorded"), together with SYSERR, SYSCC and the error/warning text.
   F3  DL46_A2_GridAttempts: one audit row per attempt (never overwritten by
       RESUME). With RESUME=0 the cells recorded by the earlier v3.2 GRID run
       (folder PRIORDIR) are copied, read-only, into DL46_A2_PriorGrid and
       DL46_A2_GridAttempts, and compared cell by cell (reproducibility).
   F4  SYSCC is reset before each cell so error text is attributed to the
       right cell; NOTE lines are switched back on before each IML step ends
       so the step-termination notes are visible; NOTESCELLS= keeps all
       notes for chosen ConfigIDs (diagnosis).
   F5  RETRY9=1 (with RESUME=1) re-attempts only ReasonCode 9 cells (an
       execution interruption, not a model result). Solver failures
       (ReasonCode 1-8) are never re-attempted.
   F6  Run status: ZERO / PARTIAL / ATTEMPTED_WITH_INVALID / COMPLETE. The
       report marks the ranking PROVISIONAL while any cell is NOT RUN.
   F7  Per-step result prints (input summary, run-mode finished) shown only
       in BASELINE/TEST5. Output folders A2_V33_<RUNMODE>_<STOPRULE>.
   No change to Algorithm 1, the solver settings (tc, opt, LCEPS),
   constraints, initialisation, seed, split, projection, AR(1) estimates,
   likelihood or validity rules. A failed cell stays INVALID.

 v3.2 CHANGES RELATIVE TO v3.1 (details in AUDIT_TRACEABILITY_v3_2.md)
   R1  RESUME=1 (GRID only): continue an interrupted GRID run in the same
       folder. Cells already recorded are skipped; incomplete rows of an
       interrupted cell are removed first. Because every cell re-seeds with
       20261029, a resumed cell gives the same numbers as an uninterrupted one.
   R2  The DL46_A2_Grid row of a run is now appended LAST in the checkpoint
       step, so it marks a fully written run (needed for R1). Append order
       only; values unchanged.
   R3  GridSpec carries the Python reference QP-fallback count; the Python
       comparison check is split into cells with and without fallback.
   R4  New DL46_A2_GridEllWide (ell_1..ell_K per cell) and a report table of
       the per-atom quantities of the best valid cell.
   R5  Cosmetic: CellStatus text 'INVALID (reason n)'.
   R6  Output folder prefix A2_V32_ (v3.1 folders are not touched).
   No change to Algorithm 1, the projection, the AR(1) estimates, the
   likelihood, the solver settings, the data or the split.

 v3.1 CHANGES RELATIVE TO v3.0 (details in AUDIT_TRACEABILITY_v3_1.md)
   G1  RUNMODE=GRID (54 cells, fixed N=500) and RUNMODE=GRIDSMOKE (1 cell).
       BASELINE and TEST5 behave exactly as in v3.0.
   G2  Output folder derived in the preflight from OUTROOT, mode and the
       effective stopping rule: OUTROOT\A2_V31_<RUNMODE>_<STOPRULE>
       (A2_V32_ from v3.2 onwards).
   G3  QUIETNOTES=1 (grid modes only) suppresses SAS NOTE lines during the
       IML step (about 650,000 solver notes for the full grid); WARNING and
       ERROR lines, and all A2 PUT markers, are still written.
   G4  In grid modes the per-iteration PROGRESS and per-run START/DONE
       PRINT tables are written to the log (PUT) instead of the results,
       keeping the report readable. No arithmetic change.
   G5  Defect fix: the v3.0 regression check used DATALINES inside a macro,
       which SAS does not allow, so DL46_A2_RegCheck was never created.
       Rebuilt with explicit OUTPUT statements.
   G6  Grid post-processing: GridSpec (54 planned cells, paper Table 1
       value, Python reference values), GridSummary (54 rows, LEFT JOIN so
       failed or missing cells stay as rows), GridValidation, GridRanking,
       K x lambda matrices of L and of the paper's Table 1.
   Algorithm 1 core, projection and likelihood code are unchanged from v3.0.

 v3.0 CHANGES RELATIVE TO v2.4 (full list in AUDIT_AND_TRACEABILITY.md)
   C1  Default RUNMODE=BASELINE (single reproducible run); FULL grid mode
       removed; TEST5 retained unchanged as an optional diagnostic.
   C2  Optional STOPRULE=FIXED (paper N=500) next to the default TOL rule.
   C3  Dimension checks at every stage boundary (P_all, P_train, P_test,
       D, A_train, A_test) and finiteness checks.
   C4  Projection diagnostics: Gram eigenvalues, condition number, rank,
       test residual RMSE, relative orthogonality error D'(P_test-D A_test),
       count/min of negative projected coefficients. An orthogonality
       failure invalidates the run (reasonCode 4).
   C5  Dictionary feasibility diagnostics stored per run.
   C6  Projected test codings are stored whenever the projection was
       computed, not only for valid runs.
   C7  sigma_k, the number of transitions (37) and a Var>0 guard added to
       the component table.
   C8  New outputs: RunMeta (dimensions, timings, diagnostics, build, SAS
       version), ObjHistory (objective trace), ARParams, Likelihood, wide
       D_train / A_train / A_test tables, regression check against the
       recorded v2.4 SAS results, optional CSV export of every table.
   C9  Objective and train RMSE are computed for every completed fit (also
       non-converged ones) for diagnostics; validity rules are unchanged.
   Algorithm 1 mathematics, constraints, update order, w estimator,
   tolerance, NLPQUA settings, seeds, projection formula, variance divisor
   and likelihood formula are UNCHANGED from v2.4.
===============================================================================
*/

options nodate nonumber;
ods graphics off;

/* ============================ EDIT HERE ONLY ============================= */
%let DATAPATH   = C:\Users\YOUR_USERNAME\Downloads;  /* folder holding tmatrix.sas7bdat */
%let RUNMODE    = GRID;       /* GRID (full K x lambda grid, default in v4.4.1) | GRIDSMOKE */
                              /* | BASELINE | TEST5 | MULTISTART (diagnostics)      */
%let STOPRULE   = FIXED;      /* FIXED (N=500, paper) | TOL (legacy v2.4 rule)     */
%let A1ORDER    = DAW;        /* DAW = paper Algorithm 1 (D, A, w) | ADW = lecturer */
%let WMETHOD    = EQ8;        /* EQ8 = Algorithm 1 line 8 (frozen A1, default)     */
                              /* REMARK1 = normalised w of Remark 1 (authors code) */
%let FIXEDN     = 500;        /* FIXED iterations. GRID and GRIDSMOKE force 500    */
%let QUIETNOTES = 1;          /* grid modes: 1 = no NOTE lines during IML          */
%let RESUME     = 0;          /* GRID only: 1 = continue an interrupted GRID run   */
%let RETRY9     = 0;          /* with RESUME=1: 1 = re-attempt ReasonCode 9 cells  */
%let NOTESCELLS = ;           /* ConfigIDs to run with all NOTEs (e.g. 10 11)      */
%let ECONROWS   = 99;         /* 99 = frozen Algorithm 1 layout (default, N1); 90 */
%let DSOLVER    = IPM;        /* IPM = interior point in IML (default, N5) | NLPQUA  */
%let REGLIST    = 1e-8 1e-10 1e-6; /* I5: IPM regularisation, one value per attempt */
%let ECONRETRY  = 1;          /* 1 = retry a crashed cell with the other layout (N2)*/
%let GRIDLAMBDA = TABLE1_63;  /* TABLE1_63 = all 7 lambda columns of Table 1 (default in v4.4.1); PROSE54 = 6 values of Sect. 3.1.2 */
                              /* TABLE1_63 = Table 1 columns incl. 0.5, 63 cells   */
%let MSK        = 3;          /* MULTISTART only: K of the cell to re-fit          */
%let MSLAMBDA   = 0.1;        /* MULTISTART only: lambda of that cell              */
%let QPMAXIT    = 2000;       /* NLPQUA MAXIT (unchanged since v2.4)               */
%let QPMAXFU    = 10000;      /* NLPQUA MAXFU (unchanged since v2.4)               */
%let CELLLIST   = 1 2 4 8 9 11 15 16 18; /* GRID: nine-cell diagnostic grid K=2,3,4 x lambda=0.01,0.1,1 (TABLE1_63 IDs); blank = all 63 */
%let FORCEUNLOCK= 0;          /* 1 = clear a lock left by a stopped run            */
%let DIAG       = 0;          /* 1 = log every NLPQUA call (very long log)         */
%let IMPORT_CSV = 0;          /* 1 = build CODE.TMATRIX from CSVFILE first         */
%let CSVFILE    = &DATAPATH\TMATRIX_110x192.csv;
%let FPCHECK    = 1;          /* 1 = compare CODE.TMATRIX with the reference data   */
%let EXPORT_CSV = 1;          /* 1 = write every output table as CSV to OUTDIR\csv */
%let OUTROOT    = &DATAPATH;  /* outputs: OUTROOT\A2_V41_<RUNMODE>_<STOPRULE>_E<rows>... */
%let PRIORDIR   = ;           /* optional earlier GRID folder to compare (read only)*/
%let PRIORBUILD = A2-v3.3-20261107;            /* build of that earlier run           */
%let BUILD      = A2-v4.6-INT-20261109;
/* ========================================================================= */

libname code "&DATAPATH";

/* ------------------------------------------------------------------------- */
/* S0. OPTIONAL ONE-OFF IMPORT OF THE SUPPLIED CSV INTO CODE.TMATRIX         */
/*     CSV layout: header P1..P192, 110 data rows, one column per month.     */
/* ------------------------------------------------------------------------- */
%macro a2_import;
   %if &IMPORT_CSV=1 %then %do;
      data code.tmatrix;
         infile "&CSVFILE" dsd firstobs=2 lrecl=65535 truncover;
         input P1-P192;
      run;
   %end;
%mend a2_import;
%a2_import;

/* ------------------------------------------------------------------------- */
/* S1. PREFLIGHT: validate switches and input before anything is written.    */
/*     Any invalid setting stops the whole submission (%ABORT CANCEL).      */
/* ------------------------------------------------------------------------- */
%macro a2_preflight;
   %global NSEEDS EXPRUNS ISGRID ISMS OUTDIR GRIDLAMS NLAM;
   %let ISGRID=0;
   %let ISMS=0;
   /* V1: lambda grid (Table 1 has seven columns; the text lists six).     */
   %global GRIDLABEL;
   /* H1: PROSE54 = TEXT6 (Sect. 3.1.2 sentence); TABLE1_63 = PAPER7.      */
   %if %upcase(&GRIDLAMBDA)=PROSE54 %then %let GRIDLAMBDA=TEXT6;
   %if %upcase(&GRIDLAMBDA)=TABLE1_63 %then %let GRIDLAMBDA=PAPER7;
   %if %upcase(&GRIDLAMBDA)=PAPER7 %then %do;
      %let GRIDLAMS=0.01 0.1 0.5 1 3 5 10;
      %let GRIDLABEL=TABLE1_63;
   %end;
   %else %if %upcase(&GRIDLAMBDA)=TEXT6 %then %do;
      %let GRIDLAMS=0.01 0.1 1 3 5 10;
      %let GRIDLABEL=PROSE54;
   %end;
   %else %do;
      %put ERROR: GRIDLAMBDA must be PROSE54 (TEXT6) or TABLE1_63 (PAPER7) (found &GRIDLAMBDA). Nothing was run.;
      %abort cancel;
   %end;
   %if &GRIDLABEL=PROSE54 %then
      %put NOTE: A2GRID PROSE54 = Section 3.1.2 text (p.3443): lambda in {0.01,0.1,1,3,5,10} x K in {2..10}, 54 configurations.;
   %else
      %put NOTE: A2GRID TABLE1_63 = Table 1 columns (p.3444) incl. lambda=0.5 (not in the Section 3.1.2 sentence), 63 configurations.;
   %let NLAM=%sysfunc(countw(&GRIDLAMS,%str( )));
   %if %upcase(&RUNMODE)=BASELINE %then %do; %let NSEEDS=1; %let EXPRUNS=1; %end;
   %else %if %upcase(&RUNMODE)=TEST5 %then %do; %let NSEEDS=5; %let EXPRUNS=5; %end;
   %else %if %upcase(&RUNMODE)=GRIDSMOKE %then %do; %let NSEEDS=1; %let EXPRUNS=1; %let ISGRID=1; %end;
   %else %if %upcase(&RUNMODE)=GRID %then %do; %let NSEEDS=1; %let EXPRUNS=%eval(9*&NLAM); %let ISGRID=1; %end;
   %else %if %upcase(&RUNMODE)=MULTISTART %then %do; %let NSEEDS=5; %let EXPRUNS=5; %let ISMS=1; %end;
   %else %do;
      %put ERROR: RUNMODE must be BASELINE, TEST5, GRIDSMOKE, GRID or MULTISTART (found &RUNMODE). Nothing was run.;
      %abort cancel;
   %end;
   /* Grid and multi-start modes follow Algorithm 2 line 1: exactly N=500. */
   %if &ISMS=1 %then %do;
      %if %sysfunc(notdigit(&MSK)) or &MSK<2 or &MSK>10 %then %do;
         %put ERROR: MSK must be an integer from 2 to 10 (found &MSK). Nothing was run.;
         %abort cancel;
      %end;
      %if %sysevalf(&MSLAMBDA<=0) %then %do;
         %put ERROR: MSLAMBDA must be positive (found &MSLAMBDA). Nothing was run.;
         %abort cancel;
      %end;
      %let STOPRULE=FIXED;
      %let FIXEDN=500;
   %end;
   %if &ISGRID=1 %then %do;
      %if %upcase(&STOPRULE) ne FIXED or &FIXEDN ne 500 %then
         %put NOTE: A2 grid mode forces STOPRULE=FIXED and FIXEDN=500 (settings were STOPRULE=&STOPRULE FIXEDN=&FIXEDN).;
      %let STOPRULE=FIXED;
      %let FIXEDN=500;
      %if &DIAG=1 and %upcase(&RUNMODE)=GRID %then
         %put WARNING: A2 DIAG=1 in GRID mode writes about 650,000 extra log lines. Set DIAG=0 unless debugging.;
   %end;
   %if %upcase(&STOPRULE) ne TOL and %upcase(&STOPRULE) ne FIXED %then %do;
      %put ERROR: STOPRULE must be TOL or FIXED (found &STOPRULE). Nothing was run.;
      %abort cancel;
   %end;
   %if not %sysfunc(exist(CODE.TMATRIX)) %then %do;
      %put ERROR: CODE.TMATRIX was not found in &DATAPATH.. Set IMPORT_CSV=1 or edit DATAPATH. Nothing was run.;
      %abort cancel;
   %end;
   %put NOTE: A2BUILD=&BUILD RUNMODE=&RUNMODE STOPRULE=&STOPRULE FIXEDN=&FIXEDN NSEEDS=&NSEEDS EXPECTED_RUNS=&EXPRUNS DIAG=&DIAG EXPORT_CSV=&EXPORT_CSV;
   %if &RESUME ne 0 and &RESUME ne 1 %then %do;
      %put ERROR: RESUME must be 0 or 1 (found &RESUME). Nothing was run.;
      %abort cancel;
   %end;
   %if &RESUME=1 and %upcase(&RUNMODE) ne GRID %then %do;
      %put ERROR: RESUME=1 is only allowed with RUNMODE=GRID. Nothing was run.;
      %abort cancel;
   %end;
   %if &RETRY9 ne 0 and &RETRY9 ne 1 %then %do;
      %put ERROR: RETRY9 must be 0 or 1 (found &RETRY9). Nothing was run.;
      %abort cancel;
   %end;
   %if &RETRY9=1 and &RESUME ne 1 %then %do;
      %put ERROR: RETRY9=1 requires RESUME=1. Nothing was run.;
      %abort cancel;
   %end;
   %if &ECONROWS ne 99 and &ECONROWS ne 90 %then %do;
      %put ERROR: ECONROWS must be 99 or 90 (found &ECONROWS). Nothing was run.;
      %abort cancel;
   %end;
   %if %length(&CELLLIST)>0 and %upcase(&RUNMODE) ne GRID %then %do;
      %put ERROR: CELLLIST is only allowed with RUNMODE=GRID. Nothing was run.;
      %abort cancel;
   %end;
   %if &QPMAXIT ne 2000 or &QPMAXFU ne 10000 %then
      %put WARNING: A2 QP limits changed from the v2.4-v3.4 values (QPMAXIT=&QPMAXIT QPMAXFU=&QPMAXFU). Results are a documented sensitivity run.;
   %if %upcase(&A1ORDER) ne DAW and %upcase(&A1ORDER) ne ADW %then %do;
      %put ERROR: A1ORDER must be DAW or ADW (found &A1ORDER). Nothing was run.;
      %abort cancel;
   %end;
   %if %upcase(&WMETHOD) ne EQ8 and %upcase(&WMETHOD) ne REMARK1 %then %do;
      %put ERROR: WMETHOD must be EQ8 or REMARK1 (found &WMETHOD). Nothing was run.;
      %abort cancel;
   %end;
   %if %upcase(&A1ORDER)=DAW and %upcase(&WMETHOD)=EQ8 %then
      %put NOTE: A2PROFILE Algorithm 1 as in the frozen program A1-EXACT-v1-20261108 (order D A w, Equation 8).;
   %else
      %put WARNING: A2PROFILE A1ORDER=&A1ORDER WMETHOD=&WMETHOD differs from the frozen Algorithm 1 (DAW, EQ8). Label these results as a sensitivity run.;
   /* H10: every folder name states the run mode, stop rule, constraint   */
   /* rows, Algorithm 1 order, w estimator and (GRID) the lambda grid.     */
   %let OUTDIR=&OUTROOT\A2_V46_%upcase(&RUNMODE)_%upcase(&STOPRULE)_E&ECONROWS._%upcase(&A1ORDER);
   %if %upcase(&WMETHOD)=EQ8 %then %let OUTDIR=&OUTDIR._EQ8;
   %else %let OUTDIR=&OUTDIR._R1;
   %if %upcase(&RUNMODE)=GRID %then %let OUTDIR=&OUTDIR._&GRIDLABEL;
   %if &ISMS=1 %then %let OUTDIR=&OUTDIR._K&MSK._L%sysfunc(translate(&MSLAMBDA,p,.));
   %if &QPMAXIT ne 2000 or &QPMAXFU ne 10000 %then %let OUTDIR=&OUTDIR._IT&QPMAXIT;
   %if %upcase(&DSOLVER) ne IPM and %upcase(&DSOLVER) ne NLPQUA %then %do;
      %put ERROR: DSOLVER must be IPM or NLPQUA (found &DSOLVER). Nothing was run.;
      %abort cancel;
   %end;
   %let OUTDIR=&OUTDIR._%upcase(&DSOLVER);
   %put NOTE: A2BUILD A1ORDER=&A1ORDER WMETHOD=&WMETHOD DSOLVER=%upcase(&DSOLVER);
   %put NOTE: A2BUILD ECONROWS=&ECONROWS GRIDLAMBDA=&GRIDLABEL (&GRIDLAMS) CELLLIST=&CELLLIST QPMAXIT=&QPMAXIT QPMAXFU=&QPMAXFU;
   %put NOTE: A2BUILD SAS=&SYSVLONG OUTDIR=&OUTDIR;
   %if %symexist(_SASPROGRAMFILE) %then %put NOTE: A2BUILD SOURCE=&_SASPROGRAMFILE;
%mend a2_preflight;
/* M2: no value of an earlier submission may survive into this run.      */
%let OUTDIR=;
%let GRIDLABEL=;
%let GRIDLAMS=;
%let EXPRUNS=;
%let NSEEDS=;
%let ISGRID=;
%let ISMS=;
%let NLAM=;
%a2_preflight;
%macro a2_guard;
   %if %length(&GRIDLABEL)=0 or %length(&EXPRUNS)=0 or %index(%superq(OUTDIR),A2_V46_)=0 %then %do;
      %put ERROR: A2GUARD the preflight did not complete for build &BUILD (check the log above for a macro ERROR). Nothing was run.;
      %abort cancel;
   %end;
   %put NOTE: A2GUARD preflight complete: OUTDIR=&OUTDIR EXPRUNS=&EXPRUNS GRID=&GRIDLABEL;
%mend a2_guard;
%a2_guard;

/* Permanent output folder (created if missing); assigned after preflight.  */
options dlcreatedir;
libname a2out "&OUTDIR";

/* R1: RESUME=0 (default) removes every output left by an earlier          */
/* submission in this folder and creates empty checkpoint tables, so no     */
/* table can ever mix two runs. RESUME=1 (GRID only) keeps the checkpoint   */
/* tables, removes rows of a cell whose DL46_A2_Grid row was never written  */
/* (interrupted cell), and lets IML skip the cells already recorded.        */
/* F3: empty attempt-audit table (one row per attempt of a cell).          */
%macro a2_attempts_empty;
data a2out.DL46_A2_GridAttempts;
   length Build $24 Source $40 Outcome $32 ConfigID K Lambda Valid ReasonCode
          RC FailIter FailAtom FailType Iterations RawL Objective
          AttemptStart AttemptEnd StepSYSERR StepSYSCC EconRowsUsed Attempt RegUsed 8
          ErrText WarnText $256;
   format AttemptStart AttemptEnd datetime20.;
   call missing(of _all_);
   stop;
run;
%mend a2_attempts_empty;

/* F3: copy the cells recorded by the earlier v3.2 GRID run (read only).   */
%macro a2_import_prior;
   %if %upcase(&RUNMODE)=GRID and %length(&PRIORDIR)>0 %then %do;
   %if %sysfunc(fileexist(&PRIORDIR\dl46_a2_grid.sas7bdat)) %then %do;
      libname a2prior "&PRIORDIR" access=readonly;
      data a2out.DL46_A2_PriorGrid;
         set a2prior.DL46_A2_Grid;
      run;
      data work._a2pa;
         length Build $24 Source $40 Outcome $32 ErrText WarnText $256;
         set a2prior.DL46_A2_Grid;
         Build="&PRIORBUILD"; Source='prior run (imported)';
         if Valid=1 then Outcome='VALID';
         else Outcome='INVALID (reason '||put(ReasonCode,1.)||')';
         AttemptStart=.; AttemptEnd=.; StepSYSERR=.; StepSYSCC=.;
         ErrText=''; WarnText='';
         keep Build Source Outcome ConfigID K Lambda Valid ReasonCode RC FailIter
              FailAtom FailType Iterations RawL Objective AttemptStart AttemptEnd
              StepSYSERR StepSYSCC ErrText WarnText;
      run;
      proc append base=a2out.DL46_A2_GridAttempts data=work._a2pa force; run;
      libname a2prior clear;
      %put NOTE: A2 PRIOR: cells recorded by the earlier GRID run in &PRIORDIR were copied to DL46_A2_PriorGrid (read only).;
   %end;
   %else %put NOTE: A2 PRIOR: no earlier GRID output found in &PRIORDIR (comparison skipped).;
   %end;
   %else %if %upcase(&RUNMODE)=GRID %then
      %put NOTE: A2 PRIOR: PRIORDIR is blank, no earlier-run comparison (H9).;
%mend a2_import_prior;

/* L1: one run per output folder at a time.                                */
%macro a2_lock;
   /* v4.0: check RESUME prerequisites before taking the lock, so a       */
   /* mistaken RESUME=1 never leaves a stale lock behind.                 */
   %if &RESUME=1 and not %sysfunc(exist(A2OUT.DL46_A2_GRID)) %then %do;
      %put ERROR: RESUME=1 but there is no earlier run in &OUTDIR to continue. Run with RESUME=0 first. Nothing was run.;
      %abort cancel;
   %end;
   %if %sysfunc(exist(A2OUT.DL46_A2_RUNLOCK)) %then %do;
      %if &FORCEUNLOCK=1 %then %do;
         %put WARNING: A2LOCK: FORCEUNLOCK=1 - removing the lock left in &OUTDIR by an earlier run.;
         proc datasets lib=a2out nolist nowarn; delete DL46_A2_RunLock; quit;
      %end;
      %else %do;
         %put ERROR: A2LOCK: another run is using &OUTDIR, or an earlier run was stopped before it finished.;
         %put ERROR: A2LOCK: wait for the other run, or (if none is running) set FORCEUNLOCK=1 and RESUME=1. Nothing was run.;
         %abort cancel;
      %end;
   %end;
   data a2out.DL46_A2_RunLock;
      length Build $24 Job $64;
      Build="&BUILD"; Job="&SYSUSERID job &SYSJOBID"; Started=datetime();
      format Started datetime20.;
   run;
%mend a2_lock;
%a2_lock;

%macro a2_init;
%global NDONE;
%let NDONE=0;
%if &RESUME=1 %then %do;
   %let A2CK=DL46_A2_Grid DL46_A2_RunMeta_N DL46_A2_Component DL46_A2_Dictionary
             DL46_A2_Codings DL46_A2_ObjHistory;
   %do i=1 %to 6;
      %let ds=%scan(&A2CK,&i,%str( ));
      %if not %sysfunc(exist(A2OUT.&ds)) %then %do;
         %put ERROR: RESUME=1 but A2OUT.&ds does not exist in &OUTDIR.. Run with RESUME=0. Nothing was run.;
         %abort cancel;
      %end;
   %end;
   proc datasets lib=a2out nolist nowarn;
      delete DL46_A2_RunMeta DL46_A2_ARParams DL46_A2_Likelihood
             DL46_A2_D_Train_Wide DL46_A2_A_Train_Wide DL46_A2_A_Test_Wide
             DL46_A2_RunStatus DL46_A2_RegCheck DL46_A2_StartSummary
             DL46_A2_GridSpec DL46_A2_GridSummary DL46_A2_GridValidation
             DL46_A2_GridRanking DL46_A2_GridTableL DL46_A2_GridTablePaper
             DL46_A2_GridEllWide DL46_A2_GridRepro DL46_A2_GridSelected
             DL46_A2_GridBestPerK DL46_A2_GridFailures DL46_A2_InputFingerprint
             DL46_A2_GridSelectedConv DL46_A2_GridSolverReport;
   quit;
   %if not %sysfunc(exist(A2OUT.DL46_A2_GRIDATTEMPTS)) %then %a2_attempts_empty;
   %if not %sysfunc(exist(A2OUT.DL46_A2_SOLVERDIAG)) %then %do;   /* v4.6 I6 */
      data a2out.DL46_A2_SolverDiag;
         length RunID ConfigID K Lambda DSolverIPM RegUsed Attempt IPMCalls
                IPMNotConv IPMKeep IPMZeroCoding IPMMaxIter IPMMaxPrimal IPMMaxDual
                IPMMaxGap TolIter Iterations Status Valid 8;
         call missing(of _all_);
         stop;
      run;
   %end;
   /* F5: RETRY9=1 releases ReasonCode 9 cells (execution interruptions)  */
   /* for a new attempt; their earlier attempt stays in GridAttempts.     */
   %if &RETRY9=1 %then %do;
      proc sql noprint;
         select count(*) into :A2N9 trimmed from a2out.DL46_A2_Grid where ReasonCode=9;
         delete from a2out.DL46_A2_Grid where ReasonCode=9;
      quit;
      %put NOTE: A2 RETRY9: &A2N9 ReasonCode 9 cells released for a new attempt.;
   %end;
   proc sql noprint;
      delete from a2out.DL46_A2_RunMeta_N  where RunID not in (select RunID from a2out.DL46_A2_Grid);
      delete from a2out.DL46_A2_Component  where RunID not in (select RunID from a2out.DL46_A2_Grid);
      delete from a2out.DL46_A2_Dictionary where RunID not in (select RunID from a2out.DL46_A2_Grid);
      delete from a2out.DL46_A2_Codings    where RunID not in (select RunID from a2out.DL46_A2_Grid);
      delete from a2out.DL46_A2_ObjHistory where RunID not in (select RunID from a2out.DL46_A2_Grid);
      delete from a2out.DL46_A2_SolverDiag where RunID not in (select RunID from a2out.DL46_A2_Grid);
      select count(*) into :NDONE trimmed from a2out.DL46_A2_Grid;
   quit;
   %put NOTE: A2 RESUME: &NDONE cells already recorded in &OUTDIR will be skipped.;
%end;
%else %do;
proc datasets lib=a2out nolist nowarn;
   delete DL46_A2_Grid DL46_A2_RunMeta_N DL46_A2_RunMeta DL46_A2_Component
          DL46_A2_Dictionary DL46_A2_Codings DL46_A2_ObjHistory
          DL46_A2_ARParams DL46_A2_Likelihood DL46_A2_D_Train_Wide
          DL46_A2_A_Train_Wide DL46_A2_A_Test_Wide DL46_A2_RunStatus
          DL46_A2_RegCheck DL46_A2_StartSummary DL46_A2_GridSpec
          DL46_A2_GridSummary DL46_A2_GridValidation DL46_A2_GridRanking
          DL46_A2_GridTableL DL46_A2_GridTablePaper DL46_A2_GridEllWide
          DL46_A2_GridAttempts DL46_A2_PriorGrid DL46_A2_GridRepro
          DL46_A2_GridSelected DL46_A2_GridBestPerK DL46_A2_GridFailures
          DL46_A2_InputFingerprint DL46_A2_SolverDiag DL46_A2_GridSelectedConv
          DL46_A2_GridSolverReport;
quit;
%a2_attempts_empty;
%a2_import_prior;

/* ------------------------------------------------------------------------- */
/* S2. EMPTY CHECKPOINT TABLES (one row appended per run as it finishes)     */
/* ------------------------------------------------------------------------- */
data a2out.DL46_A2_Grid;      /* v2.4 schema, unchanged (19 columns) */
   length RunID ConfigID K Lambda SeedID Seed Status Converged Iterations
          Objective TrainRMSE RawL MinusL Valid ReasonCode RC FailIter
          FailAtom FailType 8;
   call missing(of _all_);
   stop;
run;
data a2out.DL46_A2_SolverDiag; /* v4.6 I6: one row per recorded run (19 columns) */
   length RunID ConfigID K Lambda DSolverIPM RegUsed Attempt IPMCalls
          IPMNotConv IPMKeep IPMZeroCoding IPMMaxIter IPMMaxPrimal IPMMaxDual
          IPMMaxGap TolIter Iterations Status Valid 8;
   call missing(of _all_);
   stop;
run;
data a2out.DL46_A2_RunMeta_N; /* numeric run metadata (45 columns) */
   length RunID ConfigID K Lambda SeedID Seed StopRuleCode FixedN Tol MaxIter
          R Dim T_all T_train T_test StartDT EndDT Seconds Status Converged
          TolIter Iterations ObjInitial Objective TrainRMSE MinATrain MaxNegD
          MaxRowSumErr MaxEconViol GramMinEig GramMaxEig GramCond RankD
          TestProjRMSE MaxOrthRel NNegTest MinTestCoef RawL MinusL Valid
          ReasonCode RC FailIter FailAtom FailType 8;
   call missing(of _all_);
   stop;
run;
data a2out.DL46_A2_Component; /* per-component AR(1) quantities (17 columns) */
   length RunID ConfigID K Lambda SeedID Seed Atom MeanTrain VarTrain
          wTrain MuHat Sigma2Hat SigmaHat NTrans TestSSE Ell Valid 8;
   call missing(of _all_);
   stop;
run;
data a2out.DL46_A2_Dictionary; /* D_train, long: Entry 1..110 x Atom */
   length RunID ConfigID K Lambda SeedID Seed Atom Entry Value 8;
   call missing(of _all_);
   stop;
run;
data a2out.DL46_A2_Codings;    /* Split 1 = A_train (154), 2 = A_test (38) */
   length RunID ConfigID K Lambda SeedID Seed Split Atom Time Alpha 8;
   call missing(of _all_);
   stop;
run;
data a2out.DL46_A2_ObjHistory; /* objective trace, Iter 0 = initial value */
   length RunID Iter Objective RelChange 8;
   call missing(of _all_);
   stop;
run;
%end;
%mend a2_init;
%a2_init;

/* ------------------------------------------------------------------------- */
/* H6. INPUT FINGERPRINT OF CODE.TMATRIX (provenance record)                 */
/*     Expected values computed from TMATRIX_110x192.csv, which is identical */
/*     element by element to data/rating_migration_matrices.npy of the       */
/*     authors repository (commit 4281a17). Relative tolerance 1e-9.         */
/* ------------------------------------------------------------------------- */
%macro a2_fingerprint;
   %global A2FP;
   %let A2FP=NOT CHECKED;
   %if &FPCHECK=1 %then %do;
      proc iml;
         use code.Tmatrix;
         read all var _NUM_ into Pf;
         close code.Tmatrix;
         nr = nrow(Pf);  nc = ncol(Pf);
         wk = t(1:nr);   wt = 1:nc;
         fS1 = sum(Pf # (wk * wt));
         fS2 = sum(Pf # ((mod(wk, 7) + 1) * ((mod(wt, 11) + 1)##2)));
         Item = {"rows", "columns", "missing values", "sum of all entries",
                 "sum of squares", "S1 = sum P(k,t)*k*t", "S2 = sum P(k,t)*(k mod 7+1)*(t mod 11+1)^2",
                 "P(1,1)", "P(last row, last column)"};
         Found = nr // nc // countmiss(Pf) // sum(Pf) // ssq(Pf) // fS1 // fS2
                 // Pf[1,1] // Pf[nr,nc];
         Expected = 110 // 192 // 0 // 1919.9999999999995 // 1210.916188049091
                    // 9434695.724525273 // 341306.7406942485
                    // 0.7671985351817944 // 0.0457399103139013;
         RelDiff = abs(Found - Expected) / (1 <> abs(Expected));
         Match = (RelDiff <= 1e-9);
         if all(Match) then fpStatus = "MATCH";
         else fpStatus = "DIFFERS";
         call symputx("A2FP", fpStatus);
         create a2out.DL46_A2_InputFingerprint var {"Item" "Found" "Expected" "RelDiff" "Match"};
         append;
         close a2out.DL46_A2_InputFingerprint;
      quit;
      %if &A2FP=MATCH %then
         %put NOTE: A2FP input fingerprint MATCHES TMATRIX_110x192.csv (authors public data, 110 x 192).;
      %else
         %put WARNING: A2FP input fingerprint &A2FP from TMATRIX_110x192.csv. See DL46_A2_InputFingerprint. Results are not comparable with the Python references.;
   %end;
%mend a2_fingerprint;
%a2_fingerprint;

/* G3: in grid modes optionally suppress NOTE lines during the IML step.   */
%macro a2_notes(state);
   %if &ISGRID=1 and &QUIETNOTES=1 %then %do;
      %if &state=OFF %then %do;
         %put NOTE: A2 QUIETNOTES: NOTE lines suppressed during PROC IML (warnings, errors and A2 markers still shown).;
         options nonotes;
      %end;
      %else %do;
         options notes;
      %end;
   %end;
%mend a2_notes;
/* F1: the PROC IML step is a macro so that grid modes can run one cell   */
/* per step. A2CELLFROM/A2CELLTO select the ConfigIDs fitted in a step.  */
%macro a2_imlstep;
%a2_notes(OFF);

proc iml;

/* ------------------------------------------------------------------------- */
/* S3. GLOBAL SETTINGS AND INPUT DATA                                        */
/* ------------------------------------------------------------------------- */
R = 11;                       /* rating states incl. default               */
nDim = (R-1)*R;               /* d = 110 entries per vectorised 10x11 RMM  */
Train = 0.8;
tol = 1e-5;                   /* relative objective-change tolerance (TOL) */
stopRule = upcase("&STOPRULE");
fixedN = &FIXEDN;
if stopRule="FIXED" then maxIter = fixedN;
else maxIter = 2000;          /* v2.4 cap under the TOL rule               */
stopRuleCode = 1 + (stopRule="FIXED");
tc = J(1,13,.);
a1DAW = (upcase("&A1ORDER")="DAW");   /* v4.1 A1: 1 = paper order D, A, w */
wEq8  = (upcase("&WMETHOD")="EQ8");
dSolverIPM = (upcase("&DSOLVER")="IPM");  /* v4.5 N5: 1 = IML interior point for D */
cellReg    = &CELLREG;                      /* v4.6 I2/I5: IPM regularisation */
cellAtt    = &CELLATT;                      /* v4.6 I5: attempt number of this cell */   /* v4.1 A1: 1 = Equation (8), 0 = Remark 1 */
tc[1] = &QPMAXIT; /* NLPQUA MAXIT (default 2000, as since v2.4) */
tc[2] = &QPMAXFU; /* NLPQUA MAXFU (default 10000, as since v2.4) */
runMode = upcase("&RUNMODE");
fullSeedList = {20261029 20261107 20261108 20261109 20261110};
modeValid = 1;
Kgrid = {3};                  /* baseline configuration from the paper,    */
LamGrid = {0.1};              /* not selected by this study                */
if runMode="BASELINE" then seedList = {20261029};
else if runMode="TEST5" then seedList = fullSeedList;   /* fixed order */
else if runMode="GRIDSMOKE" then seedList = {20261029}; /* one grid cell  */
else if runMode="GRID" then do;
   /* Paper p.3443: lambda in {0.01,0.1,1,3,5,10}, K in {2,...,10}.       */
   Kgrid = {2 3 4 5 6 7 8 9 10};
   LamGrid = {&GRIDLAMS};      /* V1: PAPER7 (Table 1) or TEXT6 (text)   */
   seedList = {20261029};      /* same base seed re-initialised per cell */
end;
else if runMode="MULTISTART" then do;
   /* V3: robustness extension - one cell, five fixed starts, N = 500.  */
   Kgrid = {&MSK};
   LamGrid = {&MSLAMBDA};
   seedList = fullSeedList;
end;
else do;
   print "FATAL: runMode must be BASELINE, TEST5, GRIDSMOKE, GRID or MULTISTART.";
   modeValid = 0;
   seedList = {.};
end;
isGrid = (runMode="GRID" | runMode="GRIDSMOKE");
verbose = 1 - isGrid;          /* grid modes: progress to the log only   */
if (isGrid=1 | runMode="MULTISTART") & (stopRule^="FIXED" | fixedN^=500) then do;
   print "FATAL: grid modes require STOPRULE=FIXED and N=500.";
   modeValid = 0;
end;
nSeeds = ncol(seedList);
baseSeed = 20261029;
diag = &DIAG;
expectedRuns = ncol(Kgrid)*ncol(LamGrid)*nSeeds;
if nSeeds^=&NSEEDS | expectedRuns^=&EXPRUNS then do;
   print "FATAL: IML run plan does not match the macro preflight; nothing will run."
         nSeeds expectedRuns;
   modeValid = 0;
end;
runsDone = 0;
nValidRuns = 0;
cellFrom = &A2CELLFROM;        /* F1: ConfigIDs fitted in this IML step  */
cellTo = &A2CELLTO;
/* R1: cells already recorded by an interrupted GRID run (RESUME=1).     */
resume = &RESUME;
nDone = &NDONE;
nSkipped = 0;
doneCfg = {.};
if resume=1 & nDone>0 then do;
   use a2out.DL46_A2_Grid;
   read all var {ConfigID} into doneCfg;
   close a2out.DL46_A2_Grid;
end;
file log;
nKout=ncol(Kgrid); nLamOut=ncol(LamGrid); maxitOut=tc[1]; maxfuOut=tc[2];
put "A2BUILD &BUILD runMode=" runMode " stopRule=" stopRule " nK=" nKout
    " nLambda=" nLamOut " nSeeds=" nSeeds " expectedRuns=" expectedRuns
    " maxIter=" maxIter " tol=" tol " MAXIT=" maxitOut " MAXFU=" maxfuOut;

/* REGMAT: centred AR(1) penalty matrix R_k = M H_w M (paper Eq. 5;        */
/* verbatim from v2.4 / the original Algorithm One).                       */
/* ----------------------- REGULARISATION MATRIX ---------------------------- */
/* Same centred AR quadratic construction as OG source. */

start regmat(wk, nT);

   /* Hwk tridiagonal: diagonal (wk^2, 1+wk^2, ..., 1+wk^2, 1), off-diagonal */
   /* -wk, so x`Hwk x = sum_t (x_{t+1} - wk*x_t)^2. */
   Hd = J(nT,1,1+wk##2);
   Hd[1] = wk##2;
   Hd[nT] = 1;

   Hwk = diag(Hd);

   do jj = 1 to nT-1;
      Hwk[jj,jj+1] = -wk;
      Hwk[jj+1,jj] = -wk;
   end;

   rSum = Hd;

   do jj = 1 to nT-1;
      rSum[jj]   = rSum[jj]   - wk;
      rSum[jj+1] = rSum[jj+1] - wk;
   end;

   /* Rk = M*Hwk*M with M = I - J/nT, expanded through the row sums rSum of */
   /* Hwk: a*Rk*a` penalises the AR(1) residuals of the centred coding. */
   Rk = Hwk
        - repeat(rSum`,nT,1)/nT
        - repeat(rSum,1,nT)/nT
        + (sum(rSum)/(nT##2))*J(nT,nT,1);

   return(Rk);

finish;

/* ------------------------------------------------------------------------- */
/* v4.5 N5. A2DQP: dictionary subproblem (paper Eq. 10-12) by a primal-dual  */
/* interior-point method (Mehrotra predictor-corrector), matrix algebra only.*/
/*   minimise 0.5*s*||x||^2 + q'x  s.t.  Seq*x = 1,  Gin*x <= 0,  x >= 0.    */
/* With s = ||a_k||^2 and q = -P_k*a_k` this is the NLPQUA problem with      */
/* Hessian 2*s*I and linear term -2*P_k*a_k` divided by 2 (same minimiser).  */
/* For s >= 1e-8 it is solved as the projection of -q/s (better scaled).     */
/* Standard form: z = (x, slack), [Seq 0; Gin I] z = (1, 0), z >= 0.         */
/* flOut = 0 converged (v4.6 I2 tolerances), 1 not converged.               */
/* ------------------------------------------------------------------------- */
start a2dqp(xOut, itOut, flOut, epOut, edOut, egOut, sIn, qIn, Seq, Gin, regIn);
   /* v4.6 I2: returns x, IPM iterations, flag (0 converged / 1 not), and the */
   /* final relative primal residual, dual residual and duality gap.         */
   s = sIn;
   q = qIn;
   if s >= 1e-8 then do;
      q = q / s;
      s = 1;
   end;
   n  = nrow(q);
   ne = nrow(Gin);
   ns = nrow(Seq);
   nz = n + ne;
   nc = ns + ne;
   Am = J(nc, nz, 0);
   Am[1:ns, 1:n] = Seq;
   Am[(ns+1):nc, 1:n] = Gin;
   Am[(ns+1):nc, (n+1):nz] = I(ne);
   bv = J(ns, 1, 1) // J(ne, 1, 0);
   qd = J(n, 1, s) // J(ne, 1, 0);
   qq = q // J(ne, 1, 0);
   z  = J(nz, 1, 1);
   mu = J(nz, 1, 1);
   y  = J(nc, 1, 0);
   nb = 1 + sqrt(ssq(bv));
   nq = 1 + sqrt(ssq(qq));
   flOut = 1;
   itOut = 100;
   done = 0;
   do it = 1 to 100 while(done = 0);
      /* KKT residuals: dual rd, primal rp; gap = mean complementarity z#mu. */
      rd  = qd#z + qq - Am`*y - mu;
      rp  = bv - Am*z;
      gap = sum(z#mu) / nz;
      fv  = 0.5*s*ssq(z[1:n]) + sum(q#z[1:n]);
      ep  = sqrt(ssq(rp))/nb;
      ed  = sqrt(ssq(rd))/nq;
      eg  = gap/(1 + abs(fv));
      /* Wv = s + mu/z on the x block, mu/z on the slacks (Newton system). */
      Wv  = qd + mu/z;
      if (ep < 1e-10 & ed < 1e-10 & eg < 1e-12) | (ep < 1e-8 & ed < 1e-8 & eg < 1e-14) then do;
         done = 1;  flOut = 0;  itOut = it;
      end;
      else if it = 100 | max(Wv) > 1e200 then do;
         done = 1;  itOut = it;
         if ep < 1e-8 & ed < 1e-8 & eg < 1e-9 then flOut = 0;
      end;
      else do;
         /* Normal equations Am*W^-1*Am`; regIn adds a relative diagonal ridge so */
         /* that SOLVE does not fail on a near-singular matrix. */
         Mn  = (Am # repeat(t(1/Wv), nc, 1)) * Am`;
         Mn  = Mn + diag(regIn # vecdiag(Mn));
         /* predictor (affine) step */
         rcv = -z#mu;
         r1  = -rd + rcv/z;
         dy  = solve(Mn, rp - Am*(r1/Wv));
         dz  = (Am`*dy + r1) / Wv;
         dmu = (rcv - mu#dz) / z;
         al  = 1;
         ix  = loc(dz < 0);
         if ncol(ix) > 0 then al = min(al, min(-z[ix]/dz[ix]));
         ix  = loc(dmu < 0);
         if ncol(ix) > 0 then al = min(al, min(-mu[ix]/dmu[ix]));
         /* Mehrotra centring parameter (affine gap / current gap)^3. */
         sg  = ((sum((z + al*dz)#(mu + al*dmu)) / nz) / gap)##3;
         /* corrector step */
         rcv = -z#mu - dz#dmu + sg*gap;
         r1  = -rd + rcv/z;
         dy  = solve(Mn, rp - Am*(r1/Wv));
         dz  = (Am`*dy + r1) / Wv;
         dmu = (rcv - mu#dz) / z;
         al  = 1;
         ix  = loc(dz < 0);
         if ncol(ix) > 0 then al = min(al, min(-z[ix]/dz[ix]));
         ix  = loc(dmu < 0);
         if ncol(ix) > 0 then al = min(al, min(-mu[ix]/dmu[ix]));
         al  = min(1, 0.995*al);   /* stay strictly inside z, mu > 0 */
         z   = z  + al*dz;
         y   = y  + al*dy;
         mu  = mu + al*dmu;
      end;
   end;
   epOut = ep;
   edOut = ed;
   egOut = eg;
   xOut = z[1:n] <> 0;   /* clip round-off below 0 */
finish;

/* Input: 110 x 192 matrix, each column a column-major vec of a 10 x 11 RMM. */
use code.Tmatrix;
read all var _NUM_ into P_all;
close code.Tmatrix;

inputValid = modeValid;
if nrow(P_all) ^= nDim then do;
   print "FATAL: Expected 110 rows in CODE.TMATRIX." (nrow(P_all));
   inputValid = 0;
end;
if ncol(P_all) ^= 192 then do;
   print "FATAL: Expected 192 columns (Jan 2004 - Dec 2019) in CODE.TMATRIX." (ncol(P_all));
   inputValid = 0;
end;
if countmiss(P_all) > 0 then do;          /* H7: COUNTMISS, not NMISS */
   print "FATAL: Missing values in CODE.TMATRIX.";
   inputValid = 0;
end;

if inputValid then do;
   T_all = ncol(P_all);
   T = min(int(T_all*Train)+1,T_all-1);     /* 154 training months          */
   T_test = T_all-T;                         /* 38 test months               */
   P_train = P_all[,1:T];
   P_test = P_all[,(T+1):T_all];
   if nrow(P_train)^=nDim | ncol(P_train)^=154 | nrow(P_test)^=nDim | ncol(P_test)^=38 then do;
      print "FATAL: Unexpected split dimensions." T T_test;
      inputValid = 0;
   end;
   if min(P_all) < -1e-10 | max(P_all) > 1+1e-10 then do;
      print "FATAL: Input entries outside [0,1].";
      inputValid = 0;
   end;
end;

if inputValid then do;
   if verbose=1 then do;
      print "ALGORITHM 2 INPUT (rows, T_all, T_train, T_test)";
      print (nrow(P_all)) T_all T T_test;
   end;

/* ------------------------------------------------------------------------- */
/* S4. ALGORITHM 1 CONSTRAINTS (verbatim from v2.4 / original Algorithm One) */
/*     Dictionary atoms: d_k >= 0, each of the 10 rows of vec^-1(d_k) sums   */
/*     to 1 (scon), economic ordering of cumulative row tails (econ).        */
/*     Coding coefficients: alpha >= 0 (blcA).                               */
/* ------------------------------------------------------------------------- */
/* ---------------------- ALGORITHM 1 CONSTRAINTS --------------------------- */
/* Exact constraint layout from the controlling OG source. */

nR = R-1;
Irm = I(nR);
zrm = J(nR,1,0);

/* Columns 1..nDim: coefficients on vec(d_k) (column-major 10 x 11); last */
/* two columns: operator (0 '=', -1 '<=') and right-hand side.            */
/* Diff (9 x 10): row i minus row i+1.                                    */
Diff = (I(R-2) || J(R-2,1,0))
       - (J(R-2,1,0) || I(R-2));

/* scon: each of the 10 row sums of the atom equals 1.                    */
scon = repeat(Irm,1,R)
       || J(nR,1,0)
       || J(nR,1,1);

/* econ: block jj applies Diff to the tail sums over columns jj..R, i.e.  */
/* tail sum of row i <= tail sum of row i+1 (9 rows per block).           */
econ = repeat(Diff,1,R)
       || J(R-2,1,-1)
       || J(R-2,1,0);

do jj = 2 to R;
   EconBlock = J(R-2,(R-1)*(jj-1),0)
               || repeat(Diff,1,R-jj+1)
               || J(R-2,1,-1)
               || J(R-2,1,0);

   econ = econ // EconBlock;
end;

/* v3.4 E1: ECONROWS=90 drops the jj=1 block (first R-2 = 9 rows). Those   */
/* rows equal Diff applied to the full row sums, which scon fixes at 1, so  */
/* they are always satisfied with equality and are linearly dependent on    */
/* scon: same feasible set, same QP solutions, no degenerate extra rows.    */
econRows = &CELLECON;            /* N2: layout of this attempt */
if econRows=90 then econ = econ[(R-1):nrow(econ),];
file log;
nEconOut = nrow(econ);
put "A2CONSTRAINTS econRows=" nEconOut;

/* Bound rows: lower bound 0 and no upper bound on each entry of d_k.     */
blcBoundsD = (J(1,nDim,0) // J(1,nDim,.))
             || J(2,2,.);

blcD = blcBoundsD // scon // econ;

/* v4.5 N5: constraint coefficients for A2DQP (9 redundant jj=1 rows not used). */
sconI = scon[,1:nDim];
econI = econ[,1:nDim];
if nrow(econI) = 9*R then econI = econI[(R-1):nrow(econI),];

blcA = J(2,T,.);
blcA[1,] = 0;

opt = {0 0};

/* REGMAT is defined at top level above (G4). */

runID=0;
configID=0;

do ik = 1 to ncol(Kgrid);
   K = Kgrid[ik];
   do il = 1 to ncol(LamGrid);
      lambda = LamGrid[il];
      configID = configID+1;

      do seedID=1 to nSeeds;
      runID=runID+1;
      runSeed=seedList[seedID];
      skipCell = 0;
      if resume=1 then if ncol(loc(doneCfg=configID))>0 then skipCell=1;
      if configID<cellFrom | configID>cellTo then skipCell=2;   /* F1 */
      if skipCell=2 then do;
      end;
      else if skipCell=1 then do;
         nSkipped = nSkipped + 1;
         file log;
         put "A2SKIP cfg=" configID " K=" K " lambda=" lambda " (already recorded; RESUME=1)";
      end;
      else do;   /* R1: cell body */
      startDT = datetime();

      if verbose=1 then
         print "START ALGORITHM 2 RUN:" runMode runID configID K lambda seedID runSeed;
      file log;
      put "A2RUNSTART run=" runID " of " expectedRuns " cfg=" configID " K=" K
          " lambda=" lambda " seedID=" seedID " seed=" runSeed " stopRule=" stopRule;

/* ------------------------------------------------------------------------- */
/* S5. ALGORITHM 2 LINE 1 - FIT ALGORITHM 1 ON P_train                       */
/*     Initialisation (v2.4): random stream re-initialised with this seed    */
/*     (CALL RANDSEED with reinit=1); atoms = K training columns drawn with  */
/*     replacement; codings ~ Uniform(0,1); w = 1.                           */
/* ------------------------------------------------------------------------- */
      call randseed(runSeed,1);
      D = P_train[, int(randfun(K,"uniform")*T)+1];
      A = randfun(K||T,"uniform");
      w = J(K,1,1);
      rcLast=.;
      failIter=.;
      failAtom=.;
      failType=0;
      tolIter=.;
      /* v4.6 I6: dictionary-solver diagnostics of this run */
      ipmCalls=0; ipmNC=0; ipmKeep=0; ipmZero=0; ipmMaxIt=0;
      ipmMaxEp=0; ipmMaxEd=0; ipmMaxEg=0;

      status=1;
      converged=0;
      nIter=0;
      relChange=.;
      objHist=J(maxIter+1,1,.);

/* S6. Alternating optimisation, verbatim from v2.4 except the final stopping */
/*     line (TOL: identical to v2.4; FIXED: no early stop, see after loop).   */
      Resid = P_train-D*A;

      objHist[1] = sum(Resid##2);

      do kk=1 to K;
         Rtmp=regmat(w[kk],T);
         objHist[1]=objHist[1]
                     +lambda*A[kk,]*Rtmp*A[kk,]`;
      end;

      objInitial=objHist[1];

/* ------------------- ALGORITHM 1: ALTERNATING DL ------------------------- */
	

	 do iter=1 to maxIter;

         if status=1 & converged=0 then do;

            /* v4.1 A1: paper Algorithm 1 lines 3-4 - dictionary update FIRST. */
            if a1DAW=1 then do;
            do kk=1 to K;

               if status=1 then do;

                  idxOther=loc((1:K)^=kk);

                  if ncol(idxOther)>0 then
                     Pk=P_train-D[,idxOther]*A[idxOther,];
                  else Pk=P_train;

                  ak=A[kk,];

                  /* NLPQUA form of Eq. (10): H = 2||a_k||^2 I, c = -2 P_k a_k`. */
                  H_D=2*sum(ak##2)*I(nDim);
                  c_D=-2*Pk*ak`;
                  d0=D[,kk];

                  if diag=1 then do;
                     file log;
                     put "A2CALL run=" runID " cfg=" configID " seed=" runSeed
                         " it=" iter " kk=" kk " upd=D";
                  end;
                  if dSolverIPM=1 then do;          /* v4.5 N5/N6, v4.6 I1-I3, I6 */
                     sD = ssq(ak);
                     if sD > 0 then do;
                        call a2dqp(dres, ipmIt, ipmFl, ipmEp, ipmEd, ipmEg,
                                   sD, -(Pk*ak`), sconI, econI, cellReg);
                        ipmCalls = ipmCalls + 1;
                        ipmMaxIt = max(ipmMaxIt, ipmIt);
                        ipmMaxEp = max(ipmMaxEp, ipmEp);
                        ipmMaxEd = max(ipmMaxEd, ipmEd);
                        ipmMaxEg = max(ipmMaxEg, ipmEg);
                        if ipmFl = 0 then rc = 1;
                        else do;
                           ipmNC = ipmNC + 1;
                           dOld = D[,kk];
                           if min(dOld) >= -1e-8 & max(abs(sconI*dOld - 1)) <= 1e-8 &
                              max(econI*dOld) <= 1e-8 then do;
                              dres = dOld;      /* I3: keep the feasible atom */
                              rc = 3;
                              ipmKeep = ipmKeep + 1;
                           end;
                           else rc = -91;
                        end;
                     end;
                     else do;
                        dres = D[,kk];
                        rc = 2;
                        file log;
                        put "A2ZEROCODING run=" runID " cfg=" configID " it=" iter " kk=" kk " (atom kept)";
                        ipmZero = ipmZero + 1;
                     end;
                  end;
                  else call nlpqua(rc,dres,H_D,d0,opt,blcD,tc,,,c_D);
                  rcLast=rc;
                  if diag=1 | rc<=0 then do;
                     file log;
                     put "A2DONE run=" runID " cfg=" configID " it=" iter
                         " kk=" kk " upd=D rc=" rc;
                  end;

                  if rc>0 then do;
                     D[,kk]=shape(dres,nDim,1);
                     if min(D[,kk]) < -1e-8 |
                        max(abs(scon[,1:nDim]*D[,kk]-1)) > 1e-8 |
                        max(econ[,1:nDim]*D[,kk]) > 1e-8 then do;
                        status=0; failIter=iter; failAtom=kk;
                        failType=2; rcLast=-99;
                        print "DICTIONARY FEASIBILITY CHECK FAILED:" runID iter kk;
                     end;
                  end;
                  else do;
                     status=0; failIter=iter; failAtom=kk; failType=2;
                     print "DICTIONARY UPDATE FAILED (NLPQUA rc, or -91 = IPM not converged):"
                           runID configID seedID iter kk rc;
                  end;

               end;
            end;

            end;

            /* A updates: one nonnegative coding row at a time. */
            do kk=1 to K;

               if status=1 then do;

                  idxOther=loc((1:K)^=kk);

                  if ncol(idxOther)>0 then
                     Pk=P_train-D[,idxOther]*A[idxOther,];
                  else Pk=P_train;

                  dk=D[,kk];

                  /* Eq. (13): H = 2||d_k||^2 I + 2 lambda R_k, c = -2 P_k` d_k. */
                  H_A=2*sum(dk##2)*I(T)
                      +2*lambda*regmat(w[kk],T);
                  H_A=(H_A+H_A`)/2;                 /* v4.6 I4: exact symmetry */

                  c_A=-2*(dk`*Pk)`;
                  a0=A[kk,]`;

                  if diag=1 then do;
                     file log;
                     put "A2CALL run=" runID " cfg=" configID " seed=" runSeed
                         " it=" iter " kk=" kk " upd=A";
                  end;
                  call nlpqua(rc,ares,H_A,a0,opt,blcA,tc,,,c_A);
                  rcLast=rc;
                  if diag=1 | rc<=0 then do;
                     file log;
                     put "A2DONE run=" runID " cfg=" configID " it=" iter
                         " kk=" kk " upd=A rc=" rc;
                  end;

                  if rc>0 then do;
                     A[kk,]=shape(ares,1,T);
                     if min(A[kk,]) < -1e-8 then do;
                        status=0; failIter=iter; failAtom=kk;
                        failType=1; rcLast=-99;
                        print "CODING FEASIBILITY CHECK FAILED:" runID iter kk;
                     end;
                  end;
                  else do;
                     status=0; failIter=iter; failAtom=kk; failType=1;
                     print "NLPQUA CODING UPDATE FAILED:"
                           runID configID seedID iter kk rc;
                  end;

               end;
            end;

            /* D updates after the codings (A1ORDER=ADW, lecturer and authors order). */
            if a1DAW=0 then do;
            do kk=1 to K;

               if status=1 then do;

                  idxOther=loc((1:K)^=kk);

                  if ncol(idxOther)>0 then
                     Pk=P_train-D[,idxOther]*A[idxOther,];
                  else Pk=P_train;

                  ak=A[kk,];

                  /* NLPQUA form of Eq. (10): H = 2||a_k||^2 I, c = -2 P_k a_k`. */
                  H_D=2*sum(ak##2)*I(nDim);
                  c_D=-2*Pk*ak`;
                  d0=D[,kk];

                  if diag=1 then do;
                     file log;
                     put "A2CALL run=" runID " cfg=" configID " seed=" runSeed
                         " it=" iter " kk=" kk " upd=D";
                  end;
                  if dSolverIPM=1 then do;          /* v4.5 N5/N6, v4.6 I1-I3, I6 */
                     sD = ssq(ak);
                     if sD > 0 then do;
                        call a2dqp(dres, ipmIt, ipmFl, ipmEp, ipmEd, ipmEg,
                                   sD, -(Pk*ak`), sconI, econI, cellReg);
                        ipmCalls = ipmCalls + 1;
                        ipmMaxIt = max(ipmMaxIt, ipmIt);
                        ipmMaxEp = max(ipmMaxEp, ipmEp);
                        ipmMaxEd = max(ipmMaxEd, ipmEd);
                        ipmMaxEg = max(ipmMaxEg, ipmEg);
                        if ipmFl = 0 then rc = 1;
                        else do;
                           ipmNC = ipmNC + 1;
                           dOld = D[,kk];
                           if min(dOld) >= -1e-8 & max(abs(sconI*dOld - 1)) <= 1e-8 &
                              max(econI*dOld) <= 1e-8 then do;
                              dres = dOld;      /* I3: keep the feasible atom */
                              rc = 3;
                              ipmKeep = ipmKeep + 1;
                           end;
                           else rc = -91;
                        end;
                     end;
                     else do;
                        dres = D[,kk];
                        rc = 2;
                        file log;
                        put "A2ZEROCODING run=" runID " cfg=" configID " it=" iter " kk=" kk " (atom kept)";
                        ipmZero = ipmZero + 1;
                     end;
                  end;
                  else call nlpqua(rc,dres,H_D,d0,opt,blcD,tc,,,c_D);
                  rcLast=rc;
                  if diag=1 | rc<=0 then do;
                     file log;
                     put "A2DONE run=" runID " cfg=" configID " it=" iter
                         " kk=" kk " upd=D rc=" rc;
                  end;

                  if rc>0 then do;
                     D[,kk]=shape(dres,nDim,1);
                     if min(D[,kk]) < -1e-8 |
                        max(abs(scon[,1:nDim]*D[,kk]-1)) > 1e-8 |
                        max(econ[,1:nDim]*D[,kk]) > 1e-8 then do;
                        status=0; failIter=iter; failAtom=kk;
                        failType=2; rcLast=-99;
                        print "DICTIONARY FEASIBILITY CHECK FAILED:" runID iter kk;
                     end;
                  end;
                  else do;
                     status=0; failIter=iter; failAtom=kk; failType=2;
                     print "DICTIONARY UPDATE FAILED (NLPQUA rc, or -91 = IPM not converged):"
                           runID configID seedID iter kk rc;
                  end;

               end;
            end;

            end;

            /* w updates. WMETHOD=REMARK1 (default): normalised estimate, paper  */
            /* Remark 1 (authors implementation). WMETHOD=EQ8: Equation (8).     */
            if status=1 then do;

               do kk=1 to K;

                  ak=A[kk,]`;
                  abar=mean(ak);

                  x=ak[1:T-1]-abar;
                  y=ak[2:T]-abar;

                  /* WMETHOD=EQ8: least-squares AR(1) slope of the centred coding; */
                  /* otherwise sum(xy)/sqrt(sum(x^2)sum(y^2)) (Remark 1 form). */
                  if wEq8=1 then do;
                     denW=sum(x##2);
                     if denW>0 then w[kk]=sum(x#y)/denW;
                     else if status=1 then do;      /* Eq. (8) undefined */
                        status=0; failIter=iter; failAtom=kk; failType=3;
                        print "EQUATION (8) UNDEFINED (constant coding row):" runID iter kk;
                     end;
                  end;
                  else do;
                     denW=sqrt(sum(x##2)*sum(y##2));
                     if denW>1e-12 then
                        w[kk]=sum(x#y)/denW;
                     else
                        w[kk]=0;
                  end;

               end;

               Resid=P_train-D*A;
               objNow=sum(Resid##2);

               do kk=1 to K;
                  Rtmp=regmat(w[kk],T);
                  objNow=objNow
                         +lambda*A[kk,]*Rtmp*A[kk,]`;
               end;

               objHist[iter+1]=objNow;

               relChange=abs(objNow-objHist[iter])/
                         max(1,abs(objHist[iter]));

               nIter=iter;

               if mod(iter,50)=0 then do;
                  if verbose=1 then
                     print "PROGRESS config/iteration/objective:"
                           configID iter objNow;
                  file log;
                  put "A2PROG run=" runID " it=" iter " obj=" objNow " relChange=" relChange;
               end;

               if relChange<tol & tolIter=. then tolIter=iter;
               if relChange<tol & stopRule="TOL" then converged=1;   /* v2.4 rule */

            end;
         end;
      end;

      /* FIXED rule: the fit is complete when all N iterations ran. */
      if stopRule="FIXED" & status=1 & nIter=fixedN then converged=1;

/* ------------------------------------------------------------------------- */
/* S7. FIT DIAGNOSTICS AND ALGORITHM 2 LINES 2-4                             */
/*     reasonCode: 0 valid; 1 solver/feasibility failure; 2 no completed     */
/*     iteration; 3 rank-deficient D; 4 invalid projection (missing values   */
/*     or orthogonality error); 5 invalid component (sigma2<=0, |w|>=1,      */
/*     Var=0 or non-finite ell); 6 stopping rule not met; 7 non-finite       */
/*     objective/RMSE; 8 dimension mismatch.                                 */
/* ------------------------------------------------------------------------- */
      objFinal=.; trainRMSE=.; rawL=.; minusL=.; valid=0; reasonCode=0;
      minATrain=.; maxNegD=.; maxRowSumErr=.; maxEconViol=.;
      gramMinEig=.; gramMaxEig=.; gramCond=.; rankD=.;
      testProjRMSE=.; maxOrthRel=.; nNegTest=.; minTestCoef=.;
      projDone=0;
      nTrans = T_test-1;                         /* 37 transitions          */
      compRun=J(K,17,.);
      compN=0;

      if status=0 then reasonCode=1;
      else if nIter=0 then do;
         status=0;
         reasonCode=2;
      end;

      if status=1 then do;
         /* Dimension checks on the fitted objects. */
         if nrow(D)^=nDim | ncol(D)^=K | nrow(A)^=K | ncol(A)^=T | nrow(w)^=K then do;
            status=0; reasonCode=8;
            print "FATAL: fitted object dimensions are wrong." runID;
         end;
      end;

      if status=1 then do;
         /* Objective (paper Eq. 4) and per-entry training RMSE. */
         Resid=P_train-D*A;
         objFinal=sum(Resid##2);
         do kk=1 to K;
            Rtmp=regmat(w[kk],T);
            objFinal=objFinal+lambda*A[kk,]*Rtmp*A[kk,]`;
         end;
         trainRMSE=sqrt(sum((P_train-D*A)##2)/(nDim*T));
         /* Feasibility of the fitted atoms and codings. */
         minATrain=min(A);
         maxNegD=max(0,-min(D));
         maxRowSumErr=max(abs(scon[,1:nDim]*D - 1));
         maxEconViol=max(0, max(econ[,1:nDim]*D));
         if nmiss(objFinal,trainRMSE)>0 then do;
            status=0; reasonCode=7;
         end;
      end;

      if status=1 & converged=0 then reasonCode=6;   /* fit kept, not valid */

      /* --------------- ALGORITHM 2 LINE 2: A_test = Proj_D(P_test) ---------- */
      /* Orthogonal (unconstrained least-squares) projection onto span(D).     */
      /* Computed for every fit with status=1; validity is decided below.      */
      if status=1 then do;
         Gram=D`*D;                                  /* K x K               */
         /* D must have full column rank for the projection to be unique. */
         call eigen(eigVal,eigVec,Gram);
         gramMinEig=min(eigVal);
         gramMaxEig=max(eigVal);
         rankD=sum(eigVal>1e-10*max(1,gramMaxEig));
         if gramMinEig>0 then gramCond=gramMaxEig/gramMinEig;

         if gramMinEig<=1e-10*max(1,gramMaxEig) then do;
            status=0;
            reasonCode=3;
         end;
         else do;
            A_test=solve(Gram,D`*P_test);            /* K x T_test          */
            projDone=1;
            if countmiss(A_test)>0 | nrow(A_test)^=K | ncol(A_test)^=T_test then do;  /* H7 */
               status=0;
               reasonCode=4;
            end;
            else do;
               Etest=P_test-D*A_test;                 /* projection residual */
               testProjRMSE=sqrt(ssq(Etest)/(nDim*T_test));
               maxOrthRel=max(abs(D`*Etest))/max(1,max(abs(D`*P_test)));
               nNegTest=sum(A_test<0);
               minTestCoef=min(A_test);
               if maxOrthRel>1e-6 then do;           /* not orthogonal      */
                  status=0;
                  reasonCode=4;
               end;
            end;
         end;
      end;

      /* --------------- ALGORITHM 2 LINES 3-4: ell_k and L --------------------- */
      if status=1 then do;
         rawL=0;
         do kk=1 to K;
            alphaTrain=A[kk,];                         /* 1 x T              */
            alphaBar=sum(alphaTrain)/T;                /* scalar mean        */
            varTrain=sum((alphaTrain-alphaBar)##2)/T;  /* divisor T (ddof 0) */
            /* Stationary AR(1) alpha_{t+1} = mu + w*alpha_t + e: mean mu/(1-w) and */
            /* variance sigma2/(1-w^2) are matched to the training coding, which */
            /* needs |w| < 1 (checked below). */
            muHat=alphaBar*(1-w[kk]);
            sigma2Hat=varTrain*(1-w[kk]##2);
            sigmaHat=.;
            ell=.;
            testSSE=.;
            componentValid=1;

            if varTrain<=0 then componentValid=0;
            if sigma2Hat<=1e-12 then componentValid=0;
            if abs(w[kk])>=1 then componentValid=0;

            if componentValid=1 then do;
               sigmaHat=sqrt(sigma2Hat);
               testResidual=A_test[kk,2:T_test]
                   -muHat
                   -w[kk]*A_test[kk,1:(T_test-1)];      /* 37 transitions     */
               testSSE=sum(testResidual##2);
               /* Gaussian log-likelihood of the 37 test transitions, without the */
               /* constant -(37/2)*log(2*pi). */
               ell=-testSSE/(2*sigma2Hat)
                   -(T_test-1)*log(sigmaHat);
               if nmiss(ell)>0 then componentValid=0;
            end;

            compN=compN+1;
            compRun[compN,]=runID||configID||K||lambda||seedID||runSeed||kk||
               alphaBar||varTrain||w[kk]||muHat||sigma2Hat||sigmaHat||nTrans||
               testSSE||ell||componentValid;

            if componentValid=1 then rawL=rawL+ell;
            else if reasonCode=0 then reasonCode=5;
         end;

         if reasonCode=0 then do;
            rawL=rawL/K;                   /* L = (1/K) sum_k ell_k          */
            minusL=-rawL;                  /* the authors code returns this  */
            valid=1;
         end;
         else do;
            rawL=.;
            minusL=.;
         end;
      end;

/* ------------------------------------------------------------------------- */
/* S8. CHECKPOINT THIS RUN (written immediately; survives later failures)    */
/* ------------------------------------------------------------------------- */
      endDT = datetime();

      metaRow=runID||configID||K||lambda||seedID||runSeed||stopRuleCode||fixedN||
              tol||maxIter||R||nDim||T_all||T||T_test||startDT||endDT||(endDT-startDT)||
              status||converged||tolIter||nIter||objHist[1]||objFinal||trainRMSE||
              minATrain||maxNegD||maxRowSumErr||maxEconViol||gramMinEig||gramMaxEig||
              gramCond||rankD||testProjRMSE||maxOrthRel||nNegTest||minTestCoef||
              rawL||minusL||valid||reasonCode||rcLast||failIter||failAtom||failType;
      edit a2out.DL46_A2_RunMeta_N;
      append from metaRow;
      close a2out.DL46_A2_RunMeta_N;

      /* Objective trace: Iter 0 = initial objective, then one row per sweep. */
      hist=J(nIter+1,4,.);
      hist[,1]=runID;
      hist[,2]=t(0:nIter);
      hist[,3]=objHist[1:(nIter+1)];
      if nIter>0 then
         hist[2:(nIter+1),4]=abs(objHist[2:(nIter+1)]-objHist[1:nIter])/
                             (abs(objHist[1:nIter])<>1);
      edit a2out.DL46_A2_ObjHistory;
      append from hist;
      close a2out.DL46_A2_ObjHistory;

      /* Fitted dictionary and training codings (any fit that completed).    */
      if nIter>0 & failType=0 then do;
         dictRun=J(K*nDim,9,.);
         aTrainRun=J(K*T,10,.);
         q=0;
         do kk=1 to K;
            do jj=1 to nDim;
               q=q+1;
               dictRun[q,]=runID||configID||K||lambda||seedID||runSeed||
                           kk||jj||D[jj,kk];
            end;
         end;
         q=0;
         do kk=1 to K;
            do tt=1 to T;
               q=q+1;
               aTrainRun[q,]=runID||configID||K||lambda||seedID||runSeed||
                             1||kk||tt||A[kk,tt];
            end;
         end;
         edit a2out.DL46_A2_Dictionary;
         append from dictRun;
         close a2out.DL46_A2_Dictionary;
         edit a2out.DL46_A2_Codings;
         append from aTrainRun;
         close a2out.DL46_A2_Codings;
      end;

      /* Projected test codings whenever the projection was computed.        */
      if projDone=1 then do;
         aTestRun=J(K*T_test,10,.);
         q=0;
         do kk=1 to K;
            do tt=1 to T_test;
               q=q+1;
               aTestRun[q,]=runID||configID||K||lambda||seedID||runSeed||
                            2||kk||tt||A_test[kk,tt];
            end;
         end;
         edit a2out.DL46_A2_Codings;
         append from aTestRun;
         close a2out.DL46_A2_Codings;
      end;

      if compN>0 then do;
         compSave=compRun[1:compN,];
         edit a2out.DL46_A2_Component;
         append from compSave;
         close a2out.DL46_A2_Component;
      end;

      /* v4.6 I6: solver diagnostics of this run (before the Grid row).       */
      diagRow=runID||configID||K||lambda||dSolverIPM||cellReg||cellAtt||
              ipmCalls||ipmNC||ipmKeep||ipmZero||ipmMaxIt||ipmMaxEp||ipmMaxEd||
              ipmMaxEg||tolIter||nIter||status||valid;
      edit a2out.DL46_A2_SolverDiag;
      append from diagRow;
      close a2out.DL46_A2_SolverDiag;

      /* R2: the DL46_A2_Grid row is written last; it marks a complete run.  */
      gridRow=runID||configID||K||lambda||seedID||runSeed||status||converged||
              nIter||objFinal||trainRMSE||rawL||minusL||valid||reasonCode||
              rcLast||failIter||failAtom||failType;
      edit a2out.DL46_A2_Grid;
      append from gridRow;
      close a2out.DL46_A2_Grid;

      runsDone = runsDone + 1;
      if valid=1 then nValidRuns = nValidRuns + 1;
      file log;
      put "A2RUNEND run=" runID " of " expectedRuns " cfg=" configID " K=" K " lambda=" lambda
          " seedID=" seedID " seed=" runSeed " status=" status " converged=" converged
          " iter=" nIter " tolIter=" tolIter " obj=" objFinal " trainRMSE=" trainRMSE
          " rawL=" rawL " valid=" valid " reason=" reasonCode " rc=" rcLast
          " failIter=" failIter " failAtom=" failAtom " failType=" failType
          " testProjRMSE=" testProjRMSE " orthRel=" maxOrthRel " nNegTest=" nNegTest;
      if verbose=1 then
         print "DONE ALGORITHM 2 RUN:" runID configID K lambda seedID runSeed
               status converged nIter objFinal rawL valid reasonCode
               rcLast failIter failAtom failType;

      end; /* R1: cell body */
      end; /* seedID */
   end;
end;

file log;
put "A2SUMMARY runsDone=" runsDone " of " expectedRuns " validRuns=" nValidRuns
    " skippedAlreadyRecorded=" nSkipped;
if verbose=1 then
   print "ALGORITHM 2 RUN MODE FINISHED:" runMode stopRule runsDone nValidRuns;
end; /* end valid-input execution block */
else print "ALGORITHM 2 NOT RUN: input validation failed.";
/* F4: notes back on before QUIT, so the step-termination notes are shown. */
options notes;
quit;
%a2_notes(ON);
%mend a2_imlstep;

/* ------------------------------------------------------------------------- */
/* F1-F3. RUN DRIVER                                                         */
/*   BASELINE/TEST5: one IML step for all runs (as before).                  */
/*   GRIDSMOKE/GRID: one IML step per ConfigID. After each step the cell is  */
/*   checked; a cell without a DL46_A2_Grid row is recorded as INVALID with  */
/*   ReasonCode 9 and the loop continues. Every attempt is audited.          */
/* ------------------------------------------------------------------------- */
%macro a2_postcell(c, k, lam, t0, steperr, stepcc);
   %local got;
   %let got=0;
   proc sql noprint;
      select count(*) into :got trimmed from a2out.DL46_A2_Grid where ConfigID=&c;
   quit;
   %if &got=0 %then %do;
      %put WARNING: A2CRASH cfg=&c K=&k lambda=&lam: PROC IML step ended before the cell was recorded;
      %put WARNING: A2CRASH cfg=&c SYSERR=&steperr SYSCC=&stepcc. Recorded as INVALID ReasonCode 9. Continuing.;
      proc sql noprint;
         delete from a2out.DL46_A2_RunMeta_N  where RunID=&c;
         delete from a2out.DL46_A2_Component  where RunID=&c;
         delete from a2out.DL46_A2_Dictionary where RunID=&c;
         delete from a2out.DL46_A2_Codings    where RunID=&c;
         delete from a2out.DL46_A2_ObjHistory where RunID=&c;
         delete from a2out.DL46_A2_SolverDiag where RunID=&c;
      quit;
      data work._a2m9;
         if 0 then set a2out.DL46_A2_RunMeta_N;
         call missing(of _all_);
         RunID=&c; ConfigID=&c; K=&k; Lambda=&lam; SeedID=1; Seed=20261029;
         StopRuleCode=2; FixedN=500; MaxIter=500; Tol=1e-5; R=11; Dim=110;
         T_all=192; T_train=154; T_test=38;
         StartDT=&t0; EndDT=datetime(); Seconds=EndDT-StartDT;
         Status=0; Converged=0; Valid=0; ReasonCode=9; FailType=9;
         output;
         stop;
      run;
      proc append base=a2out.DL46_A2_RunMeta_N data=work._a2m9; run;
      data work._a2g9;
         if 0 then set a2out.DL46_A2_Grid;
         call missing(of _all_);
         RunID=&c; ConfigID=&c; K=&k; Lambda=&lam; SeedID=1; Seed=20261029;
         Status=0; Converged=0; Valid=0; ReasonCode=9; FailType=9;
         output;
         stop;
      run;
      proc append base=a2out.DL46_A2_Grid data=work._a2g9; run;
   %end;
   data work._a2att;
      length Build $24 Source $40 Outcome $32 ErrText WarnText $256;
      set a2out.DL46_A2_Grid(where=(ConfigID=&c));
      Build="&BUILD"; Source='this run';
      if ReasonCode=9 then Outcome='STEP ENDED EARLY (reason 9)';
      else if Valid=1 then Outcome='VALID';
      else Outcome='INVALID (reason '||put(ReasonCode,1.)||')';
      AttemptStart=&t0; AttemptEnd=datetime();
      StepSYSERR=&steperr; StepSYSCC=&stepcc;
      /* SYSCC was reset before this cell, so these texts belong to it.   */
      /* N3: only error text that appeared during this cell's step.      */
      if &stepcc>4 then do;
         if symget('SYSERRORTEXT') ne symget('A2ERRPRE') then ErrText=symget('SYSERRORTEXT');
         else ErrText='(no new ERROR text during this step; SAS kept the text of an earlier step)';
      end;
      else ErrText='';
      EconRowsUsed=&CELLECON; Attempt=&CELLATT; RegUsed=&CELLREG;
      if &stepcc>0 then WarnText=symget('SYSWARNINGTEXT'); else WarnText='';
      keep Build Source Outcome ConfigID K Lambda Valid ReasonCode RC FailIter
           FailAtom FailType Iterations RawL Objective AttemptStart AttemptEnd
           StepSYSERR StepSYSCC ErrText WarnText EconRowsUsed Attempt RegUsed;
   run;
   proc append base=a2out.DL46_A2_GridAttempts data=work._a2att force; run;
%mend a2_postcell;

/* N2: record a crashed first attempt, remove its partial rows, and let the */
/* driver retry the cell with the other constraint layout.                  */
%macro a2_crashattempt(c, k, lam, t0, steperr, stepcc);
   %put WARNING: A2RETRY cfg=&c K=&k lambda=&lam: PROC IML step ended (SYSERR=&steperr) in attempt &CELLATT (ECONROWS=&CELLECON, REG=&CELLREG) - retrying.;
   proc sql noprint;
      delete from a2out.DL46_A2_RunMeta_N  where RunID=&c;
      delete from a2out.DL46_A2_Component  where RunID=&c;
      delete from a2out.DL46_A2_Dictionary where RunID=&c;
      delete from a2out.DL46_A2_Codings    where RunID=&c;
      delete from a2out.DL46_A2_ObjHistory where RunID=&c;
      delete from a2out.DL46_A2_SolverDiag where RunID=&c;
   quit;
   data work._a2att;
      length Build $24 Source $40 Outcome $32 ErrText WarnText $256;
      Build="&BUILD"; Source='this run';
      Outcome='STEP ENDED EARLY - RETRIED';
      ConfigID=&c; K=&k; Lambda=&lam; Valid=0; ReasonCode=9; RC=.; FailIter=.;
      FailAtom=.; FailType=9; Iterations=.; RawL=.; Objective=.;
      AttemptStart=&t0; AttemptEnd=datetime();
      StepSYSERR=&steperr; StepSYSCC=&stepcc;
      if symget('SYSERRORTEXT') ne symget('A2ERRPRE') then ErrText=symget('SYSERRORTEXT');
      else ErrText='(no new ERROR text during this step; SAS kept the text of an earlier step)';
      WarnText='';
      EconRowsUsed=&CELLECON; Attempt=&CELLATT; RegUsed=&CELLREG;
      output;
   run;
   proc append base=a2out.DL46_A2_GridAttempts data=work._a2att force; run;
%mend a2_crashattempt;

%macro a2_run;
   %local c k lam have t0 steperr stepcc qn got1;
   %global A2CELLFROM A2CELLTO CELLECON A2ERRPRE CELLREG CELLATT;
   %local natt att;
   %let CELLECON=&ECONROWS;
   %let CELLREG=%scan(&REGLIST,1,%str( ));
   %let CELLATT=1;
   /* v4.6 I5: number of attempts per cell */
   %if %upcase(&DSOLVER)=IPM %then %let natt=%sysfunc(countw(&REGLIST,%str( )));
   %else %if &ECONRETRY=1 %then %let natt=2;
   %else %let natt=1;
   %if &ISGRID=0 %then %do;
      %let A2CELLFROM=1;
      %let A2CELLTO=999999;
      %a2_imlstep;
   %end;
   %else %do;
      %do c=1 %to &EXPRUNS;
         %if %upcase(&RUNMODE)=GRIDSMOKE %then %do;
            %let k=3; %let lam=0.1;
         %end;
         %else %do;
            %let k=%eval(2 + (&c-1)/&NLAM);
            %let lam=%scan(&GRIDLAMS, %eval(%sysfunc(mod(%eval(&c-1),&NLAM))+1), %str( ));
         %end;
         %let have=0;
         proc sql noprint;
            select count(*) into :have trimmed from a2out.DL46_A2_Grid where ConfigID=&c;
         quit;
         %if %length(&CELLLIST)>0 and %sysfunc(indexw(%str( &CELLLIST ),&c))=0 %then
            %put NOTE: A2CELLLIST cfg=&c not in CELLLIST - not attempted in this run.;
         %else %if &have>0 %then %put NOTE: A2SKIP cfg=&c K=&k lambda=&lam already recorded (RESUME=1).;
         %else %do;
            %let A2CELLFROM=&c;
            %let A2CELLTO=&c;
            %let qn=&QUIETNOTES;
            %if %sysfunc(indexw(%str( &NOTESCELLS ),&c))>0 %then %let QUIETNOTES=0;
            %let CELLECON=&ECONROWS;
            /* v4.6 I5: attempt 1, then retries while the step ends early. */
            %do att=1 %to &natt;
               %let CELLATT=&att;
               %if %upcase(&DSOLVER)=IPM %then %let CELLREG=%scan(&REGLIST,&att,%str( ));
               %else %if &att=2 %then %do;
                  %if &ECONROWS=99 %then %let CELLECON=90;
                  %else %let CELLECON=99;
               %end;
               %let syscc=0;
               %let A2ERRPRE=%superq(SYSERRORTEXT);
               %let t0=%sysfunc(datetime());
               %a2_imlstep;
               %let steperr=&SYSERR;
               %let stepcc=&SYSCC;
               %let got1=0;
               proc sql noprint;
                  select count(*) into :got1 trimmed from a2out.DL46_A2_Grid where ConfigID=&c;
               quit;
               %if &got1>0 %then %let att=%eval(&natt+1);
               %else %if &att<&natt %then %do;
                  %a2_crashattempt(&c, &k, &lam, &t0, &steperr, &stepcc);
               %end;
            %end;
            %let QUIETNOTES=&qn;
            %a2_postcell(&c, &k, &lam, &t0, &steperr, &stepcc);
         %end;
      %end;
   %end;
%mend a2_run;
%a2_run;

/* ------------------------------------------------------------------------- */
/* S9. DERIVED TABLES (from the checkpoint tables only)                      */
/* ------------------------------------------------------------------------- */
%macro a2_derive;
   %if %sysfunc(exist(A2OUT.DL46_A2_RUNMETA_N)) %then %do;
      /* Run metadata with build, mode and software identification. */
      data a2out.DL46_A2_RunMeta;
         length Build $24 RunMode $10 StopRule $6 SASVersion $24;
         set a2out.DL46_A2_RunMeta_N;
         Build="&BUILD"; RunMode="&RUNMODE"; StopRule="&STOPRULE";
         SASVersion="&SYSVLONG"; EconRows=&ECONROWS; QPMaxIt=&QPMAXIT; QPMaxFu=&QPMAXFU;
         length GridLambda $8 A1Order $4 WMethod $8; GridLambda="&GRIDLAMBDA";
         A1Order="%upcase(&A1ORDER)"; WMethod="%upcase(&WMETHOD)";
         format StartDT EndDT datetime20.;
         label RawL="L = (1/K) sum ell_k (larger is better)"
               MinusL="-L (negative log-likelihood, authors' code)"
               MaxOrthRel="max|D'(P_test - D A_test)| / max(1, max|D'P_test|)"
               TolIter="first iteration with relative change < tol";
      run;
   %end;
   %if %sysfunc(exist(A2OUT.DL46_A2_COMPONENT)) %then %do;
      data a2out.DL46_A2_ARParams;    /* w_train, mu_hat, sigma2_hat, sigma_hat */
         set a2out.DL46_A2_Component;
         keep RunID ConfigID K Lambda Seed Atom wTrain MeanTrain VarTrain MuHat Sigma2Hat SigmaHat;
      run;
      data a2out.DL46_A2_Likelihood;  /* ell_k per component */
         set a2out.DL46_A2_Component;
         keep RunID ConfigID K Lambda Seed Atom NTrans TestSSE SigmaHat Ell Valid;
      run;
   %end;
   %if %sysfunc(exist(A2OUT.DL46_A2_DICTIONARY)) %then %do;
      proc sort data=a2out.DL46_A2_Dictionary out=work._a2d;
         by RunID Entry Atom;
      run;
      proc transpose data=work._a2d prefix=Atom
                     out=a2out.DL46_A2_D_Train_Wide(drop=_NAME_);
         by RunID Entry;
         id Atom;
         var Value;
      run;
   %end;
   %if %sysfunc(exist(A2OUT.DL46_A2_CODINGS)) %then %do;
      proc sort data=a2out.DL46_A2_Codings out=work._a2c;
         by RunID Split Time Atom;
      run;
      proc transpose data=work._a2c prefix=Atom out=work._a2cw(drop=_NAME_);
         by RunID Split Time;
         id Atom;
         var Alpha;
      run;
      /* Month labels: training t=1 is Jan 2004; test t=1 is Nov 2016.    */
      data a2out.DL46_A2_A_Train_Wide a2out.DL46_A2_A_Test_Wide;
         set work._a2cw;
         format Month monyy7.;
         if Split=1 then do;
            Month=intnx('month','01JAN2004'd,Time-1);
            output a2out.DL46_A2_A_Train_Wide;
         end;
         else do;
            Month=intnx('month','01NOV2016'd,Time-1);
            output a2out.DL46_A2_A_Test_Wide;
         end;
      run;
   %end;
%mend a2_derive;
%a2_derive;

/* ------------------------------------------------------------------------- */
/* S10. RUN STATUS: ZERO / PARTIAL / INVALID / COMPLETE (COMPLETE requires   */
/*      every expected run to be valid).                                     */
/* ------------------------------------------------------------------------- */
%macro a2_count;
   %global NRUNS NVALID A2STATUS;
   %let NRUNS=0; %let NVALID=0;
   %if %sysfunc(exist(A2OUT.DL46_A2_GRID)) %then %do;
      proc sql noprint;
         select count(*), coalesce(sum(Valid=1),0)
            into :NRUNS trimmed, :NVALID trimmed
            from a2out.DL46_A2_Grid;
      quit;
   %end;
   %if &NRUNS=0 %then %let A2STATUS=ZERO;
   %else %if &NRUNS<&EXPRUNS %then %let A2STATUS=PARTIAL;
   %else %if &NVALID<&EXPRUNS %then %let A2STATUS=ATTEMPTED_WITH_INVALID;
   %else %let A2STATUS=COMPLETE;
   %put NOTE: A2STATUS=&A2STATUS BUILD=&BUILD RUNMODE=&RUNMODE STOPRULE=&STOPRULE COMPLETED=&NRUNS EXPECTED=&EXPRUNS VALID=&NVALID;
   data a2out.DL46_A2_RunStatus;
      length Build $24 RunMode $10 StopRule $6 Status $24 GridLambda $8 A1Order $4 WMethod $8;
      GridLambda="&GRIDLAMBDA"; A1Order="%upcase(&A1ORDER)"; WMethod="%upcase(&WMETHOD)";
      Build="&BUILD"; RunMode="&RUNMODE"; StopRule="&STOPRULE"; EconRows=&ECONROWS;
      Expected=&EXPRUNS; Completed=&NRUNS; ValidRuns=&NVALID; Status="&A2STATUS";
   run;
%mend a2_count;
%a2_count;

/* ------------------------------------------------------------------------- */
/* S11. REGRESSION CHECK AGAINST THE RECORDED v2.4 SAS RESULTS               */
/*      Only meaningful for STOPRULE=TOL (the v2.4 rule). Expected values    */
/*      are copied from the v2.4 TEST5 SAS log (build A2-v2.4-20261107).     */
/* ------------------------------------------------------------------------- */
%macro a2_regcheck;
   /* v4.1 A2: BASELINE with the paper-literal Algorithm 1 is compared with  */
   /* the validated Algorithm 1 SAS run (2026-11-08, 99 rows, N=500).       */
   %if %upcase(&STOPRULE)=FIXED and (%upcase(&RUNMODE)=BASELINE or %upcase(&RUNMODE)=GRIDSMOKE) and %upcase(&A1ORDER)=DAW
       and %sysfunc(exist(A2OUT.DL46_A2_GRID)) %then %do;
      /* EQ8: validated Algorithm 1 SAS run (2026-11-08). REMARK1: Python      */
      /* reference for the same start (no SAS run yet), objective 11.132221.   */
      %if %upcase(&WMETHOD)=EQ8 %then %do; %let A2XOBJ=11.132223; %let A2XRMSE=0.0253948; %end;
      %else %do; %let A2XOBJ=11.132221; %let A2XRMSE=0.0253950; %end;
      proc sql;
         create table a2out.DL46_A2_RegCheck as
         select g.RunID, g.Seed, g.Valid, g.Iterations, 500 as ExpIter,
                g.Objective, &A2XOBJ as ExpObjective,
                g.TrainRMSE, &A2XRMSE as ExpTrainRMSE, g.RawL,
                case
                  when g.Valid=1 and g.Iterations=500 and abs(g.Objective-&A2XOBJ)<=1e-6
                       and abs(g.TrainRMSE-&A2XRMSE)<=1e-7 then 'MATCH'
                  when g.Valid=1 and g.Iterations=500 and abs(g.Objective-&A2XOBJ)<=1e-3
                       then 'CLOSE (within 1e-3)'
                  else 'DIFFERS - send log'
                end as RegResult length=28,
                &ECONROWS as EconRows label='Constraint rows in this run (the reference used 99)',
                "&RUNMODE" as RunMode length=12
         from a2out.DL46_A2_Grid as g
         where g.Seed=20261029 and g.K=3 and abs(g.Lambda-0.1)<1e-9;
      quit;
   %end;
   %else %if %upcase(&STOPRULE)=TOL and &ISGRID=0 and %upcase(&A1ORDER)=ADW and %upcase(&WMETHOD)=REMARK1
       and %sysfunc(exist(A2OUT.DL46_A2_GRID)) %then %do;
      /* G5: no DATALINES inside a macro (not allowed by SAS). */
      data work._a2exp;
         Seed=20261029; ExpValid=1; ExpIter=447; ExpObjective=11.010632; ExpTrainRMSE=0.0253442; ExpRawL=84.363765; ExpRC=.;   output;
         Seed=20261107; ExpValid=1; ExpIter=520; ExpObjective=11.015757; ExpTrainRMSE=0.0253654; ExpRawL=98.069373; ExpRC=.;   output;
         Seed=20261108; ExpValid=0; ExpIter=0;   ExpObjective=.;         ExpTrainRMSE=.;         ExpRawL=.;         ExpRC=-10; output;
         Seed=20261109; ExpValid=1; ExpIter=804; ExpObjective=11.013589; ExpTrainRMSE=0.0253391; ExpRawL=85.371470; ExpRC=.;   output;
         Seed=20261110; ExpValid=1; ExpIter=564; ExpObjective=11.015451; ExpTrainRMSE=0.0253571; ExpRawL=96.282648; ExpRC=.;   output;
      run;
      proc sql;
         create table a2out.DL46_A2_RegCheck as
         select g.RunID, g.Seed, g.Valid, e.ExpValid, g.Iterations, e.ExpIter,
                g.Objective, e.ExpObjective, g.TrainRMSE, e.ExpTrainRMSE,
                g.RawL, e.ExpRawL, g.RC, e.ExpRC,
                case
                  when g.Valid=1 and e.ExpValid=1
                       and g.Iterations=e.ExpIter
                       and abs(g.Objective-e.ExpObjective)<=1e-6
                       and abs(g.TrainRMSE-e.ExpTrainRMSE)<=1e-7
                       and abs(g.RawL-e.ExpRawL)<=1e-6 then 'MATCH'
                  when g.Valid=0 and e.ExpValid=0 and g.RC=e.ExpRC then 'MATCH (failure reproduced)'
                  else 'DIFFERS - send log'
                end as RegResult length=28,
                &ECONROWS as EconRows label='Constraint rows in this run (reference values were recorded with 99)'
         from a2out.DL46_A2_Grid as g inner join work._a2exp as e
              on g.Seed=e.Seed
         order by g.RunID;
      quit;
   %end;
   %else %put NOTE: A2 regression check skipped (no recorded SAS reference for these settings).;
%mend a2_regcheck;
%a2_regcheck;


/* ------------------------------------------------------------------------- */
/* S11b. GRID POST-PROCESSING (GRID and GRIDSMOKE only)                      */
/*   GridSpec      : the 54 planned cells (ConfigID order = K outer, lambda  */
/*                   inner, exactly as in the IML loop), paper Table 1 value */
/*                   (p.3444; missing = not reported/negative) and the       */
/*                   independent Python reference (NOT SAS output).          */
/*   GridSummary   : one row per planned cell, LEFT JOIN of the results, so  */
/*                   failed or never-run cells remain visible.               */
/*   GridValidation: completeness and numerical checks.                      */
/*   GridRanking   : all cells; RankL = rank of RawL among VALID cells only. */
/*   GridTableL / GridTablePaper: K x lambda matrices (cf. paper Table 1).   */
/* ------------------------------------------------------------------------- */
%macro a2_grid;
   %if &ISGRID=1 %then %do;
      /* V1: all 63 Table 1 cells; ConfigID follows the chosen lambda grid. */
      /* Python reference (not SAS): Algorithm 1 in the paper order (D, A,   */
      /* w) with Remark 1 w, quadprog, 90 rows, N=500, seed 20261029         */
      /* emulated (tools/grid63_dawr1.py). PyRefL missing = QP failed.       */
      data work._a2spec_all;
         length K Lambda Pos7 Pos6 PaperTableL PyRefObjective PyRefL PyRefFallbacks 8;
         K= 2; Lambda=0.01; Pos7=1; Pos6=1; PaperTableL=73.9; PyRefObjective=14.211284; PyRefL=76.7348; PyRefFallbacks=0; PyRefObjEQ8=14.211271; PyRefLEQ8=76.0580; PyRefStatEQ8=1; output;
         K= 2; Lambda=0.1; Pos7=2; Pos6=2; PaperTableL=68.3; PyRefObjective=14.324153; PyRefL=77.7325; PyRefFallbacks=0; PyRefObjEQ8=14.324007; PyRefLEQ8=80.0948; PyRefStatEQ8=1; output;
         K= 2; Lambda=0.5; Pos7=3; Pos6=.; PaperTableL=2.8; PyRefObjective=14.502421; PyRefL=44.2537; PyRefFallbacks=0; PyRefObjEQ8=14.501951; PyRefLEQ8=71.5078; PyRefStatEQ8=1; output;
         K= 2; Lambda=1; Pos7=4; Pos6=3; PaperTableL=.; PyRefObjective=14.608859; PyRefL=3.6223; PyRefFallbacks=0; PyRefObjEQ8=14.608249; PyRefLEQ8=63.2553; PyRefStatEQ8=1; output;
         K= 2; Lambda=3; Pos7=5; Pos6=4; PaperTableL=.; PyRefObjective=14.820010; PyRefL=-112.3872; PyRefFallbacks=0; PyRefObjEQ8=14.819753; PyRefLEQ8=50.9767; PyRefStatEQ8=1; output;
         K= 2; Lambda=5; Pos7=6; Pos6=5; PaperTableL=.; PyRefObjective=14.935476; PyRefL=-181.7283; PyRefFallbacks=0; PyRefObjEQ8=14.936662; PyRefLEQ8=47.3294; PyRefStatEQ8=1; output;
         K= 2; Lambda=10; Pos7=7; Pos6=6; PaperTableL=.; PyRefObjective=15.113587; PyRefL=-285.1112; PyRefFallbacks=0; PyRefObjEQ8=15.120629; PyRefLEQ8=43.2555; PyRefStatEQ8=1; output;
         K= 3; Lambda=0.01; Pos7=1; Pos6=1; PaperTableL=90.2; PyRefObjective=10.888792; PyRefL=78.9392; PyRefFallbacks=0; PyRefObjEQ8=10.888785; PyRefLEQ8=78.8152; PyRefStatEQ8=1; output;
         K= 3; Lambda=0.1; Pos7=2; Pos6=2; PaperTableL=98.7; PyRefObjective=11.132221; PyRefL=84.2072; PyRefFallbacks=0; PyRefObjEQ8=11.132223; PyRefLEQ8=85.3637; PyRefStatEQ8=1; output;
         K= 3; Lambda=0.5; Pos7=3; Pos6=.; PaperTableL=96.1; PyRefObjective=11.409469; PyRefL=74.9458; PyRefFallbacks=0; PyRefObjEQ8=11.410005; PyRefLEQ8=90.2358; PyRefStatEQ8=1; output;
         K= 3; Lambda=1; Pos7=4; Pos6=3; PaperTableL=85.4; PyRefObjective=11.523030; PyRefL=56.9051; PyRefFallbacks=0; PyRefObjEQ8=11.523500; PyRefLEQ8=89.6132; PyRefStatEQ8=1; output;
         K= 3; Lambda=3; Pos7=5; Pos6=4; PaperTableL=35.3; PyRefObjective=11.848462; PyRefL=18.8632; PyRefFallbacks=0; PyRefObjEQ8=11.847225; PyRefLEQ8=85.8435; PyRefStatEQ8=1; output;
         K= 3; Lambda=5; Pos7=6; Pos6=5; PaperTableL=.; PyRefObjective=12.107204; PyRefL=0.0830; PyRefFallbacks=0; PyRefObjEQ8=12.106110; PyRefLEQ8=83.5775; PyRefStatEQ8=1; output;
         K= 3; Lambda=10; Pos7=7; Pos6=6; PaperTableL=.; PyRefObjective=13.135231; PyRefL=-312.7936; PyRefFallbacks=0; PyRefObjEQ8=13.135633; PyRefLEQ8=.; PyRefStatEQ8=2; output;
         K= 4; Lambda=0.01; Pos7=1; Pos6=1; PaperTableL=92.7; PyRefObjective=8.250729; PyRefL=84.1370; PyRefFallbacks=0; PyRefObjEQ8=8.250761; PyRefLEQ8=84.2657; PyRefStatEQ8=1; output;
         K= 4; Lambda=0.1; Pos7=2; Pos6=2; PaperTableL=101.7; PyRefObjective=8.506344; PyRefL=83.9147; PyRefFallbacks=0; PyRefObjEQ8=8.506266; PyRefLEQ8=69.2916; PyRefStatEQ8=1; output;
         K= 4; Lambda=0.5; Pos7=3; Pos6=.; PaperTableL=100.9; PyRefObjective=8.901282; PyRefL=55.5392; PyRefFallbacks=0; PyRefObjEQ8=8.899895; PyRefLEQ8=.; PyRefStatEQ8=2; output;
         K= 4; Lambda=1; Pos7=4; Pos6=3; PaperTableL=93.2; PyRefObjective=8.977308; PyRefL=49.8114; PyRefFallbacks=0; PyRefObjEQ8=8.976379; PyRefLEQ8=74.5661; PyRefStatEQ8=1; output;
         K= 4; Lambda=3; Pos7=5; Pos6=4; PaperTableL=62.9; PyRefObjective=9.560434; PyRefL=9.8548; PyRefFallbacks=0; PyRefObjEQ8=9.558183; PyRefLEQ8=.; PyRefStatEQ8=2; output;
         K= 4; Lambda=5; Pos7=6; Pos6=5; PaperTableL=28.1; PyRefObjective=9.965788; PyRefL=-13.8898; PyRefFallbacks=0; PyRefObjEQ8=9.942981; PyRefLEQ8=.; PyRefStatEQ8=2; output;
         K= 4; Lambda=10; Pos7=7; Pos6=6; PaperTableL=.; PyRefObjective=10.618358; PyRefL=-81.2659; PyRefFallbacks=0; PyRefObjEQ8=10.607712; PyRefLEQ8=.; PyRefStatEQ8=2; output;
         K= 5; Lambda=0.01; Pos7=1; Pos6=1; PaperTableL=92.7; PyRefObjective=6.380577; PyRefL=92.2688; PyRefFallbacks=0; PyRefObjEQ8=6.380556; PyRefLEQ8=91.9667; PyRefStatEQ8=1; output;
         K= 5; Lambda=0.1; Pos7=2; Pos6=2; PaperTableL=101.2; PyRefObjective=6.626014; PyRefL=96.3589; PyRefFallbacks=0; PyRefObjEQ8=6.625795; PyRefLEQ8=96.8405; PyRefStatEQ8=1; output;
         K= 5; Lambda=0.5; Pos7=3; Pos6=.; PaperTableL=100.3; PyRefObjective=6.923774; PyRefL=100.2764; PyRefFallbacks=0; PyRefObjEQ8=6.923425; PyRefLEQ8=100.8855; PyRefStatEQ8=1; output;
         K= 5; Lambda=1; Pos7=4; Pos6=3; PaperTableL=92.3; PyRefObjective=7.194057; PyRefL=91.5361; PyRefFallbacks=0; PyRefObjEQ8=7.193048; PyRefLEQ8=90.9698; PyRefStatEQ8=1; output;
         K= 5; Lambda=3; Pos7=5; Pos6=4; PaperTableL=64.4; PyRefObjective=7.789754; PyRefL=52.0175; PyRefFallbacks=0; PyRefObjEQ8=7.784039; PyRefLEQ8=.; PyRefStatEQ8=2; output;
         K= 5; Lambda=5; Pos7=6; Pos6=5; PaperTableL=44.8; PyRefObjective=8.163458; PyRefL=18.7520; PyRefFallbacks=0; PyRefObjEQ8=8.152912; PyRefLEQ8=.; PyRefStatEQ8=2; output;
         K= 5; Lambda=10; Pos7=7; Pos6=6; PaperTableL=14.2; PyRefObjective=8.811723; PyRefL=-44.3453; PyRefFallbacks=0; PyRefObjEQ8=8.776825; PyRefLEQ8=.; PyRefStatEQ8=2; output;
         K= 6; Lambda=0.01; Pos7=1; Pos6=1; PaperTableL=96.7; PyRefObjective=5.387566; PyRefL=94.0610; PyRefFallbacks=0; PyRefObjEQ8=5.387536; PyRefLEQ8=94.1216; PyRefStatEQ8=1; output;
         K= 6; Lambda=0.1; Pos7=2; Pos6=2; PaperTableL=104.8; PyRefObjective=5.582414; PyRefL=99.8926; PyRefFallbacks=0; PyRefObjEQ8=5.582619; PyRefLEQ8=99.3707; PyRefStatEQ8=1; output;
         K= 6; Lambda=0.5; Pos7=3; Pos6=.; PaperTableL=106.1; PyRefObjective=5.959453; PyRefL=97.6450; PyRefFallbacks=0; PyRefObjEQ8=5.958749; PyRefLEQ8=98.1024; PyRefStatEQ8=1; output;
         K= 6; Lambda=1; Pos7=4; Pos6=3; PaperTableL=99.2; PyRefObjective=6.253653; PyRefL=86.7170; PyRefFallbacks=0; PyRefObjEQ8=6.252015; PyRefLEQ8=82.5132; PyRefStatEQ8=1; output;
         K= 6; Lambda=3; Pos7=5; Pos6=4; PaperTableL=68.3; PyRefObjective=6.955449; PyRefL=24.6072; PyRefFallbacks=0; PyRefObjEQ8=6.954495; PyRefLEQ8=.; PyRefStatEQ8=2; output;
         K= 6; Lambda=5; Pos7=6; Pos6=5; PaperTableL=40.6; PyRefObjective=7.368294; PyRefL=-10.4137; PyRefFallbacks=0; PyRefObjEQ8=7.376874; PyRefLEQ8=.; PyRefStatEQ8=2; output;
         K= 6; Lambda=10; Pos7=7; Pos6=6; PaperTableL=22.8; PyRefObjective=7.920676; PyRefL=-79.1808; PyRefFallbacks=0; PyRefObjEQ8=7.905459; PyRefLEQ8=.; PyRefStatEQ8=2; output;
         K= 7; Lambda=0.01; Pos7=1; Pos6=1; PaperTableL=100.5; PyRefObjective=4.805461; PyRefL=94.3798; PyRefFallbacks=0; PyRefObjEQ8=4.481084; PyRefLEQ8=96.9550; PyRefStatEQ8=1; output;
         K= 7; Lambda=0.1; Pos7=2; Pos6=2; PaperTableL=106.0; PyRefObjective=4.742818; PyRefL=102.3884; PyRefFallbacks=0; PyRefObjEQ8=4.739884; PyRefLEQ8=101.1879; PyRefStatEQ8=1; output;
         K= 7; Lambda=0.5; Pos7=3; Pos6=.; PaperTableL=106.0; PyRefObjective=5.189195; PyRefL=101.6219; PyRefFallbacks=0; PyRefObjEQ8=5.194750; PyRefLEQ8=97.9530; PyRefStatEQ8=1; output;
         K= 7; Lambda=1; Pos7=4; Pos6=3; PaperTableL=100.7; PyRefObjective=5.569388; PyRefL=93.2271; PyRefFallbacks=0; PyRefObjEQ8=5.597192; PyRefLEQ8=.; PyRefStatEQ8=2; output;
         K= 7; Lambda=3; Pos7=5; Pos6=4; PaperTableL=73.4; PyRefObjective=6.295386; PyRefL=53.2793; PyRefFallbacks=0; PyRefObjEQ8=6.235137; PyRefLEQ8=55.2336; PyRefStatEQ8=1; output;
         K= 7; Lambda=5; Pos7=6; Pos6=5; PaperTableL=56.1; PyRefObjective=6.571190; PyRefL=-13.9005; PyRefFallbacks=0; PyRefObjEQ8=6.634635; PyRefLEQ8=.; PyRefStatEQ8=2; output;
         K= 7; Lambda=10; Pos7=7; Pos6=6; PaperTableL=37.6; PyRefObjective=7.352634; PyRefL=-41.3272; PyRefFallbacks=0; PyRefObjEQ8=7.353143; PyRefLEQ8=.; PyRefStatEQ8=2; output;
         K= 8; Lambda=0.01; Pos7=1; Pos6=1; PaperTableL=103.8; PyRefObjective=3.674805; PyRefL=97.4143; PyRefFallbacks=0; PyRefObjEQ8=3.862183; PyRefLEQ8=94.6707; PyRefStatEQ8=1; output;
         K= 8; Lambda=0.1; Pos7=2; Pos6=2; PaperTableL=106.0; PyRefObjective=3.980375; PyRefL=105.8019; PyRefFallbacks=0; PyRefObjEQ8=3.925069; PyRefLEQ8=105.9189; PyRefStatEQ8=1; output;
         K= 8; Lambda=0.5; Pos7=3; Pos6=.; PaperTableL=100.7; PyRefObjective=4.449318; PyRefL=114.0967; PyRefFallbacks=0; PyRefObjEQ8=4.452943; PyRefLEQ8=107.2856; PyRefStatEQ8=1; output;
         K= 8; Lambda=1; Pos7=4; Pos6=3; PaperTableL=93.0; PyRefObjective=4.761496; PyRefL=109.9655; PyRefFallbacks=0; PyRefObjEQ8=4.747234; PyRefLEQ8=85.2974; PyRefStatEQ8=1; output;
         K= 8; Lambda=3; Pos7=5; Pos6=4; PaperTableL=72.6; PyRefObjective=5.472065; PyRefL=88.0908; PyRefFallbacks=0; PyRefObjEQ8=5.465129; PyRefLEQ8=.; PyRefStatEQ8=2; output;
         K= 8; Lambda=5; Pos7=6; Pos6=5; PaperTableL=48.3; PyRefObjective=5.922855; PyRefL=66.0838; PyRefFallbacks=0; PyRefObjEQ8=6.091141; PyRefLEQ8=.; PyRefStatEQ8=2; output;
         K= 8; Lambda=10; Pos7=7; Pos6=6; PaperTableL=20.7; PyRefObjective=.; PyRefL=.; PyRefFallbacks=.; PyRefObjEQ8=6.801484; PyRefLEQ8=.; PyRefStatEQ8=2; output;
         K= 9; Lambda=0.01; Pos7=1; Pos6=1; PaperTableL=106.9; PyRefObjective=3.074079; PyRefL=106.0616; PyRefFallbacks=0; PyRefObjEQ8=3.100639; PyRefLEQ8=105.7667; PyRefStatEQ8=1; output;
         K= 9; Lambda=0.1; Pos7=2; Pos6=2; PaperTableL=109.4; PyRefObjective=.; PyRefL=.; PyRefFallbacks=.; PyRefObjEQ8=3.288453; PyRefLEQ8=108.9462; PyRefStatEQ8=1; output;
         K= 9; Lambda=0.5; Pos7=3; Pos6=.; PaperTableL=105.5; PyRefObjective=3.815180; PyRefL=108.1030; PyRefFallbacks=0; PyRefObjEQ8=3.810728; PyRefLEQ8=106.1164; PyRefStatEQ8=1; output;
         K= 9; Lambda=1; Pos7=4; Pos6=3; PaperTableL=104.6; PyRefObjective=4.404005; PyRefL=104.2907; PyRefFallbacks=0; PyRefObjEQ8=4.367609; PyRefLEQ8=95.9320; PyRefStatEQ8=1; output;
         K= 9; Lambda=3; Pos7=5; Pos6=4; PaperTableL=70.9; PyRefObjective=.; PyRefL=.; PyRefFallbacks=.; PyRefObjEQ8=5.114682; PyRefLEQ8=.; PyRefStatEQ8=2; output;
         K= 9; Lambda=5; Pos7=6; Pos6=5; PaperTableL=40.8; PyRefObjective=5.686150; PyRefL=43.0021; PyRefFallbacks=0; PyRefObjEQ8=5.573314; PyRefLEQ8=.; PyRefStatEQ8=2; output;
         K= 9; Lambda=10; Pos7=7; Pos6=6; PaperTableL=24.4; PyRefObjective=6.459841; PyRefL=-15.1712; PyRefFallbacks=0; PyRefObjEQ8=6.397695; PyRefLEQ8=.; PyRefStatEQ8=2; output;
         K=10; Lambda=0.01; Pos7=1; Pos6=1; PaperTableL=106.9; PyRefObjective=2.692962; PyRefL=102.8386; PyRefFallbacks=0; PyRefObjEQ8=2.822871; PyRefLEQ8=.; PyRefStatEQ8=2; output;
         K=10; Lambda=0.1; Pos7=2; Pos6=2; PaperTableL=108.1; PyRefObjective=3.154180; PyRefL=100.9288; PyRefFallbacks=0; PyRefObjEQ8=2.803983; PyRefLEQ8=105.8476; PyRefStatEQ8=1; output;
         K=10; Lambda=0.5; Pos7=3; Pos6=.; PaperTableL=106.6; PyRefObjective=3.423206; PyRefL=104.6826; PyRefFallbacks=0; PyRefObjEQ8=3.439467; PyRefLEQ8=97.5039; PyRefStatEQ8=1; output;
         K=10; Lambda=1; Pos7=4; Pos6=3; PaperTableL=97.3; PyRefObjective=3.697805; PyRefL=95.6410; PyRefFallbacks=0; PyRefObjEQ8=3.867724; PyRefLEQ8=75.7074; PyRefStatEQ8=1; output;
         K=10; Lambda=3; Pos7=5; Pos6=4; PaperTableL=67.1; PyRefObjective=4.597101; PyRefL=89.6301; PyRefFallbacks=0; PyRefObjEQ8=4.584243; PyRefLEQ8=.; PyRefStatEQ8=2; output;
         K=10; Lambda=5; Pos7=6; Pos6=5; PaperTableL=71.1; PyRefObjective=5.082127; PyRefL=67.7063; PyRefFallbacks=0; PyRefObjEQ8=5.068545; PyRefLEQ8=.; PyRefStatEQ8=2; output;
         K=10; Lambda=10; Pos7=7; Pos6=6; PaperTableL=7.8; PyRefObjective=5.938262; PyRefL=33.7225; PyRefFallbacks=0; PyRefObjEQ8=5.868373; PyRefLEQ8=.; PyRefStatEQ8=2; output;
      run;
      data work._a2spec_all;
         set work._a2spec_all;
         length PyRefProfile $40;
         /* H8: reference of the w estimator used in this run.              */
         /* PyRefStatEQ8: 1 L defined; 2 some |w|>=1 (L undefined); 3 the   */
         /* Python QP solver failed. REMARK1 refs: PyRefFallbacks as before. */
         %if %upcase(&WMETHOD)=EQ8 %then %do;
            PyRefObjective=PyRefObjEQ8; PyRefL=PyRefLEQ8;
            if PyRefStatEQ8=3 then PyRefFallbacks=.; else PyRefFallbacks=0;
            PyRefProfile='DAW, Equation 8 (frozen Algorithm 1)';
         %end;
         %else %do;
            PyRefProfile='DAW, Remark 1 normalised w';
         %end;
         %if %upcase(&A1ORDER)=ADW %then %do;
            PyRefProfile='none for ADW (DAW references not comparable)';
            PyRefObjective=.; PyRefL=.; PyRefFallbacks=.;
         %end;
         drop PyRefObjEQ8 PyRefLEQ8;
         %if %upcase(&GRIDLAMBDA)=TEXT6 %then %do;
            if Pos6=. then delete;
            ConfigID=(K-2)*6+Pos6;
         %end;
         %else %do;
            ConfigID=(K-2)*7+Pos7;
         %end;
         drop Pos7 Pos6;
      run;
      data a2out.DL46_A2_GridSpec;
         set work._a2spec_all;
         %if %upcase(&RUNMODE)=GRIDSMOKE %then %do;
            where K=3 and abs(Lambda-0.1)<1e-9;
            ConfigID=1;
         %end;
         Seed=20261029; FixedN=500;
         length GridLabel $10; GridLabel="&GRIDLABEL";
         label PaperTableL="Allouche et al. (2024) Table 1 L (benchmark only)"
               PyRefObjective="Python reference objective after 500 iterations (not SAS)"
               PyRefL="Python reference L (not SAS)"
               PyRefFallbacks="0 = Python fit completed; . = Python fit failed (PyRefL missing also when some |w|>=1)"
               PyRefStatEQ8="EQ8 Python reference: 1 L defined, 2 some |w|>=1 (L undefined), 3 QP failed";
      run;

      /* D1: keep one result row per ConfigID; count any duplicates.      */
      proc sort data=a2out.DL46_A2_RunMeta out=work._a2meta1 nodupkey;
         by ConfigID;
      run;
      %let A2G_NDUP=0;
      proc sql noprint;
         select (select count(*) from a2out.DL46_A2_RunMeta) - count(*)
            into :A2G_NDUP trimmed from work._a2meta1;
      quit;
      %if &A2G_NDUP>0 %then
         %put WARNING: A2DUP: &A2G_NDUP duplicate result rows in &OUTDIR (two runs wrote to this folder). First row per ConfigID kept.;
      proc sql noprint;
         create table a2out.DL46_A2_GridSummary as
         select s.ConfigID, s.K, s.Lambda, s.Seed, s.FixedN,
                m.Iterations, m.TolIter, m.Status, m.Converged, m.Valid,
                m.ReasonCode, m.RC, m.FailIter, m.FailAtom, m.FailType,
                m.Objective, m.TrainRMSE, m.TestProjRMSE, m.RawL, m.MinusL,
                m.GramMinEig, m.GramMaxEig, m.GramCond, m.RankD, m.MaxOrthRel,
                m.NNegTest, m.MinTestCoef, m.MinATrain, m.MaxNegD, m.MaxRowSumErr,
                m.MaxEconViol, m.Seconds, s.PaperTableL, s.PyRefObjective, s.PyRefL,
                s.PyRefFallbacks, s.PyRefStatEQ8, s.PyRefProfile, s.GridLabel,
                (m.RawL - s.PyRefL) as DiffL_vs_PyRef,
                case
                  when m.ConfigID is null then 'NOT RUN'
                  when m.Valid=1 then 'VALID'
                  else 'INVALID (reason '||put(m.ReasonCode,1.)||')'
                end as CellStatus length=24
         from a2out.DL46_A2_GridSpec as s
              left join work._a2meta1 as m
              on s.ConfigID=m.ConfigID and s.K=m.K and abs(s.Lambda-m.Lambda)<1e-9
         order by s.ConfigID;

         select count(*) into :A2G_NSPEC trimmed from a2out.DL46_A2_GridSpec;
         select count(*), count(distinct ConfigID) into :A2G_NROWS trimmed, :A2G_NDIST trimmed
            from a2out.DL46_A2_Grid;
         select sum(CellStatus='NOT RUN'), sum(CellStatus='VALID'),
                sum(CellStatus not in ('NOT RUN','VALID')),
                sum(Valid=1 and Iterations ne 500),
                sum(Valid=1 and RankD < K),
                sum(Valid=1 and MaxOrthRel > 1e-10),
                sum(Valid=1 and NNegTest > 0),
                max(GramCond),
                sum(PyRefFallbacks=0 and abs(DiffL_vs_PyRef) > 0.05),
                sum(PyRefFallbacks=0 and Valid=1),
                sum(PyRefFallbacks>0 and abs(DiffL_vs_PyRef) > 0.05),
                sum(Seconds),
                sum(ReasonCode=9)
            into :A2G_NOTRUN trimmed, :A2G_VALID trimmed, :A2G_INVALID trimmed,
                 :A2G_NOT500 trimmed, :A2G_RANKDEF trimmed, :A2G_ORTH trimmed,
                 :A2G_NEG trimmed, :A2G_MAXCOND trimmed, :A2G_PYDIFF trimmed,
                 :A2G_PYCOMP trimmed, :A2G_PYDIFFFB trimmed, :A2G_SECS trimmed,
                 :A2G_N9 trimmed
            from a2out.DL46_A2_GridSummary;
      quit;

      /* F3: attempts in this run, and reproducibility of the v3.2 cells. */
      %let A2G_NATT=0; %let A2G_NPRIOR=0; %let A2G_NREPRO=0;
      %let A2G_NBOTHV=0; %let A2G_NCLOSE=0; %let A2G_NCHG=0;
      proc sql noprint;
         select count(*) into :A2G_NATT trimmed
            from a2out.DL46_A2_GridAttempts where Source='this run';
      quit;
      %if %sysfunc(exist(A2OUT.DL46_A2_PRIORGRID)) %then %do;
         proc sql noprint;
            create table a2out.DL46_A2_GridRepro as
            select p.ConfigID, p.K, p.Lambda,
                   p.Valid as PriorValid, s.Valid as NowValid,
                   p.ReasonCode as PriorReason, s.ReasonCode as NowReason,
                   p.RC as PriorRC, s.RC as NowRC,
                   p.Iterations as PriorIter, s.Iterations as NowIter,
                   p.RawL as PriorRawL, s.RawL as NowRawL,
                   (s.RawL - p.RawL) as DiffRawL, s.ConfigID as NowConfigID,
                   (p.Valid=s.Valid and p.ReasonCode=s.ReasonCode and
                    ((p.RawL is null and s.RawL is null) or abs(s.RawL-p.RawL)<=1e-6))
                      as Reproduced,
                   (p.Valid=1 and s.Valid=1 and abs(s.RawL-p.RawL)<=1e-3) as BothValidClose,
                   (p.Valid ne s.Valid) as OutcomeChanged
            from a2out.DL46_A2_PriorGrid as p
                 left join a2out.DL46_A2_GridSummary as s
                 on p.K=s.K and abs(p.Lambda-s.Lambda)<1e-9
            order by p.K, p.Lambda;
            select count(*), coalesce(sum(Reproduced),0),
                   coalesce(sum(p_v),0), coalesce(sum(BothValidClose),0),
                   coalesce(sum(OutcomeChanged),0)
               into :A2G_NPRIOR trimmed, :A2G_NREPRO trimmed,
                    :A2G_NBOTHV trimmed, :A2G_NCLOSE trimmed, :A2G_NCHG trimmed
               from (select *, (PriorValid=1 and NowValid=1) as p_v
                     from a2out.DL46_A2_GridRepro);
         quit;
      %end;

      data a2out.DL46_A2_GridValidation;
         length Check $70 Value $24 Expected $24;
         Check='Lambda grid (GRIDLAMBDA)';                     Value="&GRIDLABEL";   Expected='PROSE54 = Sect. 3.1.2 text'; output;
         Check='Algorithm 1 profile (A1ORDER / WMETHOD)';      Value="&A1ORDER/&WMETHOD"; Expected='DAW/EQ8 = frozen A1'; output;
         Check='Input fingerprint vs reference data';          Value="&A2FP";       Expected='MATCH'; output;
         Check='Planned cells (GridSpec rows)';               Value="&A2G_NSPEC";   Expected="&EXPRUNS"; output;
         Check='Rows written to DL46_A2_Grid';                Value="&A2G_NROWS";   Expected="&EXPRUNS"; output;
         Check='Distinct ConfigIDs in DL46_A2_Grid';          Value="&A2G_NDIST";   Expected="&EXPRUNS"; output;
         Check='Cells NOT RUN';                               Value="&A2G_NOTRUN";  Expected='0'; output;
         Check='Cells VALID';                                 Value="&A2G_VALID";   Expected="&EXPRUNS"; output;
         Check='Cells INVALID (kept as rows)';                Value="&A2G_INVALID"; Expected='0 ideally'; output;
         Check='Valid cells with Iterations not equal to 500'; Value="&A2G_NOT500";  Expected='0'; output;
         Check='Valid cells with rank(D) < K';                Value="&A2G_RANKDEF"; Expected='0'; output;
         Check='Valid cells with orthogonality error > 1e-10'; Value="&A2G_ORTH";    Expected='0 (diagnostic; invalid if > 1e-6)'; output;
         Check='Valid cells with negative test coefficients'; Value="&A2G_NEG";     Expected='diagnostic only'; output;
         Check='Largest Gram condition number';               Value="&A2G_MAXCOND"; Expected='diagnostic only'; output;
         Check='No-fallback valid cells compared with Python';  Value="&A2G_PYCOMP";  Expected='diagnostic only'; output;
         Check='No-fallback cells with |RawL - PyRefL| > 0.05'; Value="&A2G_PYDIFF";  Expected='0 (independent check)'; output;
         Check='Fallback cells with |RawL - PyRefL| > 0.05';    Value="&A2G_PYDIFFFB"; Expected='diagnostic only'; output;
         Check='Total fitting seconds (sum over cells)';       Value="&A2G_SECS";    Expected='diagnostic only'; output;
         Check='Cells whose IML step ended early (reason 9)';  Value="&A2G_N9";      Expected='0'; output;
         Check='Attempt rows this run (DL46_A2_GridAttempts)'; Value="&A2G_NATT";    Expected='diagnostic only'; output;
         Check='Cells also recorded by the prior run';         Value="&A2G_NPRIOR";  Expected='diagnostic only'; output;
         Check='Prior cells reproduced exactly (outcome, L)';  Value="&A2G_NREPRO";  Expected='all if same ECONROWS'; output;
         Check='Cells valid in both runs';                     Value="&A2G_NBOTHV";  Expected='diagnostic only'; output;
         Check='... of these with |L difference| <= 1e-3';     Value="&A2G_NCLOSE";  Expected='= previous row'; output;
         Check='Cells whose outcome changed (valid/invalid)';  Value="&A2G_NCHG";    Expected='diagnostic only'; output;
         Check='Duplicate result rows (removed from tables)';  Value="&A2G_NDUP";    Expected='0'; output;
         Check='Dictionary constraint rows (ECONROWS)';        Value="&ECONROWS";    Expected='99 or 90'; output;
      run;

      /* Ranking: valid cells by RawL (larger is better); all cells listed. */
      proc sort data=a2out.DL46_A2_GridSummary out=work._a2rk;
         by descending Valid descending RawL ConfigID;
      run;
      data a2out.DL46_A2_GridRanking;
         set work._a2rk;
         retain _r 0;
         if Valid=1 then do; _r+1; RankL=_r; end;
         else RankL=.;
         BestAmongValidTested=(RankL=1);
         drop _r;
         label RankL="Rank of RawL among valid tested cells (1 = largest L)";
      run;

      /* K x lambda matrices of L (this run) and of the paper Table 1.   */
      data work._a2tab;
         set a2out.DL46_A2_GridSummary;
         length LamCol $12;
         LamCol=cats('lam_', translate(strip(put(Lambda,best12.)),'_','.'));
      run;
      proc sort data=work._a2tab; by K Lambda; run;
      proc transpose data=work._a2tab out=a2out.DL46_A2_GridTableL(drop=_NAME_ _LABEL_);
         by K;
         id LamCol;
         var RawL;
      run;
      proc transpose data=work._a2tab out=a2out.DL46_A2_GridTablePaper(drop=_NAME_ _LABEL_);
         by K;
         id LamCol;
         var PaperTableL;
      run;

      /* R4: per-atom ell_k of every cell in one row (Ell1..EllK).         */
      proc sort data=a2out.DL46_A2_Component out=work._a2cmp nodupkey;
         by ConfigID K Lambda Atom;
      run;
      proc transpose data=work._a2cmp prefix=Ell
                     out=a2out.DL46_A2_GridEllWide(drop=_NAME_);
         by ConfigID K Lambda;
         id Atom;
         var Ell;
      run;

      /* V4: selection tables. Paper criterion: L, larger is better, valid  */
      /* cells only. GridBestPerK gives the best lambda for each K (the     */
      /* paper picks lambda this way for K=3). FINAL only when every        */
      /* planned cell has a terminal status (no NOT RUN).                   */
      proc sort data=a2out.DL46_A2_GridSummary(where=(Valid=1)) out=work._a2v;
         by K descending RawL Lambda;
      run;
      data a2out.DL46_A2_GridBestPerK;
         set work._a2v;
         by K;
         if first.K;
         keep K Lambda RawL MinusL Objective TrainRMSE TestProjRMSE GramCond PaperTableL PyRefL;
         label Lambda="Best lambda for this K (largest valid L)";
      run;
      data work._a2pbest;
         set work._a2spec_all;
         if PaperTableL ne .;
      run;
      proc sort data=work._a2pbest; by K descending PaperTableL; run;
      data work._a2pbest;
         set work._a2pbest;
         by K;
         if first.K;
         PaperBestLambda=Lambda; PaperBestL=PaperTableL;
         keep K PaperBestLambda PaperBestL;
      run;
      data a2out.DL46_A2_GridBestPerK;
         merge a2out.DL46_A2_GridBestPerK(in=a) work._a2pbest;
         by K;
         if a;
      run;
      proc sort data=a2out.DL46_A2_GridRanking(where=(Valid=1)) out=work._a2top;
         by RankL;
      run;
      data a2out.DL46_A2_GridSelected;
         length Rule $80 SelectionStatus $28 GridStatus $24 GridLabel $10 Profile $16;
         set work._a2top end=last;
         retain SelK SelLambda SelL SelCfg .;
         if _n_=1 then do; SelK=K; SelLambda=Lambda; SelL=RawL; SelCfg=ConfigID; end;
         if _n_=2 then RunnerUpL=RawL;
         retain RunnerUpL .;
         NValid=_n_;
         if last then do;
            Rule='Largest L = (1/K) sum ell_k among valid cells (paper Table 1, Algorithm 2)';
            GridStatus="&A2STATUS";
            /* H4: FINAL only if every planned cell was attempted and valid. */
            if "%upcase(&RUNMODE)"="GRIDSMOKE" then SelectionStatus='SMOKE_TEST_ONLY';
            else if GridStatus='COMPLETE' then SelectionStatus='FINAL';
            else if GridStatus='ATTEMPTED_WITH_INVALID' then SelectionStatus='PROVISIONAL_INVALID_CELLS';
            else SelectionStatus='PROVISIONAL_INCOMPLETE';
            GridLabel="&GRIDLABEL"; Profile="&A1ORDER/&WMETHOD";
            NNotRun=&A2G_NOTRUN; NInvalid=&A2G_INVALID;
            ConfigID=SelCfg; K=SelK; Lambda=SelLambda; RawL=SelL; MinusL=-SelL;
            MarginToRunnerUp=SelL-RunnerUpL;
            PlannedCells=&EXPRUNS;
            output;
         end;
         keep Rule SelectionStatus GridStatus GridLabel Profile ConfigID K Lambda RawL MinusL
              RunnerUpL MarginToRunnerUp NValid NInvalid NNotRun PlannedCells;
      run;
      /* H4: no valid cell at all -> explicit row, never an empty table.  */
      %let A2NSEL=0;
      proc sql noprint; select count(*) into :A2NSEL trimmed from a2out.DL46_A2_GridSelected; quit;
      %if &A2NSEL=0 %then %do;
         data a2out.DL46_A2_GridSelected;
            length Rule $80 SelectionStatus $28 GridStatus $24 GridLabel $10 Profile $16;
            Rule='Largest L = (1/K) sum ell_k among valid cells (paper Table 1, Algorithm 2)';
            SelectionStatus='NO_VALID_CELL'; GridStatus="&A2STATUS"; GridLabel="&GRIDLABEL";
            Profile="&A1ORDER/&WMETHOD"; ConfigID=.; K=.; Lambda=.; RawL=.; MinusL=.;
            NValid=0; NInvalid=&A2G_INVALID; NNotRun=&A2G_NOTRUN; PlannedCells=&EXPRUNS;
         run;
      %end;
      %put NOTE: A2SELECT status=&A2STATUS grid=&GRIDLABEL profile=&A1ORDER/&WMETHOD valid=&A2G_VALID invalid=&A2G_INVALID notrun=&A2G_NOTRUN;

      /* v4.6 I6/I7: execution status, outer convergence, admissibility and   */
      /* solver diagnostics for every recorded cell, and the selection among  */
      /* valid cells that also reached the relative-change tolerance.         */
      proc sql;
         create table a2out.DL46_A2_GridSolverReport as
         select g.ConfigID, g.K, g.Lambda, g.Status, g.Converged, d.TolIter,
                g.Iterations, g.Objective, g.RawL, g.Valid, g.ReasonCode,
                d.Attempt, d.RegUsed, d.IPMCalls, d.IPMNotConv, d.IPMKeep,
                d.IPMZeroCoding, d.IPMMaxIter, d.IPMMaxPrimal, d.IPMMaxDual, d.IPMMaxGap,
                (g.Valid=1 and d.TolIter is not missing) as ValidTolConv
                label='1 = valid and relative change < 1e-5 reached'
         from a2out.DL46_A2_Grid as g
              left join a2out.DL46_A2_SolverDiag as d on g.RunID=d.RunID
         order by g.ConfigID;
         create table a2out.DL46_A2_GridSelectedConv as
         select 'Largest L among valid cells that also reached the 1e-5 relative-change tolerance'
                   as Rule length=90,
                ConfigID, K, Lambda, RawL, TolIter, Iterations, Objective
         from a2out.DL46_A2_GridSolverReport
         where ValidTolConv=1
         having RawL=max(RawL);
      quit;

      /* H5: one row per non-valid cell with its reason and last attempt.  */
      proc sort data=a2out.DL46_A2_GridAttempts(where=(Source='this run')) out=work._a2lastatt;
         by ConfigID AttemptEnd;
      run;
      data work._a2lastatt;
         set work._a2lastatt;
         by ConfigID;
         if last.ConfigID;
         keep ConfigID StepSYSERR StepSYSCC ErrText WarnText AttemptStart AttemptEnd;
      run;
      proc sql;
         create table a2out.DL46_A2_GridFailures as
         select s.ConfigID, s.K, s.Lambda, s.CellStatus, s.ReasonCode,
                case s.ReasonCode
                  when 1 then 'NLPQUA solver or feasibility failure (or Eq. 8 undefined)'
                  when 2 then 'no completed iteration'
                  when 3 then 'rank-deficient dictionary (projection impossible)'
                  when 4 then 'invalid projection (missing values or orthogonality)'
                  when 5 then 'AR(1) component undefined (|w|>=1, sigma2<=0, Var=0 or non-finite ell)'
                  when 6 then 'stopping rule not met (fewer than N iterations)'
                  when 7 then 'non-finite objective or RMSE'
                  when 8 then 'dimension mismatch'
                  when 9 then 'PROC IML step ended before the cell was recorded'
                  else 'not run in this folder'
                end as ReasonText length=80,
                s.RC, s.FailIter, s.FailAtom, s.FailType, s.Iterations,
                a.StepSYSERR, a.StepSYSCC, a.ErrText, a.WarnText, a.AttemptStart, a.AttemptEnd
         from a2out.DL46_A2_GridSummary as s
              left join work._a2lastatt as a on s.ConfigID=a.ConfigID
         where s.CellStatus ne 'VALID'
         order by s.ConfigID;
      quit;

      /* Best valid cell under the paper criterion (largest L).          */
      %global A2BESTCFG;
      %let A2BESTCFG=.;
      proc sql noprint;
         select ConfigID into :A2BESTCFG trimmed
            from a2out.DL46_A2_GridRanking where RankL=1;
      quit;
      %put NOTE: A2BEST ConfigID=&A2BESTCFG (largest RawL among valid cells, . means no valid cell, status &A2STATUS);
   %end;
%mend a2_grid;
%a2_grid;

/* ------------------------------------------------------------------------- */
/* S12. OPTIONAL DESCRIPTIVE SUMMARY OVER STARTS (TEST5 only, and only when  */
/*      every start is valid). Descriptive; nothing is selected.            */
/* ------------------------------------------------------------------------- */
%macro a2_startsummary;
   %if &NSEEDS>1 and &A2STATUS=COMPLETE %then %do;
      proc means data=a2out.DL46_A2_Grid noprint nway;
         where Valid=1;
         class K Lambda;
         var RawL Objective;
         output out=a2out.DL46_A2_StartSummary(drop=_TYPE_ _FREQ_)
                median(RawL)=MedianL min(RawL)=MinL max(RawL)=MaxL
                min(Objective)=MinObjective max(Objective)=MaxObjective n(RawL)=NValid;
      run;
   %end;
   %else %if &NSEEDS>1 %then %put WARNING: A2 start summary not produced: status is &A2STATUS (&NVALID of &EXPRUNS valid). Per-start results are reported individually.;
%mend a2_startsummary;
%a2_startsummary;

/* ------------------------------------------------------------------------- */
/* S13. REPORT                                                               */
/* ------------------------------------------------------------------------- */
%macro a2_report;
   title1 "Algorithm 2 (Allouche et al. 2024) - build &BUILD - RUNMODE=&RUNMODE, grid &GRIDLABEL, Algorithm 1 &A1ORDER/&WMETHOD, E&ECONROWS, STOPRULE=&STOPRULE";
   %if %sysfunc(exist(A2OUT.DL46_A2_RUNSTATUS)) %then %do;
      proc print data=a2out.DL46_A2_RunStatus noobs;
         title2 "Run status (COMPLETE requires every expected run to be valid)";
      run;
   %end;
   %if %sysfunc(exist(A2OUT.DL46_A2_INPUTFINGERPRINT)) %then %do;
      proc print data=a2out.DL46_A2_InputFingerprint noobs;
         format Found Expected best18.;
         title2 "Input fingerprint of CODE.TMATRIX (H6): status &A2FP";
      run;
   %end;
   %if &ISGRID=0 and %sysfunc(exist(A2OUT.DL46_A2_GRID)) %then %do;
      proc print data=a2out.DL46_A2_Grid noobs;
         %if &ISMS=1 %then %do;
         title2 "MULTISTART robustness extension (K=&MSK, lambda=&MSLAMBDA, five fixed seeds, N=500) - not the paper selection";
         %end;
         %else %do;
         title2 "Per-run results: RawL = L (larger is better); MinusL = -L";
         %end;
      run;
   %end;
   %if &ISGRID=0 and %sysfunc(exist(A2OUT.DL46_A2_RUNMETA)) %then %do;
      proc print data=a2out.DL46_A2_RunMeta noobs;
         var RunID Seed StopRule Iterations TolIter Objective TrainRMSE MaxNegD
             MaxRowSumErr MaxEconViol GramMinEig GramCond RankD TestProjRMSE
             MaxOrthRel NNegTest MinTestCoef Seconds;
         title2 "Fit, feasibility and projection diagnostics";
      run;
   %end;
   %if &ISGRID=1 and %sysfunc(exist(A2OUT.DL46_A2_GRIDVALIDATION)) %then %do;
      proc print data=a2out.DL46_A2_GridValidation noobs;
         title2 "Grid validation checks";
      run;
      proc print data=a2out.DL46_A2_GridRanking noobs;
         var RankL ConfigID K Lambda CellStatus Iterations Objective TrainRMSE
             TestProjRMSE RawL MinusL PaperTableL PyRefL GramCond NNegTest Seconds;
         %if &A2STATUS=PARTIAL or &A2STATUS=ZERO %then %do;
         title2 "PROVISIONAL - status &A2STATUS: not every cell has been attempted, so RankL=1 is NOT the grid optimum";
         %end;
         %else %do;
         title2 "All grid cells, ranked by RawL among valid cells (larger L is better; invalid cells unranked but listed)";
         %end;
      run;
      proc print data=a2out.DL46_A2_GridAttempts noobs;
         var Source Build ConfigID K Lambda Outcome ReasonCode RC FailIter FailAtom
             FailType Iterations RawL EconRowsUsed StepSYSERR StepSYSCC ErrText;
         title2 "Attempt audit trail (every attempt of every cell, including the imported earlier run)";
      run;
      %if %sysfunc(exist(A2OUT.DL46_A2_GRIDREPRO)) %then %do;
         proc print data=a2out.DL46_A2_GridRepro noobs;
            title2 "Comparison: cells recorded by the earlier run (&PRIORBUILD, &PRIORDIR) versus this run (ECONROWS=&ECONROWS)";
         run;
      %end;
      %if %sysfunc(exist(A2OUT.DL46_A2_GRIDSELECTED)) %then %do;
         proc print data=a2out.DL46_A2_GridSelected noobs;
            title2 "Selected configuration (largest valid L). FINAL only if all &EXPRUNS planned cells were attempted and are valid";
         run;
         %if %sysfunc(exist(A2OUT.DL46_A2_GRIDFAILURES)) %then %do;
         proc print data=a2out.DL46_A2_GridFailures noobs;
            var ConfigID K Lambda CellStatus ReasonText RC FailIter FailAtom StepSYSERR StepSYSCC ErrText;
            title2 "Cells that are not valid (H5); they cannot win the selection";
         run;
         %end;
         proc print data=a2out.DL46_A2_GridBestPerK noobs;
            title2 "Best lambda for each K (valid cells), with the paper best lambda for that K";
         run;
      %end;
      %if %sysfunc(exist(A2OUT.DL46_A2_GRIDSOLVERREPORT)) %then %do;
         proc print data=a2out.DL46_A2_GridSolverReport noobs;
            var ConfigID K Lambda Status Converged TolIter Iterations Valid ValidTolConv
                RawL Attempt RegUsed IPMNotConv IPMKeep IPMMaxIter IPMMaxPrimal IPMMaxDual IPMMaxGap;
            format RawL 9.3 IPMMaxPrimal IPMMaxDual IPMMaxGap e9.;
            title2 "v4.6: Status (run completed), Converged (FIXED rule: all N iterations), TolIter (first iteration with relative change < 1e-5), Valid (L defined) and dictionary-solver diagnostics";
         run;
         proc print data=a2out.DL46_A2_GridSelectedConv noobs;
            title2 "v4.6: largest L among valid cells that ALSO reached the 1e-5 tolerance (compare with the paper rule above)";
         run;
      %end;
      proc print data=a2out.DL46_A2_GridTableL noobs;
         title2 "RawL by K (rows) and lambda (columns), this run";
      run;
      proc print data=a2out.DL46_A2_GridTablePaper noobs;
         title2 "Allouche et al. (2024) Table 1 values for the same cells (benchmark only; missing = not reported)";
      run;
      proc print data=a2out.DL46_A2_GridEllWide noobs;
         title2 "Per-atom out-of-sample log-likelihoods ell_k for every cell (L = mean of ell_k)";
      run;
      %if &A2BESTCFG ne . %then %do;
         proc print data=a2out.DL46_A2_Component noobs;
            where ConfigID=&A2BESTCFG;
            var ConfigID K Lambda Atom MeanTrain VarTrain wTrain MuHat Sigma2Hat
                SigmaHat NTrans TestSSE Ell Valid;
            title2 "Best valid cell (ConfigID &A2BESTCFG): component AR(1) quantities and ell_k";
         run;
      %end;
   %end;
   %if &ISGRID=0 and %sysfunc(exist(A2OUT.DL46_A2_COMPONENT)) %then %do;
      proc print data=a2out.DL46_A2_Component noobs;
         var RunID Seed Atom MeanTrain VarTrain wTrain MuHat Sigma2Hat SigmaHat
             NTrans TestSSE Ell Valid;
         title2 "Algorithm 2 line 3: component AR(1) quantities and ell_k";
      run;
   %end;
   %if %sysfunc(exist(A2OUT.DL46_A2_REGCHECK)) %then %do;
      proc print data=a2out.DL46_A2_RegCheck noobs;
         title2 "Regression check against the recorded SAS reference (Algorithm 1 run, or v2.4 for the legacy options)";
      run;
   %end;
   %if %sysfunc(exist(A2OUT.DL46_A2_STARTSUMMARY)) %then %do;
      proc print data=a2out.DL46_A2_StartSummary noobs;
         title2 "Robustness only: descriptive summary over valid starts (not used for selection)";
      run;
   %end;
   title;
%mend a2_report;
%a2_report;

/* ------------------------------------------------------------------------- */
/* S14. OPTIONAL CSV EXPORT OF EVERY OUTPUT TABLE TO &OUTDIR\csv             */
/* ------------------------------------------------------------------------- */
%macro a2_export;
   %if &EXPORT_CSV=1 %then %do;
      libname a2csv "&OUTDIR\csv";   /* creates the folder (DLCREATEDIR) */
      libname a2csv clear;
      %let A2LIST=DL46_A2_RunStatus DL46_A2_RunMeta DL46_A2_Grid DL46_A2_Component
                  DL46_A2_ARParams DL46_A2_Likelihood DL46_A2_Dictionary
                  DL46_A2_Codings DL46_A2_D_Train_Wide DL46_A2_A_Train_Wide
                  DL46_A2_A_Test_Wide DL46_A2_ObjHistory DL46_A2_RegCheck
                  DL46_A2_StartSummary DL46_A2_GridSpec DL46_A2_GridSummary
                  DL46_A2_GridValidation DL46_A2_GridRanking DL46_A2_GridTableL
                  DL46_A2_GridTablePaper DL46_A2_GridEllWide DL46_A2_GridAttempts
                  DL46_A2_PriorGrid DL46_A2_GridRepro DL46_A2_GridSelected
                  DL46_A2_GridBestPerK DL46_A2_GridFailures DL46_A2_InputFingerprint
                  DL46_A2_SolverDiag DL46_A2_GridSelectedConv DL46_A2_GridSolverReport;
      %local i ds;
      %do i=1 %to %sysfunc(countw(&A2LIST,%str( )));
         %let ds=%scan(&A2LIST,&i,%str( ));
         %if %sysfunc(exist(A2OUT.&ds)) %then %do;
            proc export data=a2out.&ds outfile="&OUTDIR\csv\&ds..csv"
                        dbms=csv replace;
            run;
         %end;
      %end;
      %put NOTE: A2EXPORT CSV files written to &OUTDIR\csv;
   %end;
%mend a2_export;
%a2_export;

/* L1: release the run lock (only reached when the program ran to the end). */
proc datasets lib=a2out nolist nowarn;
   delete DL46_A2_RunLock;
quit;
%put NOTE: A2END build=&BUILD status=&A2STATUS folder=&OUTDIR (run lock released);
