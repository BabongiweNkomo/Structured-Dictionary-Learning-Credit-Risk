/*============================================================================
  GaussianCopula_Allouche_Section4_Exact_v1.sas
  Build GC-S4-EXACT-v1.6-20261108

  One-factor Gaussian Copula (GC) benchmark on REAL data, as in
  Allouche, Gobet, Lage and Mangin (2024), "Structured dictionary learning of
  rating migration matrices", Computational Statistics 39, 3431-3456,
  Section 4.1 (Eqs 15-18), Section 4.2 (TTC estimate, probit regression,
  Eqs 20-21, reconstruction p.3451) and Section 4.3 (Fig. 6, Table 3).

  Scope: Section 4.3 real-data benchmark ONLY, in-sample on the training block
  P^Train (first T_train = 154 matrices). Section 4.4 (synthetic experiment)
  is NOT implemented. The holdout block (last 38 matrices) is not used.
  Algorithm 1 and Algorithm 2 source files are NOT modified; Algorithm 1 is
  only read (WORK.DL_P_FITTED) or, on request, run unchanged via %include.

  Target: SAS 9.4 M3 (9.04.01M3), SAS/IML 14.1, Enterprise Guide 7.1.
  Status: NOT executed in SAS by the author of this file. Numbers quoted in
  comments come from an independent Python cross-check (gc_crosscheck.py),
  not from SAS.

  IMPLEMENTATION CONVENTIONS THAT THE PAPER DOES NOT PRINT (flagged):
  G1  Probit boundary. P_{i,>=1} is the full row sum, i.e. 1, so
      Phi^{-1}(P_{i,>=1}) = +infinity for every row and month, and
      P_{i,>=j} = 0 or 1 also occurs for j >= 2. The paper sums over all
      j = 1..R and gives no boundary rule. The authors public code
      (github.com/michael-allouche/dictionary-learning-RMM,
      models/gaussian_model.py, gaussian_transform, thresh = 1e-16) uses
         j = 1 :  Phi^{-1}(1 - eps)
         j >= 2:  Phi^{-1}( |P_{i,>=j} - eps| )
      GC_BOUNDARY=AUTHORS applies exactly that rule with GC_EPS (default
      1e-16, the authors value). GC_BOUNDARY=STOP refuses any cumulative
      probability outside (0,1). Exact boundary counts are logged BEFORE
      any treatment.
  G2  Tail sums are accumulated left to right, P_{i,j}+P_{i,j+1}+...+P_{i,R},
      as in the authors code. Near 1 the probit of a sum that is 1 up to a
      few units of rounding ranges from about 7.96 to 8.21, so the order of
      summation changes a2 in the 5th decimal (see the audit document).
  G3  a1 divisor. Paper p.3450: a1^t = (1/(R(R-1))) sum_j sum_i (...).
      Authors code divides by T (number of matrices). GC_A1DIV=PAPER
      (default) follows the printed equation; GC_A1DIV=AUTHORS_CODE
      follows the code (this is what reproduces RMSE 0.527 of Table 3).
  G4  a2 centring. Paper p.3450 centres both probit arrays cross-
      sectionally (GC_A2FORM=CENTRED, default). The authors code also
      contains an uncentred version ("Parametrisation 1", commented out);
      GC_A2FORM=UNCENTRED gives it. The paper printed rho = 0.66 is
      closer to the uncentred value than to the centred one (see audit).
  With GC_SENS=1 all four combinations of G3 x G4 are reported side by side.
  G6  (v1.4) When the cells before position j are all 0, the tail sum
      P_{i,>=j} is the whole row sum: mathematically 1, numerically 1 plus or
      minus a few units of rounding. The authors code feeds those last bits
      into Phi^{-1}(|P - eps|), giving values from about 7.9 to 8.21 or NaN
      (above 1), so its a2 depends on how the data were parsed and summed.
      SAS reads the data with different last bits than Python (the v1.3 run
      found 564 such cells above 1; Python finds none). To make the result
      reproducible, cells with |P_{i,>=j} - 1| <= GC_ROUNDTOL (j >= 2) are
      set to exactly 1 before the G1 rule, so they all get Phi^{-1}(1 - eps),
      the value the authors code gives the j = 1 column. The count is
      printed and logged. GC_ROUNDTOL=0 switches this off (raw bits; then
      any cell above 1 stops the program).
============================================================================*/

/*============================ USER SETTINGS ================================*/
/* Folder holding the input CSV and the Algorithm 1 .sas file (v1.1: set to */
/* the project folder; change if your files are elsewhere)                   */
%let GC_DATAPATH  = C:\Users\YOUR_USERNAME\Downloads;
%let GC_SEP       = \;                 /* path separator: \ (Windows) or /  */
%let GC_INPUT     = AUTO;              /* AUTO | CSV | SASDS                */
                                       /* AUTO: CSV if it exists, otherwise */
                                       /* the SAS data set GC_SASDS         */
%let GC_CSVFILE   = &GC_DATAPATH&GC_SEP.TMATRIX_110x192.csv;
%let GC_SASDS     = GCIN.TMATRIX;      /* tmatrix.sas7bdat in GC_DATAPATH,  */
                                       /* the data set Algorithm 1 reads    */
%let GC_OUTPATH   = &GC_DATAPATH;      /* folder for CSV exports            */
%let GC_EXPORT    = 1;                 /* 1 = export result CSV files       */

%let GC_R         = 11;                /* rating states incl. default       */
%let GC_TALL      = 192;               /* expected number of matrices       */
%let GC_TTRAIN    = 154;               /* training block = first 154 (C3 of */
                                       /* Algorithm 1: int(192*0.8)+1)      */
%let GC_BOUNDARY  = AUTHORS;           /* AUTHORS | STOP           (G1)     */
%let GC_EPS       = 1e-16;             /* authors thresh          (G1)     */
%let GC_ROUNDTOL  = 1e-12;             /* G6: j>=2 tail sums within tol of 1*/
                                       /* are a row sum up to rounding and  */
                                       /* are set to 1 (counted and logged);*/
                                       /* 0 = off (raw bits)                */
%let GC_A2FORM    = CENTRED;           /* CENTRED | UNCENTRED      (G4)     */
%let GC_A1DIV     = PAPER;             /* PAPER | AUTHORS_CODE     (G3)     */
%let GC_SENS      = 1;                 /* 1 = report all 4 G3 x G4 variants */

/* Dictionary-learning comparison (frozen Algorithm 1, K=3, lambda=0.1).    */
/* WORK    : use WORK.DL_P_FITTED left by a prior Algorithm 1 run           */
/* INCLUDE : run the frozen Algorithm 1 file unchanged first (%include)     */
/* NONE    : GC only                                                        */
%let GC_DL_SOURCE = INCLUDE;
%let GC_A1_FILE   = &GC_DATAPATH&GC_SEP.Algorithm1_Allouche_Exact_Final_v1_1.sas;
%let GC_DL_DS     = WORK.DL_P_FITTED;

%let GC_START     = 01JAN2004;         /* first month (authors notebook:   */
                                       /* monthly dates 2004-01 to 2019-12) */
/*========================== END OF USER SETTINGS ===========================*/

%let GC_BUILD = GC-S4-EXACT-v1.6-20261108;
%let GC_BOUNDARY = %upcase(&GC_BOUNDARY);
%let GC_A2FORM   = %upcase(&GC_A2FORM);
%let GC_A1DIV    = %upcase(&GC_A1DIV);
%let GC_INPUT    = %upcase(&GC_INPUT);
%let GC_DL_SOURCE= %upcase(&GC_DL_SOURCE);
%let GC_OK = 1;
%let GC_FP = NOT CHECKED;
%let GC_FAIL = none;
%let GC_FPVAL = ;
%let GC_NROUND = 0;
%let GC_A1_BUILDOK = 0;
%let GC_DL_RMSEP = not available;
%let GC_DL_RMSEE = not available;
%let GC_DL_SSE = not available;
%let GC_DL_CHECK = not run;

%put NOTE: ---------------------------------------------------------------;
%put NOTE: GAUSSIAN COPULA BENCHMARK (Allouche et al. 2024, Sect. 4) &GC_BUILD;
%put NOTE: SYSVLONG=&SYSVLONG  BOUNDARY=&GC_BOUNDARY EPS=&GC_EPS;
%put NOTE: A2FORM=&GC_A2FORM  A1DIV=&GC_A1DIV  TTRAIN=&GC_TTRAIN  DL=&GC_DL_SOURCE;
%put NOTE: ---------------------------------------------------------------;

/*---------------------------------------------------------------------------
  Stop helper: prints a clear message and cancels the submission.
---------------------------------------------------------------------------*/
%macro gc_stop(msg);
   %put ERROR: GC STOP: &msg;
   %abort cancel;
%mend gc_stop;

/*---------------------------------------------------------------------------
  0. Settings check
---------------------------------------------------------------------------*/
%macro gc_check_settings;
   %if %superq(GC_DATAPATH)=CHANGE_ME %then
      %gc_stop(Set GC_DATAPATH in the USER SETTINGS block first.);
   %if &GC_BOUNDARY ne AUTHORS and &GC_BOUNDARY ne STOP %then
      %gc_stop(GC_BOUNDARY must be AUTHORS or STOP.);
   %if &GC_A2FORM ne CENTRED and &GC_A2FORM ne UNCENTRED %then
      %gc_stop(GC_A2FORM must be CENTRED or UNCENTRED.);
   %if &GC_A1DIV ne PAPER and &GC_A1DIV ne AUTHORS_CODE %then
      %gc_stop(GC_A1DIV must be PAPER or AUTHORS_CODE.);
   %if &GC_INPUT ne CSV and &GC_INPUT ne SASDS and &GC_INPUT ne AUTO %then
      %gc_stop(GC_INPUT must be AUTO or CSV or SASDS.);
   %if &GC_DL_SOURCE ne WORK and &GC_DL_SOURCE ne INCLUDE and &GC_DL_SOURCE ne NONE %then
      %gc_stop(GC_DL_SOURCE must be WORK or INCLUDE or NONE.);
%mend gc_check_settings;
%gc_check_settings;

/* v1.5: remove outputs of an earlier submission, so a failed step cannot  */
/* be hidden by stale data sets                                             */
%macro gc_clear_old;
   %local k ds dsl;
   %let dsl = GC_PARAMS GC_Z GC_METRICS GC_METRICS_GC GC_METRICS_DL GC_SENS_NUM GC_SENS_LAB GC_SENSITIVITY GC_DIAGNOSTICS GC_TTC GC_PRECO_WIDE GC_PTRAIN_WIDE GC_RECO_LONG GC_SETTINGS GC_BOUNDARY_CENSUS;
   %do k = 1 %to %sysfunc(countw(&dsl));
      %let ds = %scan(&dsl, &k);
      %if %sysfunc(exist(WORK.&ds)) %then %do;
         proc datasets lib=work nolist; delete &ds; quit;
      %end;
   %end;
%mend gc_clear_old;
%gc_clear_old;

/*---------------------------------------------------------------------------
  1. Data import (paper Sect. 3.1 data: 192 vectorised 10 x 11 RMMs)
     CSV: header must be exactly P1,...,P192 (BOM and CR characters are
     removed). TERMSTR=LF plus CR stripping reads both LF and CRLF files.
---------------------------------------------------------------------------*/
%macro gc_import;
   %local src;
   libname GCIN "%superq(GC_DATAPATH)";
   %let src = &GC_INPUT;
   %if &src=AUTO %then %do;
      %if %sysfunc(fileexist(%superq(GC_CSVFILE))) %then %let src = CSV;
      %else %if %sysfunc(exist(&GC_SASDS)) %then %let src = SASDS;
      %else %gc_stop(Neither %superq(GC_CSVFILE) nor data set &GC_SASDS (tmatrix.sas7bdat in GC_DATAPATH) was found.);
   %end;
   %put NOTE: GC input source used: &src;
   %if &src=CSV %then %do;
      %if %sysfunc(fileexist(%superq(GC_CSVFILE)))=0 %then
         %gc_stop(CSV file not found: %superq(GC_CSVFILE));
      %let GC_HDR_OK = 0;
      %let GC_HDR_N  = 0;
      /* Header check: the first record must name the columns P1, P2, ... in */
      /* order, one per month, so that column t is month t of the sample. */
      data _null_;
         infile "%superq(GC_CSVFILE)" obs=1 lrecl=1048576 termstr=LF;
         input;
         length line $32767 tok $40;
         line = compress(_infile_, '0D'x);
         if substr(line,1,3) = 'EFBBBF'x then line = substr(line,4);
         n  = countw(line, ',', 'q');
         ok = 1;
         do k = 1 to n;
            tok = upcase(strip(dequote(scan(line, k, ',', 'q'))));
            if tok ne cats('P', k) then ok = 0;
         end;
         call symputx('GC_HDR_N', n);
         call symputx('GC_HDR_OK', ok);
      run;
      %if &GC_HDR_N ne &GC_TALL or &GC_HDR_OK ne 1 %then
         %gc_stop(CSV header is not P1..P&GC_TALL (found &GC_HDR_N columns, names ok=&GC_HDR_OK).);
      data WORK.GC_INPUT;
         infile "%superq(GC_CSVFILE)" dsd firstobs=2 lrecl=1048576 termstr=LF truncover;
         input @;
         _infile_ = compress(_infile_, '0D'x);
         input P1-P&GC_TALL;
         if cmiss(of P1-P&GC_TALL) = &GC_TALL then delete;   /* blank lines */
      run;
   %end;
   %else %do;
      %if %sysfunc(exist(&GC_SASDS))=0 %then %gc_stop(Data set &GC_SASDS not found.);
      /* Same read as Algorithm 1: all numeric columns in stored order.     */
      /* Columns are renamed P1..P192 here; the original names are listed.  */
      proc iml;
         use &GC_SASDS;
         read all var _NUM_ into X[colname=srcName];
         close &GC_SASDS;
         nc = ncol(X);
         nm = j(1, nc, "P0000");
         do k = 1 to nc;
            nm[k] = cats("P", k);
         end;
         print "GC input read from &GC_SASDS: rows, numeric columns" (nrow(X)) nc;
         firstLast = srcName[1] || srcName[nc];
         print "Original names of first and last numeric column:" firstLast;
         create WORK.GC_INPUT from X[colname=nm];
         append from X;
         close WORK.GC_INPUT;
      quit;
   %end;
%mend gc_import;
%gc_import;

/*===========================================================================
  2. MAIN PROC IML: Sections 4.1 - 4.2 and diagnostics
===========================================================================*/
proc iml;
R     = &GC_R;               /* states incl. default                       */
nR    = R - 1;               /* origin ratings i = 1..R-1                  */
d     = nR*R;                /* R(R-1) = 110 pairs (i,j)                   */
Tall  = &GC_TALL;
T     = &GC_TTRAIN;
eps   = &GC_EPS;
bmode = "&GC_BOUNDARY";
a2form= "&GC_A2FORM";
a1div = "&GC_A1DIV";
ok    = 1;
failMsg = "none";
roundTol = &GC_ROUNDTOL;
print "GAUSSIAN COPULA BENCHMARK - build &GC_BUILD";

/*----------------------------------------------------------------------------
  Helper modules
----------------------------------------------------------------------------*/
/* vec^{-1}: column-major 110 x 1 vector -> 10 x 11 matrix (same layout as   */
/* Algorithm 1 and the authors code, order F).                              */
start gc_mat(v) global(R, nR);
   return( T(shape(v, R, nR)) );
finish;
/* vec: 10 x 11 matrix -> column-major 110 x 1 vector                        */
start gc_vec(M) global(R, nR);
   return( shape(T(M), nR*R, 1) );
finish;
/* Cumulative probabilities P_{i,>=j} = sum_{l=j}^{R} P_{i,l} (Sect. 4.1),   */
/* summed left to right l = j, j+1, ..., R (G2).                             */
start gc_cum(M) global(R);
   C = j(nrow(M), R, 0);
   do jj = 1 to R;
      a = M[, jj];
      do l = jj+1 to R;
         a = a + M[, l];
      end;
      C[, jj] = a;
   end;
   return(C);
finish;
/* Argument of Phi^{-1} under the authors convention (G1).                  */
start gc_arg(C) global(R, eps);
   A = abs(C - eps);
   A[, 1] = j(nrow(C), 1, 1 - eps);
   return(A);
finish;
/* Phi^{-1} = QUANTILE('NORMAL',p), evaluated as -QUANTILE('NORMAL',1-p) for */
/* p > 0.5 (1-p is exact there), which keeps full accuracy near 1.           */
start gc_probit(p);
   x = j(nrow(p), ncol(p), .);
   do k = 1 to nrow(p)*ncol(p);
      if p[k] > 0.5 then x[k] = -quantile("NORMAL", 1 - p[k]);
      else               x[k] =  quantile("NORMAL", p[k]);
   end;
   return(x);
finish;
/* Sample moments of a vector                                                */
start gc_moments(z);
   n  = nrow(z)*ncol(z);
   m  = z[:];
   s  = sqrt(ssq(z - m)/(n - 1));
   m2 = ssq(z - m)/n;
   m3 = sum((z - m)##3)/n;
   m4 = sum((z - m)##4)/n;
   g1 = m3/m2##1.5;                     /* population skewness              */
   b2 = m4/m2##2;                       /* Pearson kurtosis (normal = 3)    */
   return( n || m || s || g1 || b2 || min(z) || max(z) );
finish;
/* Section 4.2 estimator + reconstruction p.3451.                            */
/* Returns a2, rho, a1 (1 x T), Z (1 x T), Hhat (d x T), PGC (d x T), rc.    */
start gc_fit(a2, rho, a1, Z, Hhat, PGC, rc, PPhi, PTTC, form, div)
      global(R, nR, d, T);
   rc = 0;
   /* least-squares slope, p.3450                                         */
   if form = "CENTRED" then do;
      Pc   = PPhi - repeat(PPhi[:, ], d, 1);   /* centre over the R(R-1)   */
      TTCc = PTTC - PTTC[:];                   /* pairs at each t and TTC   */
      a2   = sum(Pc # repeat(TTCc, 1, T)) / (T * ssq(TTCc));
   end;
   else a2 = sum(PPhi # repeat(PTTC, 1, T)) / (T * ssq(PTTC));
   /* Eq (20), plus sign; admissibility a2^2 > 1                            */
   if a2##2 <= 1 then do;              /* includes a2^2 = 1 (rho = 0)     */
      rc = 1; rho = .; a1 = j(1,T,.); Z = a1; Hhat = j(d,T,.); PGC = Hhat;
      return;
   end;
   rho = sqrt(1 - 1/a2##2);
   /* mean residuals, p.3450 (divisor G3)                                   */
   if div = "PAPER" then dv = d; else dv = T;
   Res = PPhi - a2*repeat(PTTC, 1, T);
   a1  = Res[+, ] / dv;
   /* Eq (21)                                                               */
   Z  = sqrt(1 - rho##2)/rho * a1;
   /* reconstruction p.3451: Phat_{i,>=j} = a1 + a2 P^{Phi,TTC}_{i,>=j}      */
   Hhat = repeat(a1, d, 1) + a2*repeat(PTTC, 1, T);
   PGC  = j(d, T, .);
   do tt = 1 to T;
      F = cdf("NORMAL", gc_mat(Hhat[, tt]));
      /* P^GC_{i,j} = Phi(Phat_{i,>=j}) - Phi(Phat_{i,>=j+1}),              */
      /* Phat_{i,>=R+1} = -infinity, so the last column is Phi(Phat_{i,>=R}) */
      G = (F[, 1:(R-1)] - F[, 2:R]) || F[, R];
      PGC[, tt] = gc_vec(G);
   end;
finish;

/*----------------------------------------------------------------------------
  2.1 Read and validate data
----------------------------------------------------------------------------*/
use WORK.GC_INPUT;
read all var _NUM_ into Pall[colname=vn];
close WORK.GC_INPUT;
print "Input dimensions (rows, columns):" (nrow(Pall)) (ncol(Pall));
if nrow(Pall) ^= d then do; print "ERROR: expected 110 rows."; ok = 0; failMsg = "input does not have 110 rows"; end;
if ncol(Pall) ^= Tall then do; print "ERROR: expected &GC_TALL columns."; ok = 0; failMsg = "input does not have &GC_TALL numeric columns"; end;
if ok then do;
   bad = 0;
   do k = 1 to Tall;
      if upcase(vn[k]) ^= cats("P", k) then bad = bad + 1;
   end;
   if bad > 0 then do; print "ERROR: column names are not P1..P&GC_TALL in order." bad; ok = 0; failMsg = "column names are not P1..P&GC_TALL"; end;
end;
if ok then do;
   if countmiss(Pall) > 0 then do; print "ERROR: missing values in the input."; ok = 0; failMsg = "missing values in the input"; end;
end;
if ok then do;
   if T < 2 | T > Tall then do; print "ERROR: invalid GC_TTRAIN."; ok = 0; failMsg = "invalid GC_TTRAIN"; end;
end;
/* Data fingerprint: expected values for the supplied TMATRIX_110x192.csv,  */
/* which equals the authors public data file (see audit, Section 2).        */
if ok then do;
   fpSumSq = ssq(Pall);
   fp11    = Pall[1, 1];
   fpLast  = Pall[d, Tall];
   /* v1.6: two position-weighted sums added; they change if any entry is    */
   /* altered by more than about 1e-10 or if rows or columns are permuted.   */
   wk = t(1:d);  wt = 1:Tall;
   fpS1 = sum(Pall # (wk * wt));
   fpS2 = sum(Pall # ((mod(wk, 7) + 1) * ((mod(wt, 11) + 1)##2)));
   fpExp   = {1210.916188049091 0.7671985351817944 0.0457399103139013 9434695.724525273 341306.7406942485};
   fpGot   = fpSumSq || fp11 || fpLast || fpS1 || fpS2;
   fpDiff  = max(abs(fpGot - fpExp) / (1 <> abs(fpExp)));
   print "Data fingerprint (sum of squares, P[1,1], P[110,192], weighted sums S1, S2): found / expected";
   print fpGot[format=best18.], fpExp[format=best18.];
   if fpDiff <= 1e-9 then print "Data fingerprint MATCHES TMATRIX_110x192.csv.";
   else print "WARNING: data fingerprint DIFFERS from TMATRIX_110x192.csv; results will not match the reference values." fpDiff;
   call symputx("GC_FPVAL", catx(" ", "sumsq=", putn(fpSumSq,"best18."), "P11=", putn(fp11,"best18."),
                "Plast=", putn(fpLast,"best18."), "S1=", putn(fpS1,"best18."), "S2=", putn(fpS2,"best18."),
                "max rel diff=", putn(fpDiff,"best12.")));
   if fpDiff <= 1e-9 then call symputx("GC_FP", "MATCH");
   else call symputx("GC_FP", "DIFFERS");
end;

if ok then do;
   Ptr = Pall[, 1:T];            /* P^Train: first T_train matrices          */
   print "Training block: columns P1 to" (cats("P",T)) ", T_train =" T
         "; holdout columns not used:" (Tall - T);

   /*-------------------------------------------------------------------------
     2.2 Observed matrices and cumulative probabilities (Sect. 4.1)
   -------------------------------------------------------------------------*/
   Cobs = j(d, T, .);
   rsObs = j(nR, T, .);
   ordObs = 0;
   do tt = 1 to T;
      M = gc_mat(Ptr[, tt]);
      C = gc_cum(M);
      Cobs[, tt] = gc_vec(C);
      rsObs[, tt] = M[, +];
      /* Count cumulative probabilities that increase in j; P_{i,>=j} is */
      /* non-increasing in j for a valid matrix, so 0 is expected. */
      ordObs = ordObs + sum(C[, 2:R] > C[, 1:(R-1)] + 1e-12);
   end;
   jIdx = ceil(t(1:d)/nR);          /* destination index j of each vec entry */
   iIdx = t(1:d) - nR*(jIdx - 1);   /* origin index i                        */
   Jmat = repeat(jIdx, 1, T);

   /*-------------------------------------------------------------------------
     2.3 Boundary census BEFORE any treatment (G1)
   -------------------------------------------------------------------------*/
   c_all_eq1  = sum(Cobs = 1);
   c_all_eq0  = sum(Cobs = 0);
   c_all_gt1  = sum(Cobs > 1);
   c_all_lt0  = sum(Cobs < 0);
   c_all_n1   = sum(Cobs >= 1 - 1e-12);
   c_j1_eq1   = sum((Jmat = 1) # (Cobs = 1));
   c_j1_ne1   = sum((Jmat = 1) # (Cobs ^= 1));
   c_j2_eq1   = sum((Jmat > 1) # (Cobs = 1));
   c_j2_n1    = sum((Jmat > 1) # (Cobs >= 1 - 1e-12));
   c_j2_eq0   = sum((Jmat > 1) # (Cobs = 0));
   c_j2_gt1   = sum((Jmat > 1) # (Cobs > 1));
   cenItem = {"All cells P_{i,>=j}^t (d x T)",
              "exactly 1", "exactly 0", "greater than 1", "less than 0",
              "within 1e-12 of 1 or above",
              "j=1 exactly 1", "j=1 not exactly 1 (rounding of row sum)",
              "j>=2 exactly 1", "j>=2 within 1e-12 of 1 or above",
              "j>=2 exactly 0", "j>=2 greater than 1"};
   cenCount = (d*T) // c_all_eq1 // c_all_eq0 // c_all_gt1 // c_all_lt0 // c_all_n1
              // c_j1_eq1 // c_j1_ne1 // c_j2_eq1 // c_j2_n1 // c_j2_eq0 // c_j2_gt1;
   print "BOUNDARY CENSUS of observed training cumulative probabilities (before treatment)";
   print cenItem[label="Item"] cenCount[label="Count"];
   call symputx("GC_C_EQ1", c_all_eq1);
   call symputx("GC_C_EQ0", c_all_eq0);
   call symputx("GC_C_GT1", c_all_gt1);
   call symputx("GC_C_J2N1", c_j2_n1);

   /* TTC estimate, Sect. 4.2: time average of P^t over the training block  */
   PbarTTC = Ptr[, +] / T;       /* v1.6: renamed; IML names ignore case, */
   CTTC  = gc_vec(gc_cum(gc_mat(PbarTTC)));  /* so Pttc was PTTC        */
   t_eq1 = sum(CTTC = 1);  t_eq0 = sum(CTTC = 0);  t_gt1 = sum(CTTC > 1);
   print "TTC cumulative probabilities: exactly 1, exactly 0, greater than 1:" t_eq1 t_eq0 t_gt1;
   create GC_BOUNDARY_CENSUS var {"cenItem" "cenCount"};
   append; close GC_BOUNDARY_CENSUS;

   /*-------------------------------------------------------------------------
     2.4 Probit transform P^{Phi,t} = Phi^{-1}(P^t_{i,>=j}),
         P^{Phi,TTC} = Phi^{-1}(Phat^TTC_{i,>=j})   (Sect. 4.2)
   -------------------------------------------------------------------------*/
   if bmode = "STOP" then do;
      nb = sum(Cobs <= 0) + sum(Cobs >= 1) + sum(CTTC <= 0) + sum(CTTC >= 1);
      if nb > 0 then do;
         print "ERROR: GC_BOUNDARY=STOP and" nb "cumulative probabilities are 0, 1 or outside (0,1).";
         print "Phi^{-1} is infinite there; the paper prints no rule. See G1.";
         ok = 0; failMsg = "GC_BOUNDARY=STOP and boundary cumulative probabilities exist (expected; see G1)";
      end;
      ArgObs = Cobs;  ArgTTC = CTTC;
   end;
   else do;
      /* G6: j >= 2 tail sums equal to 1 up to rounding are set to 1        */
      nRoundObs = 0; nRoundTTC = 0;
      if roundTol > 0 then do;
         idxR = loc((Jmat > 1) # (abs(Cobs - 1) <= roundTol) # (Cobs ^= 1));
         nRoundObs = ncol(idxR);
         if nRoundObs > 0 then do;
            maxExc = max(abs(Cobs[idxR] - 1));
            nAboveR = sum(Cobs[idxR] > 1);
            print "G6: j>=2 tail sums within GC_ROUNDTOL of 1 set to 1 (count, of which above 1, largest |P-1|):"
                  nRoundObs nAboveR maxExc;
            Cobs[idxR] = 1;
         end;
         idxRT = loc((jIdx > 1) # (abs(CTTC - 1) <= roundTol) # (CTTC ^= 1));
         nRoundTTC = ncol(idxRT);
         if nRoundTTC > 0 then CTTC[idxRT] = 1;
      end;
      call symputx("GC_NROUND", nRoundObs + nRoundTTC);
      ArgObs = j(d, T, .);
      do tt = 1 to T;
         ArgObs[, tt] = gc_vec(gc_arg(gc_mat(Cobs[, tt])));
      end;
      ArgTTC = gc_vec(gc_arg(gc_mat(CTTC)));
   end;
end;

if ok then do;
   nInvalid = sum(ArgObs <= 0) + sum(ArgObs >= 1) + sum(ArgTTC <= 0) + sum(ArgTTC >= 1);
   if nInvalid > 0 then do;
      print "ERROR: Phi^{-1} would be non-finite for" nInvalid "arguments after treatment.";
      nAbove = sum(ArgObs >= 1);  nBelow = sum(ArgObs <= 0);
      if nAbove > 0 then maxArg = max(ArgObs); else maxArg = .;
      print "Arguments >= 1, <= 0, largest argument:" nAbove nBelow maxArg;
      ok = 0;
      failMsg = catx(" ", "Phi^{-1} undefined for", char(nInvalid), "cells (", char(nAbove),
                "with argument >= 1, largest", putn(maxArg, "best18."),
                "). Tail sums exceed 1 beyond GC_ROUNDTOL or GC_ROUNDTOL=0; check the input data");
   end;
end;

if ok then do;
   PPhi = j(d, T, .);
   do tt = 1 to T;
      PPhi[, tt] = gc_probit(ArgObs[, tt]);
   end;
   PTTC = gc_probit(ArgTTC);
   if countmiss(PPhi) + countmiss(PTTC) > 0 then do;
      print "ERROR: non-finite probit values."; ok = 0; failMsg = "non-finite probit values";
   end;
end;

if ok then do;
   print "Probit range, observed (min, max) and TTC (min, max):"
         (min(PPhi)) (max(PPhi)) (min(PTTC)) (max(PTTC));
   idxN1 = loc((Jmat > 1) # (Cobs >= 1 - 1e-12));
   if ncol(idxN1) > 0 then do;
      probJ2N1 = PPhi[idxN1];
      print "Probits of j>=2 cells with P_{i,>=j} numerically 1 (count, min, max):"
            (ncol(idxN1)) (min(probJ2N1)) (max(probJ2N1));
      print "(G2: these values depend on the last bits of the tail sums.)";
   end;

   /*-------------------------------------------------------------------------
     2.5 Primary fit: least squares a2 (p.3450), rho (Eq 20), a1 and Z
         (Eq 21), reconstruction (p.3451)
   -------------------------------------------------------------------------*/
   run gc_fit(a2, rho, a1, Z, Hhat, PGC, rc, PPhi, PTTC, a2form, a1div);
   a2sq = a2##2;
   print "a2 (p.3450), a2^2, A2FORM, A1DIV:" a2 a2sq a2form a1div;
   if rc = 1 then do;
      print "ERROR: a2^2 <= 1, so rho = sqrt(1 - 1/a2^2) (Eq 20) is not real or rho = 0.";
      print "No clipping or absolute value is applied. Estimation stops here.";
      ok = 0; failMsg = catx(" ", "a2^2 <= 1 (a2 =", putn(a2, "best12."), ") so rho in Eq 20 is undefined");
   end;
   if ok & a2 < 0 then print "WARNING: a2 < 0. Eq (20) is still evaluated with the plus sign.";
end;

if ok then do;
   print "rho (Eq 20, plus sign):" rho;

   /*-------------------------------------------------------------------------
     2.6 Diagnostics of reconstructed matrices (no clipping, no row
         normalisation; Sect. 4.3.1 notes GC matrices need not satisfy the
         economic constraints)
   -------------------------------------------------------------------------*/
   E      = Ptr - PGC;
   SSE    = ssq(E);
   RMSEp  = sqrt(SSE/T);            /* Sect. 4.3.2: sqrt(||P - P^GC||_F^2/T) */
   RMSEe  = sqrt(SSE/(d*T));        /* per entry                             */
   nNeg   = sum(PGC < 0);
   if nNeg > 0 then minNeg = min(PGC[loc(PGC < 0)]); else minNeg = 0;
   rsGC   = j(nR, T, .);
   ordGC  = 0;
   do tt = 1 to T;
      G = gc_mat(PGC[, tt]);
      rsGC[, tt] = G[, +];
      Hm = gc_mat(Hhat[, tt]);
      ordGC = ordGC + sum(Hm[, 2:R] > Hm[, 1:(R-1)]);
   end;
   dgItem = {"rows (d)", "columns (T_train)", "missing", "minimum entry", "maximum entry",
             "negative entries", "most negative entry", "entries > 1",
             "max |row sum - 1|", "cumulative ordering violations",
             "SSE ||P^Train - P^Reco||_F^2", "RMSE_paper sqrt(SSE/T)",
             "RMSE_entry sqrt(SSE/(110 T))"};
   dgObs = d // T // countmiss(Ptr) // min(Ptr) // max(Ptr) // sum(Ptr < 0)
           // (min(Ptr) >< 0) // sum(Ptr > 1) // max(abs(rsObs - 1)) // ordObs
           // . // . // .;                /* v1.6: not applicable (was 0)  */
   dgGC  = d // T // countmiss(PGC) // min(PGC) // max(PGC) // nNeg
           // minNeg // sum(PGC > 1) // max(abs(rsGC - 1)) // ordGC
           // SSE // RMSEp // RMSEe;
   print "MATRIX DIAGNOSTICS (training block)";
   print dgItem[label="Item"] dgObs[label="Observed" format=best12.] dgGC[label="GC reconstruction" format=best12.];
   if nNeg > 0 then print "NOTE: negative GC transition probabilities are reported, not removed.";
   create GC_DIAGNOSTICS var {"dgItem" "dgObs" "dgGC"};
   append; close GC_DIAGNOSTICS;

   print "GC reconstruction error on P^Train:" SSE RMSEp RMSEe;
   call symputx("GC_A2",  putn(a2,  "best16."));
   call symputx("GC_RHO", putn(rho, "best16."));
   call symputx("GC_RMSEP", putn(RMSEp, "best16."));
   call symputx("GC_RMSEE", putn(RMSEe, "best16."));

   /*-------------------------------------------------------------------------
     2.7 Z diagnostics (Sect. 4.3.1, Fig. 6)
   -------------------------------------------------------------------------*/
   zm = gc_moments(T(Z));
   print "Zhat (Eq 21): n, mean, SD (n-1), skewness g1, Pearson kurtosis b2, min, max";
   print zm[colname={"n" "mean" "sd" "skew_g1" "kurt_b2" "min" "max"} format=best10.];

   /*-------------------------------------------------------------------------
     2.8 Save outputs
   -------------------------------------------------------------------------*/
   pName = {"a2" "a2_squared" "rho" "T_train" "R" "d" "eps" "SSE" "RMSE_paper" "RMSE_entry"
            "Z_mean" "Z_sd" "Z_skew_g1" "Z_kurt_b2" "Z_min" "Z_max"};
   pVal  = a2 || a2sq || rho || T || R || d || eps || SSE || RMSEp || RMSEe || zm[, 2:7];
   create GC_PARAMS from pVal[colname=pName]; append from pVal; close GC_PARAMS;
   A2FORM = a2form; A1DIV = a1div; BOUNDARY = bmode; BUILD = "&GC_BUILD";
   create GC_SETTINGS var {"BUILD" "A2FORM" "A1DIV" "BOUNDARY" "eps"};
   append; close GC_SETTINGS;

   tOut = t(1:T) || T(a1) || T(Z);
   create GC_Z from tOut[colname={"t" "a1" "Z"}]; append from tOut; close GC_Z;

   ttcOut = iIdx || jIdx || PbarTTC || CTTC || ArgTTC || PTTC;
   create GC_TTC from ttcOut[colname={"i" "j" "P_TTC" "P_TTC_cum" "probit_arg" "PPhi_TTC"}];
   append from ttcOut; close GC_TTC;

   create GC_PRECO_WIDE from PGC;  append from PGC;  close GC_PRECO_WIDE;
   create GC_PTRAIN_WIDE from Ptr; append from Ptr; close GC_PTRAIN_WIDE;

   /* GC_RECO_LONG: one row per (t, i, j); months are stacked in blocks of */
   /* d = 110 rows, in vec (column-major) order within each month. */
   nL = d*T;
   L_t = shape(repeat(t(1:T), 1, d), nL, 1);   /* t = 1 (110 rows), t = 2, ... */
   L_i = repeat(iIdx, T, 1);
   L_j = repeat(jIdx, T, 1);
   L_P   = shape(T(Ptr),  nL, 1);
   L_G   = shape(T(PGC),  nL, 1);
   L_C   = shape(T(Cobs), nL, 1);
   L_Phi = shape(T(PPhi), nL, 1);
   L_H   = shape(T(Hhat), nL, 1);
   lOut = L_t || L_i || L_j || L_P || L_G || L_C || L_Phi || L_H;
   create GC_RECO_LONG from lOut[colname={"t" "i" "j" "P_obs" "P_GC" "P_obs_cum" "PPhi_obs" "PPhi_hat"}];
   append from lOut; close GC_RECO_LONG;

   mModel = {"GC"};  mSpec = cats(a2form, "/", a1div, "/", bmode);
   mSSE = SSE; mRMSEp = RMSEp; mRMSEe = RMSEe; mT = T; mEntries = d*T;
   create GC_METRICS_GC var {"mModel" "mSpec" "mSSE" "mRMSEp" "mRMSEe" "mT" "mEntries"};
   append; close GC_METRICS_GC;

   /*-------------------------------------------------------------------------
     2.9 Sensitivity: the four G3 x G4 combinations (same probits)
   -------------------------------------------------------------------------*/
   if &GC_SENS = 1 then do;
      forms = {"CENTRED", "CENTRED", "UNCENTRED", "UNCENTRED"};
      divs  = {"PAPER", "AUTHORS_CODE", "PAPER", "AUTHORS_CODE"};
      sOut  = j(4, 13, .);
      do s = 1 to 4;
         run gc_fit(sa2, srho, sa1, sZ, sH, sG, src, PPhi, PTTC, forms[s], divs[s]);
         if src = 0 then do;
            sSSE = ssq(Ptr - sG);
            sm = gc_moments(T(sZ));
            sOut[s, ] = s || sa2 || srho || sSSE || sqrt(sSSE/T) || sqrt(sSSE/(d*T))
                        || sm[, 2:7] || sum(sG < 0);
         end;
         else sOut[s, 1:2] = s || sa2;
      end;
      sForm = forms; sDiv = divs;
      sNames = {"Variant" "a2" "rho" "SSE" "RMSE_paper" "RMSE_entry" "Z_mean" "Z_sd"
                "Z_skew_g1" "Z_kurt_b2" "Z_min" "Z_max" "Neg_entries"};
      print "SENSITIVITY TO G3 (a1 divisor) AND G4 (a2 centring); same probits";
      sShow = sOut[, 2:6];  sShowN = sNames[, 2:6];
      print sForm[label="A2FORM"] sDiv[label="A1DIV"] sShow[colname=sShowN format=best10.];
      create GC_SENS_NUM from sOut[colname=sNames]; append from sOut; close GC_SENS_NUM;
      create GC_SENS_LAB var {"sForm" "sDiv"}; append; close GC_SENS_LAB;
   end;
end;

call symputx("GC_OK", ok);
call symputx("GC_FAIL", failMsg);
if ok = 0 then print "GAUSSIAN COPULA: STOPPED - see the ERROR lines above.";
else print "GAUSSIAN COPULA: completed. Outputs in WORK: GC_BOUNDARY_CENSUS GC_TTC GC_PARAMS GC_SETTINGS GC_Z GC_PRECO_WIDE GC_PTRAIN_WIDE GC_RECO_LONG GC_DIAGNOSTICS GC_METRICS_GC GC_SENS_NUM GC_SENS_LAB";
quit;

%macro gc_after_main;
   %put NOTE: GC data fingerprint vs TMATRIX_110x192.csv: &GC_FP &GC_FPVAL;
   %if &GC_OK = 1 and %sysfunc(exist(WORK.GC_METRICS_GC))=0 %then %do;
      %let GC_OK = 0;
      %let GC_FAIL = SAS/IML run-time error in the main step (see the ERROR line in the PROC IML part of the log);
   %end;
   %if &GC_OK ne 1 %then %do;
      %put ERROR: GC main step failed. Reason: %superq(GC_FAIL);
      %gc_stop(Main GC step failed - reason printed on the line above.);
   %end;
   %put NOTE: GC G6 rounding cells set to 1: &GC_NROUND;
   %put NOTE: GC boundary census: P_{i,>=j}=1: &GC_C_EQ1, =0: &GC_C_EQ0, >1: &GC_C_GT1, j>=2 numerically 1: &GC_C_J2N1;
   %put NOTE: GC a2=&GC_A2 rho=&GC_RHO RMSE_paper=&GC_RMSEP RMSE_entry=&GC_RMSEE;
%mend gc_after_main;
%gc_after_main;

/*===========================================================================
  3. Dictionary-learning reconstruction from the FROZEN Algorithm 1
     (K=3, lambda=0.1, N=500, D->A->w, Eq 8). Same 154 matrices, same metric.
===========================================================================*/
/* remove any DL metrics left from an earlier submission */
%macro gc_clear_dl;
   %if %sysfunc(exist(WORK.GC_METRICS_DL)) %then %do;
      proc datasets lib=work nolist; delete GC_METRICS_DL; quit;
   %end;
%mend gc_clear_dl;
%gc_clear_dl;

%macro gc_dl_include;
   %if &GC_DL_SOURCE=INCLUDE %then %do;
      %local c cand;
      /* v1.6: also accept the names under which the same frozen file has    */
      /* been saved (EG adds suffixes such as _1 or (1) to copies)           */
      %do c = 1 %to 5;
         %if %sysfunc(fileexist(%superq(GC_A1_FILE)))=0 %then %do;
            %if &c=1 %then %let cand = Algorithm1_Allouche_Exact_Final_v1_1_1.sas;
            %if &c=2 %then %let cand = Algorithm1_Allouche_Exact_Final_v1_1_1 (1).sas;
            %if &c=3 %then %let cand = Algorithm1_Allouche_Exact_Final_v1_1 (1).sas;
            %if &c=4 %then %let cand = Algorithm1_Allouche_Exact_Final_v1.sas;
            %if &c=5 %then %let cand = Algorithm1_Allouche_Exact_Final_v1_1.sas;
            %if %sysfunc(fileexist(%superq(GC_DATAPATH)&GC_SEP.&cand)) %then
               %let GC_A1_FILE = %superq(GC_DATAPATH)&GC_SEP.&cand;
         %end;
      %end;
      /* the file must carry the frozen Algorithm 1 build label              */
      %let GC_A1_BUILDOK = 0;
      %if %sysfunc(fileexist(%superq(GC_A1_FILE))) %then %do;
         data _null_;
            infile "%superq(GC_A1_FILE)" lrecl=32767 end=eof;
            input;
            retain found 0;
            if index(_infile_, 'A1-EXACT-v1-20261108') then found = 1;
            if eof then call symputx('GC_A1_BUILDOK', found);
         run;
         %if &GC_A1_BUILDOK ne 1 %then %do;
            %put WARNING: %superq(GC_A1_FILE) does not contain build label A1-EXACT-v1-20261108. It is not run.;
            %let GC_A1_FILE = NOT_THE_FROZEN_FILE;
         %end;
      %end;
      %if %sysfunc(fileexist(%superq(GC_A1_FILE)))=0 %then %do;
         %put WARNING: Algorithm 1 file not found: %superq(GC_A1_FILE);
         %put WARNING: GC results are still produced. DL comparison uses WORK.DL_P_FITTED if present.;
      %end;
      %else %do;
         %put NOTE: Running the frozen Algorithm 1 file unchanged (build A1-EXACT-v1-20261108): %superq(GC_A1_FILE);
         %include "%superq(GC_A1_FILE)";
      %end;
   %end;
%mend gc_dl_include;
%gc_dl_include;

%macro gc_dl;
   %if &GC_DL_SOURCE=NONE %then %do;
      %put NOTE: GC_DL_SOURCE=NONE - no DL comparison.;
      %return;
   %end;
   %if %sysfunc(exist(&GC_DL_DS))=0 %then %do;
      %put WARNING: &GC_DL_DS not found. Run Algorithm 1 first in this session or set GC_DL_SOURCE=INCLUDE.;
      %put WARNING: No DL comparison produced.;
      %return;
   %end;
   proc iml;
      R = &GC_R; d = (R-1)*R; T = &GC_TTRAIN;
      use WORK.GC_PTRAIN_WIDE; read all var _NUM_ into Ptr; close WORK.GC_PTRAIN_WIDE;
      use &GC_DL_DS; read all var _NUM_ into DA; close &GC_DL_DS;
      print "DL reconstruction D*A from &GC_DL_DS: dimensions" (nrow(DA)) (ncol(DA));
      okdl = 1;
      if nrow(DA) ^= d | ncol(DA) ^= T then do;
         print "ERROR: DL reconstruction is not 110 x T_train; DL comparison skipped.";
         okdl = 0;
      end;
      if okdl = 1 then do;
         if countmiss(DA) > 0 then do;
            print "ERROR: missing values in the DL reconstruction."; okdl = 0;
         end;
      end;
      if okdl = 1 then do;
         SSE    = ssq(Ptr - DA);
         mModel = {"DL"};
         mSpec  = "Algorithm 1 frozen (no DL_RUNINFO found)";
         if exist("WORK.DL_RUNINFO") then do;
            use WORK.DL_RUNINFO;
            read all var {K Lambda N IterationsDone Completed T_train FitTerm TrainRMSE};
            close WORK.DL_RUNINFO;
            mSpec = cats("Algorithm 1 K=", K, " lambda=", Lambda, " N=", N,
                         " iter=", IterationsDone, " completed=", Completed);
            print "DL run info: K, lambda, N, iterations, completed, T_train, FitTerm, TrainRMSE";
            print K Lambda N IterationsDone Completed T_train FitTerm TrainRMSE;
            if T_train ^= T then print "WARNING: DL T_train differs from GC_TTRAIN.";
            if abs(FitTerm - SSE) > 1e-6*max(1, SSE) then
               print "WARNING: recomputed SSE differs from DL FitTerm; DL may not be fitted on this P^Train." SSE FitTerm;
            else print "Check passed: recomputed SSE equals DL FitTerm (same training data)." SSE FitTerm;
            if abs(FitTerm - SSE) > 1e-6*max(1, SSE) then call symputx("GC_DL_CHECK", "SSE DIFFERS from DL FitTerm");
            else call symputx("GC_DL_CHECK", "SSE equals DL FitTerm");
         end;
         mSSE = SSE; mRMSEp = sqrt(SSE/T); mRMSEe = sqrt(SSE/(d*T)); mT = T; mEntries = d*T;
         print "DL reconstruction error on P^Train (SSE, RMSE_paper, RMSE_entry):" mSSE mRMSEp mRMSEe;
         call symputx("GC_DL_SSE",   putn(mSSE,   "best16."));
         call symputx("GC_DL_RMSEP", putn(mRMSEp, "best16."));
         call symputx("GC_DL_RMSEE", putn(mRMSEe, "best16."));
         nNegDL = sum(DA < 0);
         print "DL reconstruction: negative entries, min, max:" nNegDL (min(DA)) (max(DA));
         create GC_METRICS_DL var {"mModel" "mSpec" "mSSE" "mRMSEp" "mRMSEe" "mT" "mEntries"};
         append; close GC_METRICS_DL;
      end;
   quit;
%mend gc_dl;
%gc_dl;
%put NOTE: GC vs DL on the same P^Train (SSE, RMSE_paper, RMSE_entry);
%put NOTE: GC  : &GC_RMSEP (paper)  &GC_RMSEE (entry);
%put NOTE: DL  : SSE=&GC_DL_SSE RMSE_paper=&GC_DL_RMSEP RMSE_entry=&GC_DL_RMSEE check: &GC_DL_CHECK;

%macro gc_metrics;
   data GC_METRICS;
      length mModel $4 mSpec $100;
      set GC_METRICS_GC
      %if %sysfunc(exist(WORK.GC_METRICS_DL)) %then GC_METRICS_DL;
      ;
   run;
%mend gc_metrics;
%gc_metrics;

/*===========================================================================
  4. Reports, Fig. 6-type graphs, exports
===========================================================================*/
data GC_Z;
   set GC_Z;
   format Month monyy7.;
   Month = intnx('month', "&GC_START"d, t - 1);
   label t = "Training observation t" Z = "Zhat (Eq 21)" a1 = "a1hat";
run;

data GC_METRICS;
   set GC_METRICS;
   rename mModel = Model mSpec = Spec mSSE = SSE mRMSEp = RMSE_paper
          mRMSEe = RMSE_entry mT = T_train mEntries = Entries;
   label mRMSEp = "sqrt(||P-Preco||_F^2/T) (Sect. 4.3.2)"
         mRMSEe = "sqrt(||P-Preco||_F^2/(110 T))";
run;

title "GC (Allouche et al. 2024, Sect. 4): settings and estimated parameters";
proc print data=GC_SETTINGS noobs; run;
proc print data=GC_PARAMS noobs; format _numeric_ best12.; run;
title "Boundary census of observed cumulative probabilities (before treatment)";
proc print data=GC_BOUNDARY_CENSUS noobs label;
   label cenItem = "Item" cenCount = "Count";
run;
title "Matrix diagnostics: observed P^Train vs GC reconstruction";
proc print data=GC_DIAGNOSTICS noobs label;
   label dgItem = "Item" dgObs = "Observed" dgGC = "GC";
   format dgObs dgGC best12.;
run;
title "Reconstruction error on the same 154 training matrices";
proc print data=GC_METRICS noobs label; format SSE RMSE_paper RMSE_entry best12.; run;

%macro gc_print_sens;
   %if &GC_SENS=1 %then %do;
      data GC_SENSITIVITY;
         merge GC_SENS_LAB(rename=(sForm=A2FORM sDiv=A1DIV)) GC_SENS_NUM;
      run;
      title "Sensitivity: a2 centring (G4) x a1 divisor (G3)";
      proc print data=GC_SENSITIVITY noobs; format _numeric_ best10.; run;
   %end;
%mend gc_print_sens;
%gc_print_sens;

title "Zhat summary (PROC MEANS: SKEWNESS and KURTOSIS are the bias-adjusted SAS versions; KURTOSIS is excess)";
proc means data=GC_Z n mean std skewness kurtosis min max maxdec=6;
   var Z;
run;
title "TTC cumulative probabilities and probits (Sect. 4.2)";
proc print data=GC_TTC noobs; format _numeric_ best12.; run;

ods graphics on;
title "Fig. 6a type: histogram of Zhat on P^Train with N(0,1) density";
proc sgplot data=GC_Z;
   histogram Z;
   density Z / type=normal(mu=0 sigma=1) legendlabel="N(0,1)" lineattrs=(thickness=2);
   xaxis label="Zhat";
run;
title "Fig. 6b type: Zhat over the training period";
proc sgplot data=GC_Z;
   series x=Month y=Z / lineattrs=(thickness=2);
   refline 0 / axis=y;
   xaxis label="Month (labels from GC_START)";
   yaxis label="Zhat";
run;
title;

%macro gc_export;
   %if &GC_EXPORT ne 1 %then %return;
   %local ds dslist n k;
   %let dslist = GC_BOUNDARY_CENSUS GC_TTC GC_PARAMS GC_SETTINGS GC_Z GC_PRECO_WIDE GC_RECO_LONG GC_DIAGNOSTICS GC_METRICS;
   %if &GC_SENS=1 %then %let dslist = &dslist GC_SENSITIVITY;
   %let n = %sysfunc(countw(&dslist));
   %do k = 1 %to &n;
      %let ds = %scan(&dslist, &k);
      data WORK._GCX;                       /* full precision in the CSV  */
         set &ds;
         format _numeric_ best32.;
         %if &ds=GC_Z %then %do; format Month yymmd7.; %end;
      run;
      proc export data=WORK._GCX outfile="%superq(GC_OUTPATH)&GC_SEP.&ds..csv" dbms=csv replace;
      run;
   %end;
   %put NOTE: GC CSV exports written to %superq(GC_OUTPATH);
%mend gc_export;
%gc_export;

%put NOTE: GAUSSIAN COPULA BENCHMARK finished - build &GC_BUILD;
