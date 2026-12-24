/* ============================================================================
   ALGORITHM 1 - DICTIONARY LEARNING (DL)  -  ALLOUCHE, GOBET, LAGE & MANGIN
   (2024), "Structured dictionary learning of rating migration matrices for
   credit risk modeling", Computational Statistics 39, 3431-3456.

   File   : Algorithm1_Allouche_Exact_Final_v1.sas
   Build  : A1-EXACT-v1-20261108
   Target : SAS 9.4 M3 with SAS/IML, run from SAS Enterprise Guide 7.1
   Status : NOT YET EXECUTED IN SAS. Statically checked; the same algorithm
            was cross-checked in Python (see Algorithm1_Run_Checklist.md).
   Parent : BWIR671_Algorithm_One_with_Section_4_4_Graphs.sas (SHA-256
            48bbbaf8...), which is NOT modified.

   CONTROLLING SPECIFICATION: Algorithm 1 as printed on p.3442 of the paper.
     Input : P (d x T), K, lambda > 0, N
     Output: D, A, w
     1  initialise D (d x K) and A (K x T)
     2  for i = 1:N
     3-4   dictionary update: for k = 1:K, d_k by QP s.t. vec^-1(d_k) in M^E n M^S
     5-6   codings update   : for k = 1:K, alpha_k by QP s.t. alpha_k^t >= 0
     7-8   coefficient update: for k = 1:K, w_k by Equation (8)

   PAPER CORRESPONDENCE
     Problem (4)  min ||P - D A||_F^2 + lambda * R_AR(A, w),
                  D in Omega, alpha_k^t >= 0                 -> module A1OBJ
     Eq. (5)      R_AR = sum_k sum_{t=1}^{T-1} (a_k^{t+1} - abar_k
                         - w_k (a_k^t - abar_k))^2
                  = sum_k a_k' M H_wk M a_k, M = I - J/T     -> module A1REG
     Prop. 1 /(10)-(12)  QP for d_k: Hessian 2*||a_k||^2 I_d,
                  linear term -2 * Ptilde_k * a_k'          -> D update
     Prop. 2 /(13) QP for a_k: Hessian 2*||d_k||^2 I_T
                  + 2*lambda*M H_wk M, linear term -2 Ptilde_k' d_k -> A update
     Eq. (8)      w_k = sum_{t=1}^{T-1}(a^{t+1}-abar)(a^t-abar)
                        / sum_{t=1}^{T-1}(a^t-abar)^2       -> w update
     Sect. 1.5.2  M^S: row sums 1, entries >= 0; M^E: M_{i,>=j} <= M_{i',>=j}
                  for all j in [R], i < i' (adjacent rows imply all pairs);
                  vec = column-major                         -> SCON, ECON
     Sect. 3      80/20 chronological split; DL fitted on P^Train;
                  K = 3, lambda = 0.1, N = 500 iterations.

   IMPLEMENTATION CONVENTIONS NOT FIXED BY THE PAPER (each disclosed):
     C1  Initialisation (line 1 does not say how): D = K training columns drawn
         at random (with replacement), A ~ Uniform(0,1), as in the lecturer's
         code. Line 1 initialises only D and A, but line 6 needs w in the first
         iteration: w is started at 1, as in the lecturer's code.
     C2  QP solver: SAS NLPQUA (active set). The paper used an interior point
         method; the QP solutions are the same, the solver differs. NLPQUA
         limits MAXIT=2000 / MAXFU=10000 as in the project's Algorithm 2 code.
     C3  Training length T = int(T_all*0.8)+1 = 154 (the lecturer's reading;
         equals the authors' n_test = int(0.2*192) = 38 test months).
     C4  If Eq. (8) is undefined (a constant coding row) or a QP fails, the run
         stops and reports it; nothing is substituted.

   DIFFERENCES FROM THE PARENT FILE (details: Algorithm1_Change_Log.md)
     - update order D -> A -> w (parent: A -> D -> w);
     - w by Equation (8) (parent default: Remark 1 normalised form);
     - exactly N iterations (parent: stop when relative change < 1e-5);
     - holdout nonnegative projection removed (not part of Algorithm 1; the
       paper's holdout step is the OLS projection of Algorithm 2);
     - K-generic outputs, run-summary dataset, Section 4.4 graphs kept as
       clearly separated post-processing.
   ============================================================================ */

options nodate nonumber;

/* ============================== EDIT HERE ================================= */
%let DATAPATH   = C:\Users\YOUR_USERNAME\Downloads;  /* folder with tmatrix.sas7bdat */
%let DATASET    = TMATRIX;     /* SAS data set name in DATAPATH                */
%let IMPORT_CSV = 0;           /* 1 = build the data set from CSVFILE first    */
%let CSVFILE    = &DATAPATH\TMATRIX_110x192.csv;
%let K          = 3;           /* number of atoms (paper Sect. 3: K = 3)        */
%let LAMBDA     = 0.1;         /* regularisation (paper Sect. 3: lambda = 0.1)  */
%let N          = 500;         /* iterations (paper Sect. 3.2.1: 500)           */
%let SEED       = 20261029;    /* random seed for the initialisation (C1)       */
%let TRAIN      = 0.8;         /* 80/20 chronological split (paper Sect. 3.1)   */
%let R          = 11;          /* rating states incl. default                   */
%let QPMAXIT    = 2000;        /* NLPQUA MAXIT (C2)                              */
%let QPMAXFU    = 10000;       /* NLPQUA MAXFU (C2)                              */
/* ========================================================================== */

libname code "&DATAPATH";

/* Optional: build the input data set from the CSV (110 rows x P1-P192).     */
%macro a1_import;
   %if &IMPORT_CSV=1 %then %do;
      data code.&DATASET;
         infile "&CSVFILE" dsd firstobs=2 lrecl=65535 truncover;
         input P1-P192;
      run;
   %end;
%mend a1_import;
%a1_import;

proc iml;

/* --------------------------- SETTINGS ------------------------------------ */
K      = &K;
lam    = &LAMBDA;
N      = &N;
seed   = &SEED;
Train  = &TRAIN;
R      = &R;
dd     = (R-1)*R;                 /* d = 110                                   */
tc     = J(1,13,.);
tc[1]  = &QPMAXIT;                /* NLPQUA MAXIT (C2)                         */
tc[2]  = &QPMAXFU;                /* NLPQUA MAXFU (C2)                         */
opt    = {0 0};                   /* minimise, no NLPQUA printing              */

/* --------------------------- READ DATA ----------------------------------- */
use code.&DATASET;
read all var _NUM_ into P_in;
close code.&DATASET;
nRows = nrow(P_in);
T_all = ncol(P_in);
print "ALGORITHM 1 (Allouche et al. 2024) - build A1-EXACT-v1-20261108";
print "Input dimensions (rows d, columns T_all):" nRows T_all;

inputValid = 1;
if nRows ^= dd then do;
   print "ERROR: expected (R-1)*R = 110 rows (one vectorised 10 x 11 matrix per column).";
   inputValid = 0;
end;
if T_all < 3 then do;
   print "ERROR: too few columns.";
   inputValid = 0;
end;
if inputValid = 1 then do;
   if nmiss(P_in) > 0 then do;
      print "ERROR: missing values in the input matrix.";
      inputValid = 0;
   end;
end;
if K < 1 | lam <= 0 | N < 1 then do;
   print "ERROR: Algorithm 1 requires K >= 1, lambda > 0 and N >= 1.";
   inputValid = 0;
end;

/* ------------------- EXPERIMENTAL DESIGN (paper Sect. 3.1) --------------- */
/* Algorithm 1 is applied to the training block P^Train (C3).                */
if inputValid = 1 then do;
   /* int(192*0.8)+1 = 154 training months; the cap T_all-1 keeps at least */
   /* one holdout month (38 here). */
   T = min(int(T_all*Train)+1, T_all-1);
   P = P_in[,1:T];
   print "Training columns used by Algorithm 1 (T) and test columns left out:" T (T_all-T);
   rsErr = 0;
   do tt = 1 to T_all;
      Mt = shapecol(P_in[,tt], R-1, R);     /* column-major 10 x 11 */
      rsErr = max(rsErr, max(abs(Mt[,+] - 1)));
   end;
   print "Data check: largest row-sum error of the 10 x 11 input matrices:" rsErr;
end;
else T = 2;

/* ------------------ CONSTRAINT SET Omega (paper Sect. 1.5.2) ------------- */
/* Columns 1..dd: coefficients of vec(d_k) (column-major 10 x 11);           */
/* column dd+1: NLPQUA operator (0 equality, -1 '<='); column dd+2: rhs.     */
/* M^S : 10 row sums = 1 (SCON) and entries >= 0 (bound row of BLC_D).       */
/* M^E : for j = 1..R and adjacent rows i, i+1:                              */
/*       sum_{m>=j} M_{i,m} - sum_{m>=j} M_{i+1,m} <= 0  (ECON, 9*R rows).   */
/* Same construction as the lecturer's code (Professor_Code_Snippets.sas).   */
nR   = R-1;
/* Diff (9 x 10): row i minus row i+1, applied to one column of M at a time. */
Diff = (I(R-2) || J(R-2,1,0)) - (J(R-2,1,0) || I(R-2));
scon = repeat(I(nR),1,R) || J(nR,1,0) || J(nR,1,1);
econ = repeat(Diff,1,R) || J(R-2,1,-1) || J(R-2,1,0);
/* Block jj puts zeros on columns 1..jj-1, so Diff acts on the tail sums  */
/* over columns jj..R; the jj = 1 block is the ECON initialisation above.  */
do jj = 2 to R;
   econ = econ // ( J(R-2,(R-1)*(jj-1),0) || repeat(Diff,1,R-jj+1)
                    || J(R-2,1,-1) || J(R-2,1,0) );
end;
/* BLC_D rows 1-2: lower bound 0 and no upper bound on each entry of d_k. */
blc_D = ((J(1,dd,0) // J(1,dd,.)) || J(2,2,.)) // scon // econ;
blc_A = J(2,T,.);                 /* alpha_k^t >= 0, no upper bound          */
blc_A[1,] = 0;
print "Constraint matrices (rows x cols): SCON, ECON, BLC_D"
      (nrow(scon)) (ncol(scon)) (nrow(econ)) (ncol(econ)) (nrow(blc_D)) (ncol(blc_D));

/* ------------------ REGULARISATION MATRIX (paper Eq. 5, Prop. 2) --------- */
/* R_k = M H_wk M with M = I - J/T and H_wk tridiagonal (w^2, 1+w^2, ..., 1;  */
/* off-diagonal -w), so that a' R_k a equals the k-th term of Eq. (5).        */
/* Evaluated with the row-sum identity used in the parent file (checked     */
/* against the explicit product below).                                     */
start A1REG(wk) global(T);
   Hd = j(T,1,1+wk##2);
   Hd[1] = wk##2;
   Hd[T] = 1;
   Hwk = diag(Hd);
   do jj = 1 to T-1;
      Hwk[jj,jj+1] = -wk;
      Hwk[jj+1,jj] = -wk;
   end;
   rSum = Hd;
   do jj = 1 to T-1;
      rSum[jj]   = rSum[jj]   - wk;
      rSum[jj+1] = rSum[jj+1] - wk;
   end;
   Rk = Hwk - repeat(rSum`,T,1)/T - repeat(rSum,1,T)/T
        + (sum(rSum)/(T##2))*J(T,T,1);
   return(Rk);
finish;

/* ------------------ OBJECTIVE OF PROBLEM (4) ----------------------------- */
start A1OBJ(Pm, Dm, Am, wv, lambda) global(T);
   val = ssq(Pm - Dm*Am);
   do kk = 1 to nrow(Am);
      val = val + lambda*Am[kk,]*A1REG(wv[kk])*Am[kk,]`;
   end;
   return(val);
finish;

/* ------------------ INDEPENDENT CHECK OF R_AR (diagnostic) --------------- */
start A1RAR(a, wk);                /* direct sum of Eq. (5) for one row      */
   Tn = ncol(a);
   ab = sum(a)/Tn;
   e  = (a[2:Tn] - ab) - wk*(a[1:(Tn-1)] - ab);
   return(ssq(e));
finish;

status   = 1;                      /* 1 = running/complete, 0 = stopped      */
failIter = .;  failAtom = .;  failStep = "          ";  rcFail = .;
nIter    = 0;

if inputValid = 1 then do;

   /* Self-checks of the building blocks (diagnostic only). */
   wTest = 0.7;
   M     = I(T) - J(T,T,1/T);
   Hd    = j(T,1,1+wTest##2);  Hd[1] = wTest##2;  Hd[T] = 1;
   Hx    = diag(Hd);
   do jj = 1 to T-1;  Hx[jj,jj+1] = -wTest;  Hx[jj+1,jj] = -wTest;  end;
   regErr = max(abs(A1REG(wTest) - M*Hx*M));
   aTest  = 0.5 + 0.3*sin(1:T);
   rarErr = abs(aTest*A1REG(wTest)*aTest` - A1RAR(aTest, wTest));
   print "Check: max |R_k - M H M| and |a'R_k a - Eq.(5)| (both ~0 expected):" regErr rarErr;
   free M Hx;

   /* ---------------- LINE 1: INITIALISE D AND A (convention C1) -------- */
   call randseed(seed, 1);
   D = P[, int(randfun(K,"uniform")*T)+1];
   A = randfun(K||T, "uniform");
   w = J(K,1,1);

   objHist = J(N+1,1,.);
   relHist = J(N+1,1,.);
   objHist[1] = A1OBJ(P, D, A, w, lam);
   nIncrease = 0;
   print "Initial objective of problem (4):" (objHist[1]);

   /* ---------------- LINE 2: FOR i = 1 : N ------------------------------ */
   do it = 1 to N;
      if status = 1 then do;

         /* LINES 3-4: DICTIONARY UPDATE, k = 1..K (Prop. 1, Eq. 10-12)   */
         do kk = 1 to K;
            if status = 1 then do;
               /* P_k: part of P not explained by the other K-1 atoms (block update). */
               if K > 1 then Pk = P - D[,remove(1:K,kk)]*A[remove(1:K,kk),];
               else Pk = P;
               ak  = A[kk,];
               if ssq(ak) <= 0 then do;   /* Prop. 1 needs alpha_k nonzero */
                  status = 0; failIter = it; failAtom = kk; failStep = "D (a_k=0)";
               end;
               else do;
                  /* NLPQUA minimises 0.5*x`Hx + c`x; ||P_k - d a_k||^2 gives */
                  /* H = 2||a_k||^2 I and c = -2 P_k a_k` (constant term dropped). */
                  H_D = 2*ssq(ak)*I(dd);
                  c_D = -2*Pk*ak`;
                  d0  = D[,kk];
                  call nlpqua(rc, dres, H_D, d0, opt, blc_D, tc, , , c_D);
                  if rc > 0 then D[,kk] = dres`;
                  else do;
                     status = 0; failIter = it; failAtom = kk; failStep = "D (NLPQUA)"; rcFail = rc;
                  end;
               end;
            end;
         end;

         /* LINES 5-6: CODINGS UPDATE, k = 1..K (Prop. 2, Eq. 13)          */
         do kk = 1 to K;
            if status = 1 then do;
               /* P_k: part of P not explained by the other K-1 atoms (block update). */
               if K > 1 then Pk = P - D[,remove(1:K,kk)]*A[remove(1:K,kk),];
               else Pk = P;
               dk  = D[,kk];
               /* Eq. (13): ||P_k - d_k a||^2 + lambda a R_k a` gives */
               /* H = 2||d_k||^2 I + 2 lambda R_k and c = -2 P_k` d_k. */
               H_A = 2*ssq(dk)*I(T) + 2*lam*A1REG(w[kk]);
               c_A = -2*(dk`*Pk)`;
               a0  = A[kk,]`;
               call nlpqua(rc, ares, H_A, a0, opt, blc_A, tc, , , c_A);
               if rc > 0 then A[kk,] = ares;
               else do;
                  status = 0; failIter = it; failAtom = kk; failStep = "A (NLPQUA)"; rcFail = rc;
               end;
            end;
         end;

         /* LINES 7-8: COEFFICIENT UPDATE, k = 1..K, EQUATION (8)          */
         do kk = 1 to K;
            if status = 1 then do;
               ak   = A[kk,];
               abar = sum(ak)/T;
               x    = ak[1:(T-1)] - abar;        /* alpha^t     - abar      */
               y    = ak[2:T]     - abar;        /* alpha^{t+1} - abar      */
               den  = ssq(x);
               if den > 0 then w[kk] = sum(x#y)/den;
               else do;                          /* Eq. (8) undefined (C4) */
                  status = 0; failIter = it; failAtom = kk; failStep = "w (Eq.8)";
               end;
            end;
         end;

         /* Objective of problem (4) after the full iteration (diagnostic). */
         if status = 1 then do;
            nIter = it;
            objHist[it+1] = A1OBJ(P, D, A, w, lam);
            relHist[it+1] = abs(objHist[it+1]-objHist[it]) / max(1,abs(objHist[it]));
            /* Relative tolerance 1e-8 so that solver rounding is not counted. */
            if objHist[it+1] > objHist[it] + 1e-8*max(1,abs(objHist[it])) then
               nIncrease = nIncrease + 1;
            if mod(it,50) = 0 | it = 1 then do;
               objNow = objHist[it+1];
               relNow = relHist[it+1];
               file log;
               put "A1PROG it=" it " objective=" objNow " relChange=" relNow;
            end;
         end;
      end;
   end;

   /* ---------------- RESULTS AND DIAGNOSTICS ---------------------------- */
   if status = 1 then print "Algorithm 1 completed all N iterations:" nIter;
   else do;
      print "ALGORITHM 1 STOPPED - iteration, atom, step, NLPQUA return code:"
            failIter failAtom failStep rcFail;
   end;

   objFinal  = objHist[nIter+1];
   fitTerm   = ssq(P - D*A);
   regTerm   = objFinal - fitTerm;
   rmse      = sqrt(fitTerm/(dd*T));
   maxNegD   = max(0, -min(D));
   maxRowErr = max(abs(scon[,1:dd]*D - 1));
   maxEcon   = max(0, max(econ[,1:dd]*D));
   minA      = min(A);
   maxAbsW   = max(abs(w));
   print "Objective of (4): final, data-fit term, lambda*R_AR term:" objFinal fitTerm regTerm;
   print "Training RMSE per entry:" rmse;
   print "Feasibility of D (max negative entry, max row-sum error, max M^E violation):"
         maxNegD maxRowErr maxEcon;
   print "Smallest coding coefficient (>= 0 expected):" minA;
   print "Iterations with an objective increase (0 expected; each step minimises its block):" nIncrease;
   print "Learned w (Equation 8); note that Eq. (8) is not restricted to [-1,1] (Remark 1):" w;
   if maxAbsW >= 1 then print "NOTE: some |w_k| >= 1 under Equation (8).";

   /* ---------------- SAVE OUTPUTS (WORK library) ------------------------ */
   cn = compress("Atom" + char(1:K));
   create DL_D from D[colname=cn];   append from D;   close DL_D;
   A_out = A`;
   create DL_A_Train from A_out[colname=cn];   append from A_out;   close DL_A_Train;
   wOut = t(1:K) || w;
   create DL_w from wOut[colname={"Atom" "w"}];   append from wOut;   close DL_w;
   /* Iteration 0 holds the objective at the random initialisation. */
   itOut = t(0:nIter) || objHist[1:(nIter+1)] || relHist[1:(nIter+1)];
   create DL_Objective from itOut[colname={"Iteration" "Objective" "RelChange"}];
   append from itOut;   close DL_Objective;
   P_hat = D*A;
   create DL_P_Fitted from P_hat;   append from P_hat;   close DL_P_Fitted;
   info = K || lam || N || nIter || status || seed || T || objHist[1] || objFinal
          || fitTerm || regTerm || rmse || maxNegD || maxRowErr || maxEcon || minA
          || maxAbsW || nIncrease || failIter || failAtom || rcFail;
   create DL_RunInfo from info[colname={"K" "Lambda" "N" "IterationsDone" "Completed"
          "Seed" "T_train" "ObjInitial" "ObjFinal" "FitTerm" "RegTerm" "TrainRMSE"
          "MaxNegD" "MaxRowSumErr" "MaxEconViol" "MinA" "MaxAbsW"
          "ObjIncreases" "FailIter" "FailAtom" "FailRC"}];
   append from info;   close DL_RunInfo;
   print "Outputs in WORK: DL_D, DL_A_Train, DL_w, DL_Objective, DL_P_Fitted, DL_RunInfo.";
end;
else print "ALGORITHM 1 NOT RUN: input checks failed.";
quit;

/* ============================================================================
   POST-PROCESSING (NOT PART OF ALGORITHM 1): Section 4.4 tables and graphs of
   the estimated training codings. Reads only the saved outputs; changes
   nothing in D, A or w. Training month t = 1 is January 2004.
   ============================================================================ */
%macro a1_post;
   %if %sysfunc(exist(WORK.DL_A_TRAIN)) %then %do;
      data DL_A_Train_Plot;
         set DL_A_Train;
         Observation = _n_;
         Month = intnx('month', '01JAN2004'd, _n_-1);
         format Month monyy7.;
      run;
      proc transpose data=DL_A_Train_Plot out=DL_A_Train_Long(rename=(COL1=Coefficient)) name=Atom;
         by Observation Month;
         var Atom:;
      run;
      ods graphics on;
      proc print data=DL_RunInfo noobs;
         title "Algorithm 1 run summary (K=&K, lambda=&LAMBDA, N=&N, seed=&SEED)";
      run;
      proc print data=DL_w noobs;
         title "Learned AR coefficients w (Equation 8)";
      run;
      proc sgplot data=DL_Objective;
         title "Objective of problem (4) by iteration";
         series x=Iteration y=Objective;
         yaxis type=log label="Objective (log scale)";
      run;
      proc sgplot data=DL_A_Train_Long;
         title "Estimated training codings A (one series per atom)";
         series x=Month y=Coefficient / group=Atom;
         yaxis label="Coding coefficient" min=0;
      run;
      proc sgpanel data=DL_A_Train_Long;
         title "Estimated training codings by atom";
         panelby Atom / columns=1 novarname;
         series x=Month y=Coefficient;
      run;
      proc means data=DL_A_Train mean std min max maxdec=6;
         var Atom:;
         title "Descriptive statistics of the training codings";
      run;
      title;
      ods graphics off;
   %end;
%mend a1_post;
%a1_post;
