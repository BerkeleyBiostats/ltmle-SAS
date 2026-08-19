*****************************************************************************************;
* Adapted from ltmle_2015-11-30.sas (BerkeleyBiostats/ltmle-SAS)                          *;
* Original: %LET mechanism parameters (lines 30-47) and the %TRUTH macro (lines 82-127), *;
* which simulate the longitudinal data-generating mechanism used to compute the true      *;
* intervention-specific means psi_0 that the TMLE targets.                                *;
* Adapted to run standalone: no external %include, no libname to disk, and the Monte      *;
* Carlo sample size is reduced from 1,000,000 to 2,000 so the run completes quickly.       *;
* The mechanism formulas (g0_A, Q0_dL, g0_dC, Q0_dN) are copied verbatim from the source.  *;
*****************************************************************************************;
options nofmtErr;
title 'TMLE FOR CUMULATIVE DEATH PROBABILITY AT TIME K+1: SIMULATION (scaled-down)';

%LET ncounter = 1000;
%LET myseed=715;
%LET n=1000;
%LET id = ID;
%LET t = k;
%LET A = A;
%LET K=10;
%LET eta = 2;

%LET g_lower_bound=0.01;
%LET g_upper_bound=0.99;

%LET X = W1 W2 W3 W4;
%LET nX = %sysfunc(COUNTW(&X, ' '));

**************************************;
* BASELINE FIXED TREATMENT MECHANISM *;
**************************************;
%LET g0_A = 1/(1+exp(-1*&eta*(0.001*W1 + 0.01*W2 - 0.5*W3 + 0.5*W4 - 0.2*W3*W1))) ;
%LET g_Afitform = W1 W4; * <- FUNCTIONAL FORM FITTED BY GLM *;

**************************************;
* TIME-DEPENDENT COVARIATE MECHANISM *;
**************************************;
%LET Q0_dL = 1/(1+exp(-1*(-3 + 0.01*W1 -0.5*A + 0.01*&t))) ;

*********************************;
* HAZARD OF CENSORING MECHANISM *;
*********************************;
%LET g0_dC = 1/(1+exp(-1*(-7 + 0.001*W1 -0.002*W2 + 0.5*W3 - 3*W4 + 0.5*A + 4*L - 0.01*&t))) ;
%LET g_dCfitform = W1 W2 W3 W4 A L &t; * <- FUNCTIONAL FORM FITTED BY GLM *;

*********************************;
* HAZARD OF EVENT MECHANISM 	*;
*********************************;
%LET Q0_dN = 1/(1+exp(-1*(-5 + 0.01*W1 - 0.002*W2 + 2*W3 - 3*W4 - A + A*W3*W4 + 2*L + 0.01*&t))) ;

*********************************************************;
* COMPUTE TRUE PARAMETERS (INTERVENTION-SPECIFIC MEANS) *;
* Sample size reduced from 1,000,000 to 2,000 for a fast bundle run.                     *;
*********************************************************;
%MACRO TRUTH(setA);
data truth;
 call streaminit(715);
 length W1 W2 W3 W4 A L C N 3;
 do _i = 1 to 2000;
  W1=.; W2=.; W3=.; W4=.; A=.; N=.; C=.;
  ID = _i;
  k = 0;
  W1 = rand("Normal", 0, 1);
  W2 = rand("Normal", 0, 1);
  W3 = rand("Bernoulli", 0.5);
  W4 = rand("Bernoulli", 0.5);
  g0_A = &g0_A;
  A = &setA;
  L = rand("Bernoulli", &Q0_dL);
  g0_dC = &g0_dC;
  C = 0;
  Q0_dN = &Q0_dN;
  N = rand("Bernoulli", Q0_dN);
  if C=1 then N=0;
  output;
  if (N=0 and C=0) then do until (N=1 or C=1 or k=&K+1);
   k = k+1;
   Q0_dL = &Q0_dL;
   if (L=0) then L = rand("Bernoulli", Q0_dL);
   g0_dC = &g0_dC;
   C = 0;
   Q0_dN = &Q0_dN;
   N = rand("Bernoulli", Q0_dN);
   if C=1 then N=0;
   output;
  end;
 end;
 drop _: ;
run;
data psi0;
 set truth;
 by ID k;
 if last.ID;
 Y_&setA = (k le &K);
run;
proc means noprint;
 var Y_&setA;
 output out=truth_Y&setA;
run;
%MEND TRUTH;

title2 "COMPUTE TRUE INTERVENTION SPECIFIC MEANS: psi_0";
%TRUTH(setA=1);
data _null_;
 set truth_Y1;
 if _STAT_ = "MEAN" then do; call symputx("Y_1", Y_1); end;
run;

%TRUTH(setA=0);
data _null_;
 set truth_Y0;
 if _STAT_ = "MEAN" then do; call symputx("Y_0", Y_0); end;
run;

%LET diff = %sysevalf(&Y_1 - &Y_0);

ods listing;
title2 'SIMULATION SETTINGS'; title3;
data _null_;
 file print;
 put "Y_1  = &Y_1";
 put "Y_0  = &Y_0";
 put "diff = &diff";
run;

proc print data=psi0(obs=20);
 title2 'FIRST 20 SUBJECTS (setA=0 RUN): FINAL RECORD PER ID';
run;
