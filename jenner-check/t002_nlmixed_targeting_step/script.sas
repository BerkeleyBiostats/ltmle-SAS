*****************************************************************************************;
* Adapted from LTMLE/TMLE_RCS_DISSERTATION_042113.sas (BerkeleyBiostats/ltmle-SAS),        *;
* macro %TMLE_RCS. This bundle exercises the "fit epsilon" targeting step (the lines       *;
* "FIT epsilon_(K)" through "UPDATE Qbar_(K)", roughly source lines 196-233): the           *;
* one-step targeted maximum likelihood update that is the statistical core of the TMLE     *;
* algorithm -- a PROC NLMIXED fit of a clever-covariate logistic submodel via a             *;
* user-specified GENERAL() log-likelihood.                                                 *;
*                                                                                           *;
* The full %TMLE_RCS macro reads its Qbar/H inputs from %include files produced upstream    *;
* by %LOGIT / %SUPERLEARNER (from the separate SuperLearner-SAS repo, not vendored here),   *;
* and iterates this step backwards over K+1 time-points. This bundle mocks a single         *;
* already-augmented "active set" (the &ID, H, Qbar, dead, and &L1 columns the real macro    *;
* would have produced for the t=K step) with 20 subjects and runs the exact targeting        *;
* formulas unmodified, so it is Jordan Brooks' own TMLE update logic exercising real         *;
* PROC NLMIXED code, not the surrounding data-management scaffold. "dead" flags subjects     *;
* whose event already occurred before this step -- the real macro forces Qbar to 1 for      *;
* those and excludes them from the fit. "N" is the event outcome fit at this step, &L1.     *;
*****************************************************************************************;
options nofmtErr;
title 'TMLE_RCS: FIT AND APPLY THE TARGETING STEP eps_K (mock active set, K=10)';

data tmle;
  input ID H Qbar dead N;
  datalines;
1 1.923 0.041 0 0
2 2.041 0.058 0 1
3 1.786 0.033 1 .
4 2.222 0.072 0 0
5 1.923 0.045 0 0
6 2.083 0.061 1 .
7 1.786 0.029 0 1
8 2.174 0.066 0 0
9 1.923 0.038 0 0
10 2.041 0.055 1 .
11 1.852 0.031 0 1
12 2.222 0.070 0 0
13 1.923 0.043 0 0
14 2.083 0.059 1 .
15 1.786 0.027 0 1
16 2.174 0.064 0 0
17 1.923 0.040 0 0
18 2.041 0.052 0 1
19 1.852 0.030 1 .
20 2.222 0.068 0 0
;
run;

*************************************************************************;
* DEFINE ACTIVE SET OF UNITS THAT HAD OBSERVED INTERVENTION OF INTEREST *;
* In the real macro this is ((&t=&K) and (&A=&setA) and (&C=0)) -- the  *;
* mock dataset above already represents exactly that active set.       *;
*************************************************************************;
%LET L1 = N;

************************************************************;
* COMPUTE ESTIMATE OF Qbar_(K) = E[Y=L(K+1)|setA, L2(t=K)] *;
* IF EVENT HAS OCCURRED PRIOR CURRENT DAY THEN Qbar_(K)=1  *;
* The real macro forces Qbar=1 when dead=1 -- reproduced here too.     *;
************************************************************;
data tmle;
 set tmle;
 if dead then Qbar = 1;
run;

*******************;
* FIT epsilon_(K) *;
*******************;
proc nlmixed data=tmle(where=(dead=0));
 parms eps=0;
 Qbar_star = 1/(1+exp(-1*(log(Qbar/(1-Qbar)) + eps)));
 logL = 2*H*(&L1*log(Qbar_star)+(1-&L1)*log(1-Qbar_star));
 model &L1 ~ general(logL);
 ods output ParameterEstimates=_eps;
run;
data _null_;
 set _eps;
 call symputx("eps_K", Estimate);
run;

*******************;
* UPDATE Qbar_(K) *;
*******************;
data tmle;
 set tmle;
 if (dead=1) then Qbar_Star=1;
 else do;
  linpart = log(Qbar/(1-Qbar)) + &eps_K;
  if linpart < -700 then Qbar_star = 0;
  else if linpart > 700 then Qbar_star = 1;
  else Qbar_star = 1/(1+exp(-1*(linpart)));
 end;
run;

ods listing;
title2 'FITTED eps_K';
data _null_;
 file print;
 put "eps_K = &eps_K";
run;

title2 'UPDATED Qbar_star PER SUBJECT';
proc print data=tmle;
 var ID H Qbar dead Qbar_star;
run;
