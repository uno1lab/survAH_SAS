/*---------------------------------------------------------------------
  %ahreg: Regression Analysis with Average Hazard

  SAS port of ahreg() in the R package survAH.

  Description:
    The %ahreg macro performs a regression analysis for the average
    hazard (AH).

  Details:
    The macro implements the average hazard regression of Uno et al.
    (2024).

    The data must have one record per subject with entry at time zero,
    right censoring, and baseline covariates; delayed entry and multiple
    records per subject are not supported.

    Endpoint convention: an event recorded exactly at tau is counted as
    an event in [0, tau], following the usual convention that events
    precede censorings at tied times; it contributes person-time tau
    with weight 1/G(tau), where G is the estimated censoring survival
    function, the same weight as an observation censored at tau, which
    is taken to have survived beyond tau and contributes person-time tau
    only. This is the convention used by %ah1 and %ah2. The sample
    estimating equation in Uno et al. (2024) is written with I(X < tau)
    under the continuous-time assumption, where ties at tau have
    probability zero; the population quantity, pr(T <= tau | Z), is the
    same under either convention.

    Censoring model: with cens_covs, the censoring time distribution is
    modeled by a Cox model fitted with PROC PHREG using Efron tie
    handling (ties=efron).

    Standard errors: the variance estimator accounts for the estimation
    of the censoring distribution.

    Input checks: the macro stops when tau exceeds the largest observed
    time (overall or within a censoring stratum), when the estimated
    censoring survival probability is zero for a subject whose weight is
    needed, when the covariates are collinear, or when no event is
    observed before tau under the log link. It warns when fewer than 10
    subjects are at risk at tau (overall or within a censoring stratum),
    when the largest inverse probability of censoring weight exceeds 20,
    and when the Newton-Raphson iterations do not converge.

  Usage:
    %ahreg(data=, time=, status=, covariates=, tau=, link=log,
           conf_int=0.95, cens_strata=, cens_covs=, maxiter=20,
           tol=1e-15, out=work.ahreg_out);

  Arguments:
    data        A data set that contains the time and status variables
                and the covariates. One record per subject.
    time        Name of the variable in data for the follow-up time.
    status      Name of the variable in data for the status indicator:
                1 = event, 0 = right censored.
    covariates  Names of the variables in data used as predictors.
                They must be numeric; create dummy variables and
                interactions beforehand. Records with missing values
                are not removed; the macro stops with an error.
    tau         A scalar value to specify a time point for calculating
                the average hazard.
    link        A link function to be used, either log (default) or
                identity.
    conf_int    A confidence coefficient for calculating confidence
                intervals. The default is conf_int=0.95.
    cens_strata A variable name for specifying group-specific censoring.
                Only one of cens_strata or cens_covs can be specified.
                The default is blank.
    cens_covs   A set of variable names used for modeling censoring time
                distribution. Only one of cens_strata or cens_covs can
                be specified. The default is blank.
    maxiter     The maximum number of Newton-Raphson iterations. The
                default is 20.
    tol         The convergence criterion for the Newton-Raphson
                iterations; the iterations stop when the squared norm of
                the update is at most tol. The default is 1e-15.
    out         Prefix of the output data set names, in the form
                library.name. The default is work.ahreg_out.

  Value:
    out          result: a table containing the coefficient estimates,
                 standard errors, confidence intervals, z-values, and
                 two-sided p-values for each predictor
                 (term, est, se, lower, upper, z, pvalue)
    out_cov      beta.var: variance-covariance matrix of the
                 coefficient estimates
    out_ipcw     ipcw: the inverse probability of censoring weights
    out_diag     ipcw_max (the largest weight), n_risk_tau (the number
                 of subjects at risk at tau), convergence (0 if
                 converged and 9 otherwise) and iterations
    out_history  the iteration history
    out_ui       Ui in variance_information
                 (obs_id, term, contribution)
    out_cens     censoring Cox model estimates from PROC PHREG
                 (term, estimate, stderr); empty without cens_covs

  References:
    1. Uno H, Tian L, Horiguchi M, Hattori S, Kehl KL. Regression models
       for average hazard. Biometrics. 2024;80(2):ujae037.
       doi:10.1093/biomtc/ujae037

  Examples:
    %survah_sample_data(name=pbc, out=work.pbc, t_unit=year);

    * Independent censoring;
    %ahreg(data=work.pbc, time=time, status=status,
           covariates=arm edema bili, tau=7, out=work.a1);
    %print_ahreg(out=work.a1);

    * Group specific censoring;
    %ahreg(data=work.pbc, time=time, status=status,
           covariates=arm edema bili, tau=7, cens_strata=arm,
           out=work.a2);
    %print_ahreg(out=work.a2);

    * Covariate dependent censoring via Cox;
    %ahreg(data=work.pbc, time=time, status=status,
           covariates=arm edema bili, tau=7, cens_covs=arm edema,
           out=work.a3);
    %print_ahreg(out=work.a3);

    * Covariate dependent censoring via Cox (identity link);
    %ahreg(data=work.pbc, time=time, status=status,
           covariates=arm edema bili, tau=7, cens_covs=arm edema,
           link=identity, out=work.a4);
    %print_ahreg(out=work.a4);
---------------------------------------------------------------------*/

/* Main macro */
%macro ahreg(data=, time=, status=, covariates=, tau=, link=log, conf_int=0.95,
             cens_strata=, cens_covs=, maxiter=20, tol=1e-15, out=work.ahreg_out);
  %local _survah_ok _args_ok _link_uc _tau _ci _mi _tol _uid _tmpin _tmppe
         _tmpcs _zlist _q _j _pre_ok _iml_diagnosed _risk_warn _risk_msg _cs_ok
         _calc_ok _phreg_err;
  %if not %sysmacexist(_survah_prepare) or not %sysmacexist(_survahreg_util) %then %do;
    %put ERROR: Load the survAH loader or shared validation and ahreg_modules.sas first.;
    %return;
  %end;
  %_survah_prepare(macro=ahreg, data=&data, out=&out,
    vars=&time &status &covariates &cens_strata &cens_covs,
    suffixes=@ _diag _ipcw _cov _cens _history _ui, ok=_survah_ok)
  %if &_survah_ok=0 %then %return;
  %let _link_uc=%upcase(%superq(link));
  %if %length(%superq(time))=0 or %length(%superq(status))=0 %then %do;
    %_survah_fail(out=&out, code=REQUIRED_VARIABLE, message=Specify time and status.)
    %return;
  %end;
  %if %length(%superq(cens_strata)) and %length(%superq(cens_covs)) %then %do;
    %_survah_fail(out=&out, code=CENSOR_OPTIONS, message=Specify only one of cens_strata and cens_covs.)
    %return;
  %end;
  %if %sysfunc(countw(%superq(time))) ne 1 or %sysfunc(countw(%superq(status))) ne 1 %then %do;
    %_survah_fail(out=&out, code=VARIABLE_COUNT, message=Time and status and censoring stratum must each be one variable.)
    %return;
  %end;
  %if %length(%superq(cens_strata)) %then %do;
    %if %sysfunc(countw(%superq(cens_strata))) ne 1 %then %do;
      %_survah_fail(out=&out, code=VARIABLE_COUNT, message=Censoring stratum must be one variable.)
      %return;
    %end;
  %end;
  %if %superq(_link_uc) ne LOG and %superq(_link_uc) ne IDENTITY %then %do;
    %_survah_fail(out=&out, code=INVALID_LINK, message=Link must be log or identity.)
    %return;
  %end;

  /* Parse scalars before inserting any of them into IML source. */
  %let _args_ok=0;
  data _null_;
    t=input(symget('tau'),?? best32.); c=input(symget('conf_int'),?? best32.);
    m=input(symget('maxiter'),?? best32.); e=input(symget('tol'),?? best32.);
    ok=(nmiss(t,c,m,e)=0 and t>0 and c>0 and c<1 and m>=1 and m=int(m) and e>=0);
    call symputx('_args_ok',ok,'L');
    if ok then do;
      call symputx('_tau',strip(put(t,best32.)),'L');
      call symputx('_ci',strip(put(c,best32.)),'L');
      call symputx('_mi',strip(put(m,best32.)),'L');
      call symputx('_tol',strip(put(e,best32.)),'L');
    end;
  run;
  %if &_args_ok=0 %then %do;
    %_survah_fail(out=&out, code=INVALID_ARGUMENT, message=Require tau positive conf_int between zero and one maxiter positive integer and tol nonnegative.)
    %return;
  %end;

  /* Use unique names for temporary datasets so that no existing
     dataset of the user is overwritten or deleted. */
  %let _uid=%substr(%sysfunc(compress(%sysfunc(uuidgen()),-)),1,16);
  %let _tmpin=work._agr&_uid.i; %let _tmppe=work._agr&_uid.p; %let _tmpcs=work._agr&_uid.c;
  %do %while(%sysfunc(exist(&_tmpin)) or %sysfunc(exist(&_tmppe)) or %sysfunc(exist(&_tmpcs))
    or %sysfunc(exist(&_tmpin,VIEW)) or %sysfunc(exist(&_tmppe,VIEW)) or %sysfunc(exist(&_tmpcs,VIEW)));
    %let _uid=%substr(%sysfunc(compress(%sysfunc(uuidgen()),-)),1,16);
    %let _tmpin=work._agr&_uid.i; %let _tmppe=work._agr&_uid.p; %let _tmpcs=work._agr&_uid.c;
  %end;
  %let _q=0; %let _zlist=;
  %if %length(%superq(cens_covs)) %then %let _q=%sysfunc(countw(%superq(cens_covs)));
  %do _j=1 %to &_q; %let _zlist=&_zlist _survah_z&_j; %end;
  %let _pre_ok=0; %let _iml_diagnosed=0; %let _risk_warn=0; %let _risk_msg=;
  proc iml;
    %_survahreg_util(out=&out)
    %_survahreg_preflight(data=&data, time=&time, status=&status, covariates=&covariates,
      cens_strata=&cens_strata, cens_covs=&cens_covs, tmpin=&_tmpin, zlist=&_zlist)
  quit;
  %if &_pre_ok=0 %then %do;
    %if &_iml_diagnosed=0 %then
      %_survah_fail(out=&out, code=IML_PREFLIGHT_FAILED, message=IML preflight failed. Check the SAS log.);
    %else %_survah_log_diag(diag=&out._diag);
    %goto cleanup;
  %end;

  %if &_q>0 %then %do;
    ods exclude all;
    ods output ParameterEstimates=&_tmppe ConvergenceStatus=&_tmpcs;
    proc phreg data=&_tmpin;
      model _survah_time*_survah_cens(0)=&_zlist / ties=efron fconv=1e-9;
    run;
    %let _phreg_err=&syserr;
    ods output close;
    ods exclude none;
    %if not %sysfunc(exist(&_tmppe)) or not %sysfunc(exist(&_tmpcs)) or &_phreg_err>4 %then %do;
      %_survah_fail(out=&out, code=COX_FIT_FAILED, message=PHREG did not create a usable fitted censoring model. Check the SAS log.)
      %goto cleanup;
    %end;
    %let _cs_ok=0;
    data _null_; set &_tmpcs;
      if Status=0 then call symputx('_cs_ok',1,'L');
      else call symputx('_cs_ok',0,'L');
    run;
    %if &_cs_ok=0 %then %do;
      %_survah_fail(out=&out, code=COX_NOT_CONVERGED, message=The censoring Cox model did not converge.)
      %goto cleanup;
    %end;
  %end;

  %let _calc_ok=0; %let _iml_diagnosed=0;
  proc iml;
    %_survahreg_util(out=&out)
    %_survahreg_km
    %_survahreg_cox
    %_survahreg_fit
    %_survahreg_variance
    %_survahreg_calculate(data=&data, time=&time, status=&status, covariates=&covariates,
      cens_strata=&cens_strata, cens_covs=&cens_covs, tmppe=&_tmppe, zlist=&_zlist, out=&out)
  quit;
  %if &_calc_ok=0 and &_iml_diagnosed=0 %then %do;
    %_survah_prepare(macro=ahreg, data=&data, out=&out, vars=&time &status &covariates &cens_strata &cens_covs,
      suffixes=@ _diag _ipcw _cov _cens _history _ui, ok=_survah_ok)
    %if &_survah_ok %then
      %_survah_fail(out=&out, code=IML_CALC_FAILED, message=IML calculation or output writing failed. Results were cleared. Check the SAS log.);
  %end;
  %if &_iml_diagnosed=1 %then %_survah_log_diag(diag=&out._diag);

%cleanup:
  proc datasets library=work nolist;
    %if %sysfunc(exist(&_tmpin)) %then %do; delete %scan(&_tmpin,2,.); %end;
    %if %sysfunc(exist(&_tmppe)) %then %do; delete %scan(&_tmppe,2,.); %end;
    %if %sysfunc(exist(&_tmpcs)) %then %do; delete %scan(&_tmpcs,2,.); %end;
  quit;
%mend;
