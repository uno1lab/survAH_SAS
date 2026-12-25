/*---------------------------------------------------------------------
  %ah2: Two-Sample Comparison of Average Hazard

  SAS port of ah2() in the R package survAH.
  Load the macros with sas/survah.sas before calling %ah2.

  Description:
    Performs two-sample comparisons using the average hazard (AH) as a
    summary measure of the survival time distribution. Two kinds of
    between-group contrast metrics, the ratio of AH (RAH) and the
    difference in AH (DAH), are calculated.

  Details:
    The macro provides the AH for each of the two groups, the absolute
    difference and the absolute ratio of AH (DAH and RAH) between the
    two groups, and the corresponding confidence intervals. It also
    calculates p-values for the two-sided tests based on the RAH and DAH.

  Usage:
    %ah2(data=, time=, status=, arm=, tau=, conf_int=0.95, eta=0,
         strata=, out=work.ah2);

  Arguments:
    data      Input data set. It contains a numeric variable of follow-up
              times for right-censored data, a numeric variable
              indicating the event status (1 = event occurred,
              0 = right censored), and a binary variable indicating
              group assignment; elements should be either 0 or 1.
              Typically, 0 = control group and 1 = treatment group.
              Optionally, it also contains a numeric variable
              specifying a stratification factor for stratified
              analysis.
    time      Name of the variable in data for the follow-up times.
    status    Name of the variable in data for the event status.
    arm       Name of the variable in data for the group assignment.
    tau       A scalar specifying the end time point (tau) for
              calculating the average hazard. If tau is left blank, the
              default is the maximum time point at which the risk set
              size in both groups is at least 10.
    conf_int  A numeric value specifying the confidence level for
              confidence intervals. The default is 0.95.
    eta       A scalar specifying the start time point (eta) for
              calculating the average hazard over the time window
              [eta, tau]. The default is 0.
    strata    Optional name of the variable in data for the
              stratification factor. If strata is left blank (default),
              an unstratified analysis is performed.
    out       Prefix of the output data set names, in the form
              library.name. The default is work.ah2.

  Value:
    Data sets named OUT followed by the suffix below:
    _note     note: A note indicating the time window used in the
              analysis, specified as [eta, tau].
    _nobs     n.obs: A summary of the number of observations, including
              the total number, number of events by tau, number of
              censored observations by tau, and the size of the risk
              set at tau.
    _ah       ah: Estimated average hazard in each arm.
    _rah      rah: Ratio of average hazards (RAH), calculated as
              treatment over control.
    _dah      dah: Difference of average hazards (DAH), calculated as
              treatment minus control.
    _crah     conventional_rah: Ratio of average hazards based on the
              conventional stratified analysis method.
    _cdah     conventional_dah: Difference of average hazards based on
              the conventional stratified analysis method.
    _sah      stratified_ah: Estimated average hazard by arm based on
              the proposed stratified analysis method.
    _srah     stratified_rah: Ratio of average hazards based on the
              proposed stratified analysis method.
    _sdah     stratified_dah: Difference of average hazards based on the
              proposed stratified analysis method.
    _nn       nn: Number of subjects in each stratum, in total and by
              arm.
    _diag     Status, code, and message of the analysis.
    In the tables other than _note, _nobs, _nn, and _diag, the columns
    are:
      est            estimate
      lower, upper   confidence interval (lower_orig, upper_orig in _sah)
      pvalue         p-value of the two-sided test (RAH and DAH tables)

  References:
    1. Uno H, Horiguchi M. Ratio and difference of average hazard with
       survival weight: new measures to quantify survival benefit of
       new therapy. Statistics in Medicine. 2023;42(7):936-952.
       doi:10.1002/sim.9651

    2. Horiguchi M, Tian L, Kehl KL, Uno H. Assessing delayed treatment
       benefits of immunotherapy using long-term average hazard: a novel
       test/estimation approach. Lifetime Data Analysis.
       2025;31(4):784-809. doi:10.1007/s10985-025-09671-0

    3. Qian Z, Tian L, Horiguchi M, Uno H. A novel stratified analysis
       method for testing and estimating overall treatment effects on
       time-to-event outcomes using average hazard with survival weight.
       Statistics in Medicine. 2025;44(7):e70056. doi:10.1002/sim.70056

  Examples:
    %survah_sample_data(name=cm214_pfs, out=work.cm214);

    * Unadjusted analysis example: AH over [eta, tau] = [0, 21];
    %ah2(data=work.cm214, time=time, status=status, arm=arm, tau=21,
         conf_int=0.95, eta=0, out=work.ah2_a);
    %print_ah2(out=work.ah2_a, digits=3);

    * Unadjusted analysis example: AH over [eta, tau] = [7, 21];
    %ah2(data=work.cm214, time=time, status=status, arm=arm, tau=21,
         conf_int=0.95, eta=7, out=work.ah2_b);
    %print_ah2(out=work.ah2_b, digits=3);

    * Stratified analysis example;
    %survah_sample_data(name=myeloid, out=work.myeloid);
    %ah2(data=work.myeloid, time=time_yr, status=death, arm=arm_b,
         tau=3, strata=strata, out=work.ah2_s);
    %print_ah2(out=work.ah2_s, digits=3);
---------------------------------------------------------------------*/

/* Internal macro: write one contrast data set. */
%macro _survah_write_contrast(ds=, row=, text=);
  label=blankstr(96); label="&text";
  est=&row[1]; lower=&row[2]; upper=&row[3]; pvalue=&row[4];
  se=&row[5]; variance=&row[6];
  estimate_defined=&row[7]; test_defined=&row[8];
  create &ds var {label est lower upper pvalue conf_int tau
                 se variance estimate_defined test_defined};
  append; close &ds;
%mend _survah_write_contrast;

/* Internal macro: write the output data sets. */
%macro _survah_ah2_outputs;
  arm=blankstr(4); total_n=.; event_by_tau=.; censor_by_tau=.; at_risk_at_tau=.;
  create &out._nobs var {arm total_n event_by_tau censor_by_tau at_risk_at_tau};
  do b=1 to 2;
    if b=1 then arm='arm0'; else arm='arm1';
    total_n=N[b,1]; event_by_tau=N[b,2]; censor_by_tau=N[b,3];
    at_risk_at_tau=N[b,4]; append;
  end;
  close &out._nobs;
  label=blankstr(96); est=.; lower=.; upper=.; se_log_est=.; tau=tau_org;
  create &out._ah var {label est lower upper conf_int tau se_log_est};
  do b=1 to 2;
    if b=1 then label='AH (arm0)'; else label='AH (arm1)';
    est=AH[b,1]; lower=AH[b,2]; upper=AH[b,3]; se_log_est=AH[b,4]; append;
  end;
  close &out._ah;
  row=C[1,]; %_survah_write_contrast(ds=&out._rah, row=row, text=Ratio of AH (arm1/arm0));
  row=C[2,]; %_survah_write_contrast(ds=&out._dah, row=row, text=Difference of AH (arm1-arm0));
  create &out._note var {note tau eta default_tau conf_int
                               normal_approx_warning default_tau_defined};
  append; close &out._note;
  %if %length(%superq(strata)) %then %do;
    stratum=.; total=.; arm0=.; arm1=.; is_total=.;
    create &out._nn var {stratum total arm0 arm1 is_total};
    do s=1 to nrow(NN);
      stratum=NN[s,1]; total=NN[s,2]; arm0=NN[s,3]; arm1=NN[s,4];
      is_total=NN[s,5]; append;
    end;
    close &out._nn;
    lower_orig=.; upper_orig=.; lower_log=.; upper_log=.; se_orig=.;
    create &out._sah var {label est lower_orig upper_orig lower_log upper_log
                               conf_int tau se_orig se_log_est};
    do b=1 to 2;
      if b=1 then label='AH (arm0)'; else label='AH (arm1)';
      est=SAH[b,1]; lower_orig=SAH[b,2]; upper_orig=SAH[b,3];
      lower_log=SAH[b,4]; upper_log=SAH[b,5]; se_orig=SAH[b,6];
      se_log_est=SAH[b,7]; append;
    end;
    close &out._sah;
    row=SC[1,]; %_survah_write_contrast(ds=&out._srah, row=row,
                      text=Ratio of AH (arm1/arm0): proposed stratified);
    row=SC[2,]; %_survah_write_contrast(ds=&out._sdah, row=row,
                      text=Difference of AH (arm1-arm0): proposed stratified);
    row=CC[1,]; %_survah_write_contrast(ds=&out._crah, row=row,
                      text=Ratio of AH (arm1/arm0): conventional stratified);
    row=CC[2,]; %_survah_write_contrast(ds=&out._cdah, row=row,
                      text=Difference of AH (arm1-arm0): conventional stratified);
  %end;
%mend _survah_ah2_outputs;

/* Main macro */
%macro ah2(data=, time=, status=, arm=, tau=, conf_int=0.95, eta=0,
           strata=, out=work.ah2);
  %local _survah_ok _survah_diag_done;
  %if not %sysmacexist(_survah_prepare) or not %sysmacexist(_survah_iml_strata) %then %do;
    %put ERROR: Load survah.sas or survah_common.sas and ah_core.sas first.;
    %return;
  %end;
  %_survah_prepare(macro=ah2, data=&data, out=&out, vars=&time &status &arm &strata,
    suffixes=_nobs _ah _rah _dah _note _nn _sah _srah _sdah _crah _cdah _diag,
    ok=_survah_ok);
  %if &_survah_ok=0 %then %return;
  %if %length(%superq(time))=0 or %length(%superq(status))=0 or %length(%superq(arm))=0 %then %do;
    %_survah_fail(out=&out, code=REQUIRED_VARIABLE, message=Specify time and status and arm.);
    %return;
  %end;
  %if %sysfunc(countw(%superq(time))) ne 1 or %sysfunc(countw(%superq(status))) ne 1 or %sysfunc(countw(%superq(arm))) ne 1 %then %do;
    %_survah_fail(out=&out, code=VARIABLE_COUNT, message=Time and status and arm must each be one variable.);
    %return;
  %end;
  %if %length(%superq(strata)) %then %do;
    %if %sysfunc(countw(%superq(strata))) ne 1 %then %do;
      %_survah_fail(out=&out, code=VARIABLE_COUNT, message=Strata must be one variable.);
      %return;
    %end;
  %end;
  %let _survah_diag_done=0;
  proc iml;
    %_survah_iml_core(diag=&out._diag);
    %_survah_iml_strata;

    /* RETURN exits this module without closing the IML parser. */
    start _survah_main;
    use &data; read all var {&time &status &arm &strata} into M; close &data;
    if any(missing(M)) | any(M[,1]<=0) |
       any((M[,2]^=0)#(M[,2]^=1)) | any((M[,3]^=0)#(M[,3]^=1)) then do;
      run _survah_diag('ERROR','INVALID_DATA',
        'Time must be positive, status and arm must be 0/1, and all inputs must be nonmissing.');
      return;
    end;
    if sum(M[,3]=0)=0 | sum(M[,3]=1)=0 then do;
      run _survah_diag('ERROR','EMPTY_ARM','Both arms must be present.'); return;
    end;
    eta=num(symget('eta')); conf_int=num(symget('conf_int'));
    if missing(eta) | eta<0 | missing(conf_int) | conf_int<=0 | conf_int>=1 then do;
      run _survah_diag('ERROR','INVALID_PARAMETER','Require numeric eta>=0 and 0<conf_int<1.');
      return;
    end;

    /* Default tau is determined on the original data, before restricting to time > eta. */
    ut=t(unique(0//M[,1])); maxima=j(1,2,.);
    do b=0 to 1;
      do j=1 to nrow(ut);
        if sum((M[,3]=b)#(M[,1]>=ut[j]))>=10 then maxima[b+1]=ut[j];
      end;
    end;
    default_tau=.; default_tau_defined=(^any(missing(maxima)));
    if default_tau_defined then default_tau=min(maxima);
    if strip(symget('tau'))='' then do;
      if ^default_tau_defined then do;
        run _survah_diag('ERROR','DEFAULT_TAU_UNDEFINED',
          'Fewer than 10 subjects in an arm: specify a positive tau explicitly.'); return;
      end;
      tau_org=default_tau;
    end;
    else tau_org=num(symget('tau'));
    if missing(tau_org) | tau_org<=eta then do;
      run _survah_diag('ERROR','INVALID_PARAMETER','Require numeric tau>eta>=0.'); return;
    end;
    normal_approx_warning=(^default_tau_defined);
    if default_tau_defined then normal_approx_warning=(tau_org>default_tau);
    note=blankstr(256);
    note='The time window: [eta, tau] = ['+strip(char(eta))+', '+
         strip(char(tau_org))+'] was specified.';
    if normal_approx_warning then note=strip(note)+
      ' Warning: The normal approximation may be questionable with the specified tau.'+
      ' A smaller value of tau would be recommended for this data.';
    idx=loc(M[,1]>eta);
    if ncol(idx)=0 then do;
      run _survah_diag('ERROR','EMPTY_LANDMARK','No observations remain after eta.'); return;
    end;
    M=M[idx,]; x=M[,1]-eta; d=M[,2]; arms=M[,3]; itau=tau_org-eta;
    if sum(arms=0)=0 | sum(arms=1)=0 then do;
      run _survah_diag('ERROR','EMPTY_ARM','Both arms must remain after the eta restriction.'); return;
    end;
    z=quantile('NORMAL',1-(1-conf_int)/2);

    /* R ah2_strata evaluates the strata before the pooled comparison. */
    %if %length(%superq(strata)) %then %do;
      run _survah_stratified(x,d,arms,M[,4],itau,z,NN,SAH,SC,CC,strata_ok);
      if strata_ok=0 then return;
    %end;
    run _survah_pair(x,d,arms,itau,z,A,N,AH,C);
    run _survah_checkpair(A,'Pooled data:',pair_ok);
    if pair_ok=0 then return;
    undefined=any(C[,7:8]=0);
    %if %length(%superq(strata)) %then %do;
      undefined=undefined | any(SC[,7:8]=0) | any(CC[,7:8]=0);
    %end;
    %_survah_ah2_outputs;
    if undefined then
      run _survah_diag('WARNING','UNDEFINED_INFERENCE',
        'One or more nonfinite R estimates or tests are SAS missing; inspect the defined flags.');
    else if normal_approx_warning then
      run _survah_diag('WARNING','NORMAL_APPROXIMATION',strip(note));
    else run _survah_diag('OK','OK','Analysis completed.');
    finish;
    run _survah_main;
  quit;
  %if &_survah_diag_done=0 %then %do;
    %_survah_prepare(macro=ah2, data=&data, out=&out, vars=&time &status &arm &strata,
      suffixes=_nobs _ah _rah _dah _note _nn _sah _srah _sdah _crah _cdah _diag, ok=_survah_ok);
    %if &_survah_ok %then
      %_survah_fail(out=&out, code=IML_CALC_FAILED, message=IML calculation or output writing failed. Results were cleared. Check the SAS log.);
  %end;
  %else %_survah_log_diag(diag=&out._diag);
%mend ah2;
