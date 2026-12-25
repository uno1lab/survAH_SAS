/*---------------------------------------------------------------------
  %ah1: Average Hazard (one sample)

  SAS port of ah1() in the R package survAH.
  Load the macros with sas/survah.sas before calling %ah1.

  Description:
    Calculates the average hazard with survival weight and the
    corresponding asymptotic confidence interval for a single sample.

  Details:
    It also provides the log-transformed t-year event rate and
    restricted mean survival time (RMST) along with their variances as
    intermediate products.

  Usage:
    %ah1(data=, time=, status=, tau=, conf_int=0.95, out=work.ah1_out);

  Arguments:
    data      Input data set. It contains a numeric variable of follow-up
              times for right-censored data and a numeric variable
              indicating the event status; 1 = event occurred,
              0 = right censored.
    time      Name of the variable in data for the follow-up times.
    status    Name of the variable in data for the event status.
    tau       A scalar specifying the end time point (tau) for
              calculating the average hazard. tau must be specified.
    conf_int  A numeric value specifying the confidence level for
              confidence intervals. The default is 0.95.
    out       Name of the output data set, in the form library.name.
              The default is work.ah1_out.

  Value:
    OUT       A data set with the following components:
    need_stop   Logical indicator. 1 (TRUE) when nonparametric inference
                is not supported at the specified tau, which happens
                when the Kaplan-Meier estimate of the survival
                probability at tau is zero or when no subject remains
                at risk at tau (the largest observed time is smaller
                than tau). In that case, the returned estimates and
                standard errors should not be reported; specify a
                smaller tau.
    stop_reason Character string giving the reason when need_stop = 1
                ("no subject at risk at tau" or "Kaplan-Meier estimate
                of S(tau) is zero"); blank otherwise.
    max_time    The largest observed time in the data.
    tau         The truncation time point used in the analysis.
    result1     Estimated average hazard. One row for each of
                F(tau), RMST(tau) and AH(tau) (variable varname),
                with these columns:
                  est, low, upp         estimate and confidence interval
                  log_est, se_log_est   log of the estimate and its SE
                  log_low, log_upp      confidence interval on the log scale

  References:
    1. Uno H, Horiguchi M. Ratio and difference of average hazard with
       survival weight: new measures to quantify survival benefit of
       new therapy. Statistics in Medicine. 2023;42(7):936-952.
       doi:10.1002/sim.9651

  Example:
    %survah_sample_data(name=cm214_pfs, out=work.cm214);
    %ah1(data=work.cm214, time=time, status=status, tau=21,
         conf_int=0.95, out=work.ah1_out);
    proc print data=work.ah1_out; run;
---------------------------------------------------------------------*/

/* Main macro */
%macro ah1(data=, time=, status=, tau=, conf_int=0.95, out=work.ah1_out);
  %local _survah_ok _survah_diag_done;
  %if not %sysmacexist(_survah_prepare) or not %sysmacexist(_survah_iml_core) %then %do;
    %put ERROR: Load survah.sas or survah_common.sas and ah_core.sas first.;
    %return;
  %end;
  %_survah_prepare(macro=ah1, data=&data, out=&out, vars=&time &status,
                suffixes=@ _diag, ok=_survah_ok);
  %if &_survah_ok=0 %then %return;
  %if %length(%superq(time))=0 or %length(%superq(status))=0 %then %do;
    %_survah_fail(out=&out, code=REQUIRED_VARIABLE, message=Specify time and status.);
    %return;
  %end;
  %if %sysfunc(countw(%superq(time))) ne 1 or %sysfunc(countw(%superq(status))) ne 1 %then %do;
    %_survah_fail(out=&out, code=VARIABLE_COUNT, message=Time and status must each be one variable.);
    %return;
  %end;
  %let _survah_diag_done=0;
  proc iml;
    %_survah_iml_core(diag=&out._diag);

    /* RETURN exits this module without closing the IML parser. */
    start _survah_main;
    use &data; read all var {&time &status} into M; close &data;
    tau=num(symget('tau')); conf_int=num(symget('conf_int'));
    if any(missing(M)) | any(M[,1]<=0) |
       any((M[,2]^=0)#(M[,2]^=1)) then do;
      run _survah_diag('ERROR','INVALID_DATA',
          'Time must be positive; status must be 0/1; missing values are not allowed.');
      return;
    end;
    if missing(tau) | tau<=0 | missing(conf_int) |
       conf_int<=0 | conf_int>=1 then do;
      run _survah_diag('ERROR','INVALID_PARAMETER',
          'Require numeric tau>0 and 0<conf_int<1.'); return;
    end;
    run _survah_ah1(M[,1],M[,2],tau,A);
    n=A[1]; v_F=A[4]; v_R=A[5]; v_Q=A[6]; v_U=A[7];
    need_stop=A[8]; max_time=A[9];
    stop_reason=blankstr(128); stop_reason=_survah_stoptext(A);
    z=quantile('NORMAL',1-(1-conf_int)/2);
    result=_survah_logrow(A[2],v_F,n,z)//
           _survah_logrow(A[3],v_R,n,z)//
           _survah_logrow(A[2]/A[3],v_Q,n,z);
    varname=blankstr(16); names={'F(tau)','RMST(tau)','AH(tau)'};
    log_est=.; se_log_est=.; log_low=.; log_upp=.; est=.; low=.; upp=.;
    log_defined=.;
    create &out var {varname log_est se_log_est log_low log_upp est low upp
      n tau v_F v_R v_Q v_U need_stop conf_int max_time stop_reason log_defined};
    do i=1 to 3;
      varname=names[i]; log_est=result[i,1]; se_log_est=result[i,2];
      log_low=result[i,3]; log_upp=result[i,4]; est=result[i,5];
      low=result[i,6]; upp=result[i,7]; log_defined=(est>0); append;
    end;
    close &out;
    if need_stop then
      run _survah_diag('WARNING','NONPARAMETRIC_STOP',strip(stop_reason)+
                   '. Do not report these estimates or SEs; use a smaller tau.');
    else if A[2]=0 then
      run _survah_diag('WARNING','ZERO_EVENTS',
        'No event by tau: F and AH are zero; nonfinite R log estimates are SAS missing.');
    else run _survah_diag('OK','OK','Analysis completed.');
    finish;
    run _survah_main;
  quit;
  %if &_survah_diag_done=0 %then %do;
    %_survah_prepare(macro=ah1, data=&data, out=&out, vars=&time &status,
      suffixes=@ _diag, ok=_survah_ok);
    %if &_survah_ok %then
      %_survah_fail(out=&out, code=IML_CALC_FAILED, message=IML calculation or output writing failed. Results were cleared. Check the SAS log.);
  %end;
  %else %_survah_log_diag(diag=&out._diag);
%mend ah1;
