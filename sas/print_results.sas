/*---------------------------------------------------------------------
  print_results.sas: Print results from %ah2 and %ahreg

  Values are rounded for display only. The output data sets
  remain unchanged.

  Usage:
    %print_ah2(out=work.ah2, digits=3);
    %print_ahreg(out=work.ahreg_out, digits=5);

  Arguments:
    out     Same out= value used in %ah2 or %ahreg.
    digits  Number of decimal places to display. The default is
            3 for %print_ah2 and 5 for %print_ahreg.
---------------------------------------------------------------------*/

/* Allow printing only when the latest analysis for OUT was run by the
   matching macro and did not stop early, and the status in the _diag
   data set is OK or WARNING. */
%macro _survah_check_print(macro=, out=, ok=);
  %local _id _rc _status _key _i _m;
  %let &ok=0;
  %let _key=%upcase(&out);
  %if not %index(&_key,.) %then %let _key=WORK.&_key;
  %if %symexist(_survah_failed) %then %do;
    %if %index(&_survah_failed,|&_key|) %then %do;
      %put ERROR: The latest analysis for &out failed. Old results are not printed.;
      %return;
    %end;
  %end;
  %if %symexist(_survah_owner) %then %do _i=1 %to 3;
    %let _m=%scan(AH1 AH2 AHREG,&_i);
    %if &_m ne %upcase(&macro) and %index(&_survah_owner,|&_key:&_m|) %then %do;
      %put ERROR: The latest analysis for &out was run by %lowcase(&_m), not &macro.. Use distinct out= names.;
      %return;
    %end;
  %end;
  %if %sysfunc(exist(&out._diag)) %then %do;
    %let _id=%sysfunc(open(&out._diag,I));
    %if &_id %then %do;
      %if %sysfunc(fetch(&_id))=0 %then
        %let _status=%sysfunc(getvarc(&_id,%sysfunc(varnum(&_id,Status))));
      %let _rc=%sysfunc(close(&_id));
    %end;
  %end;
  %if &_status=OK or &_status=WARNING %then %let &ok=1;
  %else %put ERROR: No valid results to print for &out.. Check the SAS log.;
%mend;

/* Print the coefficient table from %ahreg. */
%macro print_ahreg(out=work.ahreg_out, digits=5);
  %local _print_ok;
  %_survah_check_print(macro=ahreg, out=&out, ok=_print_ok)
  %if &_print_ok=0 %then %return;
  %if %sysfunc(exist(&out)) %then %do;
    proc print data=&out noobs;
      var term est se lower upper z pvalue link convergence;
      format est se lower upper z pvalue 16.&digits;
    run;
  %end;
%mend;

/* Print all available output data sets from %ah2. */
%macro print_ah2(out=work.ah2, digits=3);
  %local _s _i _print_ok;
  %_survah_check_print(macro=ah2, out=&out, ok=_print_ok)
  %if &_print_ok=0 %then %return;
  %do _i=1 %to 12;
    %let _s=%scan(note nobs ah rah dah nn sah srah sdah crah cdah diag,&_i);
    %if %sysfunc(exist(&out._&_s)) %then %do;
      proc print data=&out._&_s noobs;
        format _numeric_ 16.&digits;
      run;
    %end;
  %end;
%mend;
