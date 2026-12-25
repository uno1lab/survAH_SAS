/*---------------------------------------------------------------------
  survah_common.sas: Internal macros for %ah1, %ah2, and %ahreg

  Shared input and output checks and diagnostic logging.
  Data set options, name literals, and variable-list operators
  are not supported.
---------------------------------------------------------------------*/

/* Write an ERROR to the SAS log and to the diagnostic data set. */
%macro _survah_fail(out=, code=INVALID_INPUT, message=Invalid input);
  %put ERROR: survAH [&code] %superq(message);
  data &out._diag;
    length Status $12 Code $40 Message $300;
    Status='ERROR'; Code=symget('code'); Message=symget('message');
  run;
%mend;

/* Write an ERROR or WARNING status from a diagnostic data set to the SAS log. */
%macro _survah_log_diag(diag=);
  %if %sysfunc(exist(&diag)) %then %do;
    data _null_;
      set &diag;
      length _survah_line $600;
      if upcase(strip(Status)) in ('ERROR', 'WARNING') then do;
        _survah_line=catx(' ', cats(upcase(strip(Status)), ':'), cats('survAH [', Code, ']'), Message);
        putlog _survah_line;
      end;
    run;
  %end;
%mend;

/* Check OUT and DATA, clear previous outputs, then check the
   variables. */
%macro _survah_prepare(macro=, data=, out=, vars=, suffixes=@ _diag, ok=_survah_ok);
  %local _lib _mem _id _rc _inlib _inmem _s _i _target _v _pos _sameLib _key;
  %let &ok=0;

  /* Require a two-level output name to avoid unintended writes
     to the USER library. */
  %if not %length(%superq(out)) %then %do;
    %put ERROR: survAH requires an explicit two-level output name.;
    %return;
  %end;
  %if %sysfunc(countc(%superq(out),.)) ne 1 %then %do;
    %put ERROR: survAH OUT must be LIBREF.MEMBER with exactly one dot.;
    %return;
  %end;
  %let _lib=%qscan(%superq(out),1,.);
  %let _mem=%qscan(%superq(out),2,.);
  %if not %length(%superq(_lib)) or not %length(%superq(_mem)) %then %do;
    %put ERROR: survAH OUT must have the form library.name (for example, work.ah2).;
    %return;
  %end;
  %if %length(%superq(_lib))>8 or %length(%superq(_mem))>24 %then %do;
    %put ERROR: survAH output library is limited to 8 and member prefix to 24 characters.;
    %return;
  %end;
  %if not %sysfunc(nvalid(%superq(_lib),V7)) or not %sysfunc(nvalid(%superq(_mem),V7)) %then %do;
    %put ERROR: survAH output requires V7 library and member names.;
    %return;
  %end;
  %if %sysfunc(libref(&_lib)) ne 0 %then %do;
    %put ERROR: survAH output library &_lib is not assigned.;
    %return;
  %end;

  /* Mark OUT as failed until its previous outputs are cleared.
     The print macros do not print results for a marked OUT. */
  %global _survah_failed _survah_owner;
  %if not %length(&_survah_failed) %then %let _survah_failed=|;
  %if not %length(&_survah_owner) %then %let _survah_owner=|;
  %let _key=%upcase(&_lib..&_mem);
  %if not %index(&_survah_failed,|&_key|) %then
    %let _survah_failed=&_survah_failed.&_key|;

  /* Validate the data set name in DATA before using it. */
  %if not %length(%superq(data)) %then %do;
    %put ERROR: survAH DATA is required.;
    %return;
  %end;
  %if not %sysfunc(prxmatch(%str(/^[A-Za-z_][A-Za-z0-9_]*(\.[A-Za-z_][A-Za-z0-9_]*)?$/),%superq(data))) %then %do;
    %put ERROR: survAH DATA must be a simple one-level or two-level V7 dataset name.;
    %return;
  %end;
  %let _id=%sysfunc(open(%superq(data),I));
  %if not &_id %then %do;

    /* If DATA cannot be opened, preserve all outputs because
       one may refer to the input data set under another name. */
    %put ERROR: survAH DATA is not readable. No outputs were touched. Disregard old results.;
    %return;
  %end;
  %if %upcase(%sysfunc(attrc(&_id,MTYPE)))=VIEW %then %do;
    %let _rc=%sysfunc(close(&_id));
    %put ERROR: survAH DATA views are not supported. Materialize a dataset first. No outputs were touched.;
    %return;
  %end;
  %let _inlib=%sysfunc(attrc(&_id,LIB));
  %let _inmem=%sysfunc(attrc(&_id,MEM));
  %let _sameLib=0;
  %if %upcase(&_lib)=%upcase(&_inlib) %then %let _sameLib=1;
  %else %if %qupcase(%qsysfunc(pathname(&_lib)))=%qupcase(%qsysfunc(pathname(&_inlib))) %then %let _sameLib=1;

  /* Check every output name against DATA before changing any output. */
  %do _i=1 %to %sysfunc(countw(%superq(suffixes),%str( )));
    %let _s=%qscan(%superq(suffixes),&_i,%str( ));
    %if %superq(_s)=@ %then %let _target=&_mem;
    %else %let _target=%unquote(&_mem.&_s);
    %if not %sysfunc(nvalid(%superq(_target),V7)) or %length(%superq(_target))>32 %then %do;
      %if &_id %then %let _rc=%sysfunc(close(&_id));
      %put ERROR: survAH output suffix produces an invalid member name.;
      %return;
    %end;
    %if &_id %then %do;
      %if &_sameLib and %upcase(&_target)=%upcase(&_inmem) %then %do;
        %let _rc=%sysfunc(close(&_id));
        %put ERROR: survAH input collides with output &_lib..&_target. Nothing was changed.;
        %return;
      %end;
    %end;
  %end;

  /* Clear previous results after the safety checks to prevent
     outdated estimates from remaining after a failed analysis. */
  %do _i=1 %to %sysfunc(countw(%superq(suffixes),%str( )));
    %let _s=%qscan(%superq(suffixes),&_i,%str( ));
    %if %superq(_s)=@ %then %let _target=&_mem;
    %else %let _target=%unquote(&_mem.&_s);
    data &_lib..&_target; stop; run;
    %if &syserr>4 %then %do;
      %let _rc=%sysfunc(close(&_id));
      %put ERROR: survAH could not initialize &_lib..&_target. Calculation stopped. Disregard old results.;
      %return;
    %end;
  %end;
  data &out._diag;
    length Status $12 Code $40 Message $300;
    Status='PENDING'; Code='NOT_RUN'; Message='Calculation has not completed.';
  run;
  %if &syserr>4 %then %do;
    %let _rc=%sysfunc(close(&_id));
    %put ERROR: survAH could not initialize diagnostics. Calculation stopped. Disregard old results.;
    %return;
  %end;

  /* Previous outputs have been cleared, so remove the mark. */
  %let _survah_failed=%sysfunc(tranwrd(&_survah_failed,|&_key|,|));

  /* Record which macro used OUT last. The print macros use this
     record to avoid mixing the results of different macros. */
  %do _i=1 %to 3;
    %let _s=%scan(AH1 AH2 AHREG,&_i);
    %let _survah_owner=%sysfunc(tranwrd(&_survah_owner,|&_key:&_s|,|));
  %end;
  %let _survah_owner=&_survah_owner.&_key:%upcase(&macro)|;
  %if %sysfunc(attrn(&_id,NLOBS))=0 %then %do;
    %let _rc=%sysfunc(close(&_id));
    %_survah_fail(out=&out, code=EMPTY_DATA, message=Input dataset has no observations);
    %return;
  %end;
  %if not %length(%superq(vars)) %then %do;
    %let _rc=%sysfunc(close(&_id));
    %_survah_fail(out=&out, code=NO_VARIABLES, message=Required variable names are missing);
    %return;
  %end;
  %do _i=1 %to %sysfunc(countw(%superq(vars),%str( )));
    %let _v=%qscan(%superq(vars),&_i,%str( ));
    %if not %sysfunc(nvalid(%superq(_v),V7)) %then %do;
      %let _rc=%sysfunc(close(&_id));
      %_survah_fail(out=&out, code=VARIABLE_NAME, message=Specify explicit V7 variable names only);
      %return;
    %end;
    %let _pos=%sysfunc(varnum(&_id,%superq(_v)));
    %if &_pos=0 %then %do;
      %let _rc=%sysfunc(close(&_id));
      %_survah_fail(out=&out, code=MISSING_VARIABLE, message=Variable &_v is not present in input);
      %return;
    %end;
    %if %sysfunc(vartype(&_id,&_pos)) ne N %then %do;
      %let _rc=%sysfunc(close(&_id));
      %_survah_fail(out=&out, code=NONNUMERIC_VARIABLE, message=Variable &_v must be numeric.);
      %return;
    %end;
  %end;
  %let _rc=%sysfunc(close(&_id));
  %let &ok=1;
%mend;
