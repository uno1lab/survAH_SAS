/*---------------------------------------------------------------------
  %survah_sample_data: Generate sample data from the pbc data

  SAS port of ahreg.sample.data() in the R package survAH.

  Description:
    This macro retrieves data on the 312 randomized patients in the
    pbc data.

  Usage:
    %survah_sample_data(name=pbc, out=, t_unit=year);

  Arguments:
    name    Sample data set to load: pbc (default), cm214_pfs, or
            myeloid.
    out     Name of the output data set. The default is work.<name>.
    t_unit  The time unit: year (default), month, or day. Used for
            name=pbc only. Times are in months for cm214_pfs and
            in years (time_yr) for myeloid.

  Value:
    A data set.

  Details:
    This macro creates a sample data set to illustrate the use of
    %ahreg. The original pbc data in the R package survival include
    418 patients. This macro loads the 312 patients who were
    randomized. The status variable is 1 for death and 0 for alive.

    name=cm214_pfs and name=myeloid load the other sample data used in
    the examples of %ah1 and %ah2. See README.md for data sources.

  See also:
    pbc in the R package survival
---------------------------------------------------------------------*/

/* Main macro */
%macro survah_sample_data(name=pbc, out=, t_unit=year);
  %local _lib _mem _file _name _unit;
  %let _name=%lowcase(%superq(name));
  %let _unit=%lowcase(%superq(t_unit));
  %if not %length(%superq(out)) %then %let out=work.&_name;
  %if not %symexist(HOME_PATH) %then %do;
    %put ERROR: Define HOME_PATH before loading samples.; %return;
  %end;
  %if %sysfunc(countc(%superq(out),.)) ne 1 %then %do;
    %put ERROR: Sample OUT must be a two-level LIBREF.MEMBER name.; %return;
  %end;
  %let _lib=%qscan(%superq(out),1,.);
  %let _mem=%qscan(%superq(out),2,.);
  %if not %length(%superq(_lib)) or not %length(%superq(_mem))
      or %length(%superq(_lib))>8 or %length(%superq(_mem))>32 %then %do;
    %put ERROR: Sample OUT must be a valid two-level name (library up to 8 and member up to 32 characters).; %return;
  %end;
  %if not %sysfunc(nvalid(%superq(_lib),V7)) or not %sysfunc(nvalid(%superq(_mem),V7)) %then %do;
    %put ERROR: Sample OUT must be a valid two-level name (library up to 8 and member up to 32 characters).; %return;
  %end;
  %if %sysfunc(libref(&_lib)) ne 0 %then %do;
    %put ERROR: Sample output library is not assigned.; %return;
  %end;
  %if &_name ne pbc and &_name ne cm214_pfs and &_name ne myeloid %then %do;
    %put ERROR: NAME must be pbc, cm214_pfs or myeloid.; %return;
  %end;
  %if &_unit ne year and &_unit ne month and &_unit ne day %then %do;
    %put ERROR: T_UNIT must be year, month or day.; %return;
  %end;
  %let _file=&HOME_PATH/data/&_name..csv;
  %if not %sysfunc(fileexist(%superq(_file))) %then %do;
    %put ERROR: Bundled sample CSV is absent: &_file; %return;
  %end;
  data &out;
    infile "&_file" dsd dlm=',' firstobs=2 lrecl=32767 truncover;
    %if &_name=pbc %then %do;
      input time status arm age edema bili albumin protime;

      /* Recover the original integer day counts before converting
         units to avoid propagating rounding errors from the CSV file. */
      time=round(time*365.25,1);
      %if &_unit=year %then %do; time=time/365.25; %end;
      %if &_unit=month %then %do; time=time/365.25*12; %end;
    %end;
    %else %if &_name=cm214_pfs %then %do;
      input time status arm;

      /* Keep PFS times in months regardless of t_unit. */
    %end;
    %else %do;
      length trt sex flt3 $1 _txtime _crtime _rltime $32;
      input id trt $ sex $ flt3 $ futime death _txtime $ _crtime $ _rltime $
            time_yr arm_b strata;
      txtime=input(_txtime,?? best32.);
      crtime=input(_crtime,?? best32.);
      rltime=input(_rltime,?? best32.);
      drop _txtime _crtime _rltime;

      /* Recompute time_yr, arm_b, and strata from the original variables. */
      time_yr=futime/365.25;
      arm_b=(trt='B');
      if flt3='A' then strata=1;
      else if flt3='B' then strata=2;
      else if flt3='C' then strata=3;
    %end;
  run;
%mend;
