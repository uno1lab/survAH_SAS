/*---------------------------------------------------------------------
  survah.sas: Load the survAH macros

  Set HOME_PATH to the survAH_SAS root directory.
  Include this file before calling any survAH macro.

  Usage:
    %let HOME_PATH=/path/to/your/survAH_SAS;
    %include "&HOME_PATH/sas/survah.sas";
---------------------------------------------------------------------*/

%macro _survah_load;
  %if not %symexist(HOME_PATH) %then %do;
    %put ERROR: Define HOME_PATH before including survah.sas.;
    %return;
  %end;
  %if not %length(%superq(HOME_PATH)) %then %do;
    %put ERROR: HOME_PATH is empty.;
    %return;
  %end;
  %include "&HOME_PATH/sas/survah_common.sas";
  %include "&HOME_PATH/sas/ah_core.sas";
  %include "&HOME_PATH/sas/ahreg_modules.sas";
  %include "&HOME_PATH/sas/ah1.sas";
  %include "&HOME_PATH/sas/ah2.sas";
  %include "&HOME_PATH/sas/ahreg.sas";
  %include "&HOME_PATH/sas/sample_data.sas";
  %include "&HOME_PATH/sas/print_results.sas";
%mend;
%_survah_load;
