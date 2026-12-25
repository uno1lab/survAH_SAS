%let HOME_PATH=/path/to/your/survAH_SAS;
%include "&HOME_PATH/sas/survah.sas";

/* Unadjusted analysis example: AH over [eta, tau] = [0, 21] */
%survah_sample_data(name=cm214_pfs, out=work.cm214);
%ah2(data=work.cm214, time=time, status=status, arm=arm, tau=21,
     out=work.example_ah2);
%print_ah2(out=work.example_ah2, digits=5);

/* Unadjusted analysis example: AH over [eta, tau] = [7, 21] */
%ah2(data=work.cm214, time=time, status=status, arm=arm, tau=21, eta=7,
     conf_int=0.95, out=work.example_ah2_eta);
%print_ah2(out=work.example_ah2_eta, digits=5);

/* Stratified analysis example */
%survah_sample_data(name=myeloid, out=work.myeloid);
%ah2(data=work.myeloid, time=time_yr, status=death, arm=arm_b, tau=3,
     conf_int=0.95, strata=strata, out=work.example_ah2_myeloid);
%print_ah2(out=work.example_ah2_myeloid, digits=5);

/* Independent censoring */
%survah_sample_data(name=pbc, out=work.pbc, t_unit=year);
%ahreg(data=work.pbc, time=time, status=status, covariates=arm edema bili,
       tau=7, link=log, out=work.example_reg);
%print_ahreg(out=work.example_reg);

/* Group specific censoring */
%ahreg(data=work.pbc, time=time, status=status, covariates=arm edema bili,
       tau=7, link=log, cens_strata=arm, out=work.example_reg_strata);
%print_ahreg(out=work.example_reg_strata);

/* Covariate dependent censoring via Cox */
%ahreg(data=work.pbc, time=time, status=status, covariates=arm edema bili,
       tau=7, link=log, cens_covs=arm edema, out=work.example_cox);
%print_ahreg(out=work.example_cox);

/* Covariate dependent censoring via Cox (identity link) */
%ahreg(data=work.pbc, time=time, status=status, covariates=arm edema bili,
       tau=7, link=identity, cens_covs=arm edema, out=work.example_reg_id_cox);
%print_ahreg(out=work.example_reg_id_cox);
