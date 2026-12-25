/*---------------------------------------------------------------------
  ahreg_modules.sas: Internal macros for %ahreg

  Derived from the R package survAH.
  Numeric, already-expanded covariates only. SAS/IML is required.
  These macros emit IML modules inside PROC IML; do not call them
  directly.
---------------------------------------------------------------------*/

/* Quote each variable name for use as an IML string. */
%macro _survahreg_quoted_names(names);
  %local _survah_name_i;
  %do _survah_name_i=1 %to %sysfunc(countw(%superq(names),%str( )));
    "%scan(%superq(names),&_survah_name_i,%str( ))"
  %end;
%mend;

/* Define the rank and diagnostic modules. */
%macro _survahreg_util(out=);
  start survahreg_rank(M);

    /* Scale columns before SVD. Borderline ranks may differ from R
       even with the same relative tolerance (1E-7). */
    if countmiss(M)>0 then return(0);
    W=abs(M); scale=W[<>,];
    keep=loc(scale>0);
    if ncol(keep)=0 then return(0);
    W=M[,keep]/(j(nrow(M),1,1)*scale[,keep]);
    if nrow(W)<ncol(W) then W=t(W);
    call svd(U,D,V,W);
    if countmiss(D)>0 then return(0);
    return(sum(D > max(D)*1e-7));
  finish;

  start survahreg_diag(iStatus,iCode,iMessage,in_,itau,iconv,iiter,iqq,
                    imaxw,inrisk,irank);

    /* Set character lengths before CREATE. */
    Status=blankstr(8); Code=blankstr(32); Message=concat(blankstr(200),blankstr(200));
    n=.; tau=.; convergence=.; iterations=.; qq=.; ipcw_max=.;
    n_risk_tau=.; rank_design=.;
    create &out._diag var {Status Code Message n tau convergence iterations
                           qq ipcw_max n_risk_tau rank_design};
    Status=iStatus; Code=iCode; Message=iMessage; n=in_; tau=itau;
    convergence=iconv; iterations=iiter; qq=iqq; ipcw_max=imaxw;
    n_risk_tau=inrisk; rank_design=irank;
    append;
    close &out._diag;
    call symputx("_iml_diagnosed","1","F");
    if iStatus="ERROR" then print iCode iMessage;
  finish;
%mend;

/* Fit the model and compute the variance and outputs. */
%macro _survahreg_calculate(data=, time=, status=, covariates=, cens_strata=,
                        cens_covs=, tmppe=, zlist=, out=);
  start survahreg_calculate;
    %_survahreg_read(data=&data, time=&time, status=&status, covariates=&covariates,
      cens_strata=&cens_strata, cens_covs=&cens_covs)
    tau=&_tau; conf_int=&_ci; model_link="&_link_uc";
    n_risk_tau=sum(time>=tau); rankA=.; iter=0; conv=9; qq=.; ipcw_max=.;
    code=blankstr(32); msg=blankstr(256); code="OK"; wt=j(n,1,0);

    %if %length(%superq(cens_covs)) %then %do;
      use &tmppe;
        read all var {Parameter} into pe_names;
        read all var {Estimate StdErr DF} into pe;
      close &tmppe;
      q=ncol(Zc); wanted={&zlist}; bc=j(q,1,.); bcse=j(q,1,.);
      if nrow(pe)^=q then do;
        code="COX_PARAMETER_COUNT"; msg="PHREG returned an unexpected number of coefficients.";
      end;
      if code="OK" then do;
        do j=1 to q;
          found=loc(upcase(pe_names)=upcase(wanted[j]));
          if ncol(found)^=1 then do;
            code="COX_PARAMETER_NAME"; msg="Cannot uniquely match PHREG coefficients to censoring covariates.";
          end;
          else do;
            k=found[1]; bc[j]=pe[k,1]; bcse[j]=pe[k,2];
            if (countmiss(pe[k,])>0)|(pe[k,3]<=0)|(pe[k,2]<=0) then do;
              code="COX_INVALID_ESTIMATE"; msg="Missing or nonestimable PHREG coefficient.";
            end;
          end;
        end;
      end;
      if code="OK" then do;
        censor=(1-status)#(time<tau);
        run survahreg_cox1(time,censor,Zc,bc,tau,coxdist,ebz,Lam0,intEbar,
                       eta_beta,eta_lam,wt,code,msg);
      end;
    %end;
    %else %do;
      levels=t(unique(strata));
      do s=1 to nrow(levels);
        idx=loc(strata=levels[s]);
        run survahreg_kmcens2(time[idx],status[idx],tau,dist,surv,w,ok);
        if ok=0 then do;
          code="IPCW_ZERO_SURV";
          msg="KM censoring survival is undefined. Try a smaller tau or a different censoring model.";
        end;
        else wt[idx]=w;
      end;
    %end;
    if code^="OK" then do;
      run survahreg_diag("ERROR",code,msg,n,tau,conv,iter,qq,ipcw_max,n_risk_tau,rankA); return;
    end;
    needed=loc(((time<tau)#(status=1))|(time>=tau));
    if countmiss(wt)>0 then do;
      code="IPCW_NONFINITE"; msg="Nonfinite IPCW.";
    end;
    else if any(wt[needed]<=0) then do;
      code="IPCW_ZERO_SURV"; msg="Nonpositive IPCW.";
    end;
    if code^="OK" then do;
      run survahreg_diag("ERROR",code,msg,n,tau,conv,iter,qq,ipcw_max,n_risk_tau,rankA); return;
    end;
    ipcw_max=max(wt);
    run survahreg_newton(X,time,status,tau,wt,model_link,&_mi,&_tol,
                     beta,history,iter,qq,conv,rankA,code,msg);
    if code^="OK" then do;
      run survahreg_diag("ERROR",code,msg,n,tau,conv,iter,qq,ipcw_max,n_risk_tau,rankA); return;
    end;

    /* Recompute g, yy, and A at the final beta used for coefficient
       estimates and predicted hazards. */
    run survahreg_score(X,time,status,tau,wt,beta,model_link,g,yy,A,code,msg);
    if code^="OK" then do;
      run survahreg_diag("ERROR",code,msg,n,tau,conv,iter,qq,ipcw_max,n_risk_tau,rankA); return;
    end;
    %if %length(%superq(cens_covs)) %then %do;
      run survahreg_cox_ui(time,tau,X,Zc,yy,coxdist,ebz,Lam0,intEbar,eta_beta,eta_lam,Ui);
    %end;
    %else %do;
      run survahreg_km_ui(time,status,tau,strata,X,yy,Ui,code,msg);
    %end;
    if code="OK" then do;
      if countmiss(Ui)>0 then do;
        code="VARIANCE_NONFINITE"; msg="Nonfinite score influence function.";
      end;
    end;
    if code="OK" then do;
      B=t(Ui)*Ui/n; Ainv=inv(A); V=Ainv*B*Ainv/n;
      if countmiss(V)>0 then do;
        code="VARIANCE_NONFINITE"; msg="Nonfinite sandwich covariance.";
      end;
      else if any(vecdiag(V)<0) then do;
        code="VARIANCE_NEGATIVE"; msg="A sandwich variance estimate is negative.";
      end;
    end;
    if code^="OK" then do;
      run survahreg_diag("ERROR",code,msg,n,tau,conv,iter,qq,ipcw_max,n_risk_tau,rankA); return;
    end;

    se_b=sqrt(vecdiag(V)); zcrit=quantile("NORMAL",1-(1-conf_int)/2);
    lo_b=beta-zcrit*se_b; up_b=beta+zcrit*se_b;
    p=ncol(X); z_b=j(p,1,.); pv_b=j(p,1,.); zero_se=0;
    do j=1 to p;
      if se_b[j]>0 then do;
        z_b[j]=beta[j]/se_b[j]; pv_b[j]=2*(1-cdf("NORMAL",abs(z_b[j])));
      end;
      else do;

        /* When SE = 0, z is missing. The p-value is 0 for nonzero beta
           and missing otherwise. */
        zero_se=1; if beta[j]^=0 then pv_b[j]=0;
      end;
    end;
    if countmiss(beta)+countmiss(se_b)+countmiss(lo_b)+countmiss(up_b)>0 then do;
      code="INFERENCE_NONFINITE"; msg="Nonfinite coefficient or confidence limit.";
      run survahreg_diag("ERROR",code,msg,n,tau,conv,iter,qq,ipcw_max,n_risk_tau,rankA); return;
    end;
    positive_se=loc(se_b>0);
    if ncol(positive_se)>0 then do;
      if countmiss(z_b[positive_se])+countmiss(pv_b[positive_se])>0 then do;
        code="INFERENCE_NONFINITE"; msg="Nonfinite z statistic or p-value despite a positive SE.";
        run survahreg_diag("ERROR",code,msg,n,tau,conv,iter,qq,ipcw_max,n_risk_tau,rankA); return;
      end;
    end;

    %_survahreg_output(out=&out, cens_covs=&cens_covs)
    diag_status=blankstr(8); diag_status="OK"; code="OK"; msg=" ";
    if &_risk_warn then do;
      diag_status="WARNING"; code="LOW_RISK_TAU";
      msg=symget("_risk_msg");
    end;
    if ipcw_max>20 then do;
      diag_status="WARNING"; code="HIGH_IPCW";
      msg=concat(strip(msg)," Largest IPCW (",
                 strip(putn(round(ipcw_max,0.01),"best12.")),") exceeds 20.");
      print "WARNING: Largest inverse probability of censoring weight exceeds 20." ipcw_max;
    end;
    if zero_se then do;
      diag_status="WARNING"; code="ZERO_SE";
      msg=concat(strip(msg)," Zero SE. The z statistic is missing. If the estimate is also zero, the p-value is missing.");
    end;
    if conv^=0 then do;
      diag_status="WARNING"; code="NONCONVERGED";
      msg=concat("Newton-Raphson did not converge in &_mi iterations. ",
                 "Do not use these estimates. ",strip(msg));
      print "WARNING: Newton-Raphson did not converge. Do not use these estimates.";
    end;
    if diag_status="OK" then msg="Completed.";
    else msg=strip(msg);
    run survahreg_diag(diag_status,code,msg,n,tau,conv,iter,qq,ipcw_max,n_risk_tau,rankA);
    call symputx("_calc_ok","1","F");
  finish;
  run survahreg_calculate;
%mend;

/* Read the analysis variables into IML. */
%macro _survahreg_read(data=, time=, status=, covariates=, cens_strata=, cens_covs=);
  use &data;
    read all var {&time &status} into obs;
    %if %length(%superq(covariates)) %then %do;
      read all var {&covariates} into covs;
    %end;
    %if %length(%superq(cens_strata)) %then %do;
      read all var {&cens_strata} into strata;
    %end;
    %if %length(%superq(cens_covs)) %then %do;
      read all var {&cens_covs} into Zc;
    %end;
  close &data;
  time=obs[,1]; status=obs[,2]; n=nrow(time); X=j(n,1,1);
  term_names={"Intercept"};
  %if %length(%superq(covariates)) %then %do;
    X=X||covs; term_names=term_names||{%_survahreg_quoted_names(%superq(covariates))};
  %end;
  %if not %length(%superq(cens_strata)) %then %do;
    strata=j(n,1,1);
  %end;
%mend;

/* Check the input data before fitting. */
%macro _survahreg_preflight(data=, time=, status=, covariates=, cens_strata=,
                         cens_covs=, tmpin=, zlist=);
  start survahreg_preflight;
    %_survahreg_read(data=&data, time=&time, status=&status, covariates=&covariates,
                  cens_strata=&cens_strata, cens_covs=&cens_covs)
    tau=&_tau; code=blankstr(32); msg=blankstr(256); code="OK";
    rankA=.; nrisk=.;
    if countmiss(obs)+countmiss(X)+countmiss(strata)>0 then do;
      code="MISSING_INPUT"; msg="Missing input values are not allowed.";
    end;
    %if %length(%superq(cens_covs)) %then %do;
      if countmiss(Zc)>0 then do;
        code="MISSING_INPUT"; msg="Missing values in censoring covariates.";
      end;
    %end;
    if code="OK" then do;
      if any(time<=0) then do; code="INVALID_TIME"; msg="Observed times must be positive."; end;
      if any((status^=0)#(status^=1)) then do;
        code="INVALID_STATUS"; msg="Status must be numeric (0 or 1).";
      end;
    end;
    if code="OK" then do;
      nrisk=sum(time>=tau);
      if tau>max(time) then do;
        code="TAU_EXCEEDS_FOLLOWUP"; msg=concat("Tau (",strip(putn(tau,"best12.")),
          ") exceeds the largest observed time (",
          strip(putn(max(time),"best12.")),").");
      end;
    end;
    if code="OK" then do;
      levels=t(unique(strata)); risk_warn=0; min_risk=.; min_level=.;
      do s=1 to nrow(levels);
        idx=loc(strata=levels[s]); snrisk=sum(time[idx]>=tau);
        if tau>max(time[idx]) then do;
          code="TAU_EXCEEDS_STRATUM";
          msg=concat("Tau (",strip(putn(tau,"best12.")),
            ") exceeds the largest observed time (",
            strip(putn(max(time[idx]),"best12.")),") in censoring stratum ",
            strip(putn(levels[s],"best12.")),".");
          print (levels[s]) (max(time[idx]))[label="Largest observed time"];
        end;
        if snrisk<10 then do;
          risk_warn=1;
          if missing(min_risk) | snrisk<min_risk then do;
            min_risk=snrisk; min_level=levels[s];
          end;
          print "WARNING: Fewer than 10 subjects at risk at tau in censoring stratum."
                 (levels[s]) snrisk;
        end;
        %if not %length(%superq(cens_covs)) %then %do;
          dist=unique(time[idx]//tau);
          if ncol(dist)<2 then do;
            code="UNSUPPORTED_SINGLE_TIME";
            msg="Each censoring stratum must have at least two distinct times up to tau.";
          end;
        %end;
      end;
      call symputx("_risk_warn",strip(char(risk_warn)),"F");

      /* Report the censoring stratum with the fewest subjects at risk. */
      if risk_warn=1 then do;
        risk_msg=concat("Only ",strip(putn(min_risk,"best12.")),
          " subjects are at risk at tau");
        if nrow(levels)>1 then risk_msg=concat(risk_msg,
          " in censoring stratum ",strip(putn(min_level,"best12.")));
        call symputx("_risk_msg",concat(risk_msg,"."),"F");
      end;
    end;
    if code="OK" then do;
      if ("&_link_uc"="LOG")&(sum(status#(time<=tau))=0) then do;
        code="NO_EVENTS_LOG";
        msg="No events by tau. The log-link intercept is not estimable.";
      end;
    end;
    if code="OK" then do;
      rankA=survahreg_rank(X);
      if rankA<ncol(X) then do;
        code="RANK_DESIGN"; msg="Outcome covariates are constant or collinear.";
      end;
    end;
    %if %length(%superq(cens_covs)) %then %do;
      if code="OK" then do;
        censor=(1-status)#(time<tau);
        if sum(censor)=0 then do;
          code="COX_NO_EVENTS";
          msg="No censoring events before tau. Consider using KM.";
        end;
      end;
      if code="OK" then do;
        centered=Zc-j(n,1,1)*Zc[:,];
        if survahreg_rank(centered)<ncol(Zc) then do;
          code="RANK_COX"; msg="Censoring covariates are constant or collinear.";
        end;
      end;
    %end;
    if code^="OK" then do;
      run survahreg_diag("ERROR",code,msg,n,tau,.,0,.,.,nrisk,rankA); return;
    end;
    %if %length(%superq(cens_covs)) %then %do;
      cox_input=time||censor||Zc; cox_names={_survah_time _survah_cens &zlist};
      create &tmpin from cox_input[colname=cox_names]; append from cox_input; close &tmpin;
    %end;
    call symputx("_pre_ok","1","F");
  finish;
  run survahreg_preflight;
%mend;

/* Write the output data sets. */
%macro _survahreg_output(out=, cens_covs=);
  term=blankstr(32); link=blankstr(8);
  est=.; se=.; lower=.; upper=.; z=.; pvalue=.;
  iterations=iter; convergence=conv; converged=(conv=0);
  create &out var {term est se lower upper z pvalue link tau conf_int n
                   iter iterations converged convergence qq ipcw_max n_risk_tau};
  do j=1 to ncol(X);
    term=term_names[j]; link="&_link_uc"; est=beta[j]; se=se_b[j];
    lower=lo_b[j]; upper=up_b[j]; z=z_b[j]; pvalue=pv_b[j]; append;
  end;
  close &out;

  term1=blankstr(32); term2=blankstr(32); covariance=.;
  create &out._cov var {term1 term2 covariance};
  do i=1 to ncol(X);
    do j=1 to ncol(X);
      term1=term_names[i]; term2=term_names[j]; covariance=V[i,j]; append;
    end;
  end;
  close &out._cov;

  obs_id=.; term=blankstr(32); contribution=.;
  create &out._ui var {obs_id term contribution};
  do obs_id=1 to n;
    do j=1 to ncol(X);
      term=term_names[j]; contribution=Ui[obs_id,j]; append;
    end;
  end;
  close &out._ui;

  ipcw_data=t(1:n)||time||status||wt||g;
  ipcw_names={obs_id time status ipcw predicted};
  create &out._ipcw from ipcw_data[colname=ipcw_names]; append from ipcw_data; close &out._ipcw;

  saved_beta=beta; saved_qq=qq;
  term=blankstr(32); iteration=.; beta=.; qq=.;
  create &out._history var {iteration qq term beta};
  do i=1 to iter;
    do j=1 to ncol(X);
      iteration=history[i,1]; qq=history[i,2]; term=term_names[j];
      beta=history[i,j+2]; append;
    end;
  end;
  close &out._history;
  beta=saved_beta; qq=saved_qq;

  term=blankstr(32); estimate=.; stderr=.;
  create &out._cens var {term estimate stderr};
  %if %length(%superq(cens_covs)) %then %do;
    cens_names={%_survahreg_quoted_names(%superq(cens_covs))};
    do j=1 to ncol(Zc);
      term=cens_names[j]; estimate=bc[j]; stderr=bcse[j]; append;
    end;
  %end;
  close &out._cens;
%mend;

/* Compute KM censoring weights. */
%macro _survahreg_km;
  start survahreg_kmcens2(itime,istatus,itau,distinct,surv,ipcw,ok);
    ok=0; n=nrow(itime); distinct=t(unique(itime//itau)); nt=nrow(distinct);

    /* Reject nt = 1 because R's 2:t yields c(2, 1) when t = 1. */
    if nt<2 then return;
    surv=j(nt,1,1);
    product=1;
    do j=1 to nt;
      nrisk=sum(itime>=distinct[j]);
      if nrisk=0 then return;
      dc=sum((itime=distinct[j])#(istatus=0));
      product=product*(1-dc/nrisk); surv[j]=product;
    end;

    /* Use the left limit G(t-). */
    surv[2:nt]=surv[1:nt-1]; surv[1]=1;
    ipcw=j(n,1,0); p=loc(distinct=itau); gtau=surv[p[1]];
    do i=1 to n;

      /* Use OR to avoid double-counting events at tau. */
      needed=((itime[i]<=itau)&(istatus[i]=1))|(itime[i]>=itau);
      if needed then do;
        g=gtau;
        if (itime[i]<=itau)&(istatus[i]=1) then do;
          p=loc(distinct=itime[i]); g=surv[p[1]];
        end;
        if g<=0 then return;
        ipcw[i]=1/g;
      end;
    end;
    if countmiss(ipcw)>0 then return;
    ok=1;
  finish;
%mend;

/* Compute Cox censoring weights and influence functions. */
%macro _survahreg_cox;
  start survahreg_cox1(itime,cens_event,Z,bc,itau,distinct,ebz,Lam0,intEbar,
                   eta_beta,eta_lam,ipcw,code,msg);
    code="OK"; msg=" "; n=nrow(itime); q=ncol(Z); onesq=j(1,q,1);

    /* cens_event = 1 - status before tau and 0 otherwise. */
    ebz=exp(Z*bc);
    if countmiss(ebz)>0 then do;
      code="COX_OVERFLOW"; msg="Nonfinite Cox relative risk."; return;
    end;
    if any(ebz<=0) then do;
      code="COX_OVERFLOW"; msg="Cox relative risk underflowed to zero."; return;
    end;
    distinct=t(unique(0//itime//itau)); nt=nrow(distinct);
    dMi=j(n,nt,0); eta_lam=j(n,nt,0); dLam=j(nt,1,0);
    Ibeta=j(q,q,0); score=j(n,q,0); cumE=j(nt,q,0);
    do j=1 to nt;
      risk=(itime>=distinct[j]); dNi=(itime=distinct[j])#(cens_event=1);
      Yebz=risk#ebz; denom=sum(Yebz);
      if countmiss(denom)>0 then do;
        code="COX_OVERFLOW"; msg="Nonfinite Cox risk-set sum."; return;
      end;
      if denom<=0 then do;
        code="COX_RISK_ZERO"; msg="Zero Cox risk-set denominator."; return;
      end;
      S0=denom/n; zbar=t((Z#(Yebz*onesq))[+,])/denom;
      S2=t(Z#(Yebz*onesq))*Z/denom;
      dLam[j]=sum(dNi)/denom;
      cumE[j,]=dLam[j]*t(zbar);
      if j>1 then cumE[j,]=cumE[j,]+cumE[j-1,];
      dMi[,j]=dNi-Yebz*dLam[j];
      Ibeta=Ibeta+(S2-zbar*t(zbar))*(sum(dNi)/n);
      score=score+(Z-j(n,1,1)*t(zbar))#(dMi[,j]*onesq);
      eta_lam[,j]=dMi[,j]/S0;
      if j>1 then eta_lam[,j]=eta_lam[,j]+eta_lam[,j-1];
    end;

    /* Use Efron for bc only. As in R's cox1, use Breslow risk-set
       sums for the baseline hazard and influence functions,
       even with ties. */
    if countmiss(Ibeta)+countmiss(score)+countmiss(eta_lam)>0 then do;
      code="COX_NONFINITE"; msg="Nonfinite Cox information or score."; return;
    end;
    if survahreg_rank(Ibeta)<q then do;
      code="RANK_COX"; msg="Singular Cox information matrix."; return;
    end;
    eta_beta=t(inv(Ibeta)*t(score)); breslow=cusum(dLam);
    Lam0=j(n,1,0); intEbar=j(n,q,0); ipcw=j(n,1,0);
    do i=1 to n;
      stop_time=itime[i]><itau;
      p=loc(distinct=stop_time);
      Lam0[i]=breslow[p[1]]; intEbar[i,]=cumE[p[1],];
      if (cens_event[i]=0)|(itime[i]>=itau) then do;
        g=exp(-Lam0[i]*ebz[i]);
        if (countmiss(g)>0)|(g<=0) then do;
          code="IPCW_ZERO_SURV";
          msg="Censoring survival is zero where an IPCW is needed."; return;
        end;
        ipcw[i]=1/g;
      end;
    end;
    if countmiss(ipcw)+countmiss(eta_beta)+countmiss(eta_lam)+countmiss(intEbar)>0 then do;
      code="COX_NONFINITE"; msg="Nonfinite Cox IPCW or influence function.";
    end;
  finish;
%mend;

/* Solve the estimating equation by Newton-Raphson. */
%macro _survahreg_fit;
  start survahreg_score(X,time,status,tau,wt,beta,link,g,yy,A,code,msg);
    code="OK"; msg=" "; n=nrow(X); p=ncol(X);
    g=X*beta;
    if link="LOG" then g=exp(g);
    if countmiss(g)>0 then do;
      code="FIT_NONFINITE"; msg="Nonfinite fitted average hazard."; return;
    end;
    if link="LOG" then do;
      if any(g<=0) then do;
        code="FIT_UNDERFLOW"; msg="Log-link fitted hazard underflowed to zero."; return;
      end;
    end;
    event=(time<tau)+(time=tau)#status;
    tmin=time><tau; yy=(event-g#tmin)#wt; zz=tmin#wt;
    if link="LOG" then zz=zz#g;
    A=-t(X#(zz*j(1,p,1)))*X/n;
    if countmiss(yy)+countmiss(A)>0 then do;
      code="FIT_NONFINITE"; msg="Nonfinite score or derivative matrix.";
    end;
  finish;

  start survahreg_newton(X,time,status,tau,wt,link,maxiter,tol,
                      beta,history,iter,qq,conv,rankA,code,msg);
    p=ncol(X); n=nrow(X); code="OK"; msg=" "; conv=9; iter=0; qq=.;
    crude=sum(status#(time<=tau))/sum(time><tau);
    if countmiss(crude)>0 then do;
      code="FIT_NONFINITE"; msg="Nonfinite crude-rate starting value."; return;
    end;
    if (link="LOG")&(crude=0) then do;
      code="NO_EVENTS_LOG";
      msg="No events by tau. The log-link intercept is not estimable."; return;
    end;
    b0=crude; if link="LOG" then b0=log(crude);
    beta=j(p,1,0); beta[1]=b0; history=j(maxiter,p+2,.);
    do k=1 to maxiter;
      run survahreg_score(X,time,status,tau,wt,beta,link,g,yy,A,code,msg);
      if code^="OK" then return;

      /* Check the rank of A only at the first iteration.
         Store this rank in rankA. Treat subsequent SOLVE or INV
         failures as numerical errors. Do not use a generalized inverse. */
      if k=1 then do;
        rankA=survahreg_rank(A);
        if rankA<p then do;
          code="RANK_DESIGN";
          msg="Initial derivative matrix is singular. Check outcome covariates."; return;
        end;
      end;
      score=t((X#(yy*j(1,p,1)))[:,]);

      /* Avoid reusing the previous update if SOLVE fails. */
      delta=j(p,1,.); delta=solve(A,score);
      if countmiss(delta)>0 then do;
        code="FIT_NONFINITE"; msg="Nonfinite Newton update."; return;
      end;
      qq=sum(delta##2);
      if countmiss(qq)>0 then do;
        code="FIT_NONFINITE"; msg="Squared norm of the Newton update overflowed."; return;
      end;
      iter=k; history[k,]=k||qq||t(beta); beta=beta-delta;
      if qq<=tol then do; conv=0; leave; end;
    end;
    history=history[1:iter,];
  finish;
%mend;

/* Compute influence functions for the sandwich variance. */
%macro _survahreg_variance;
  start survahreg_km_ui(time,status,tau,strata,X,yy,Ui,code,msg);
    n=nrow(time); p=ncol(X); term1=X#(yy*j(1,p,1)); Ui=term1;
    levels=t(unique(strata)); code="OK"; msg=" ";

    /* Reorder summations to avoid creating an n_g by n_g matrix. */
    do s=1 to nrow(levels);
      idx=loc(strata=levels[s]); ts=time[idx]; ss=status[idx]; ns=ncol(idx);
      term_g=term1[idx,]; correction=j(ns,p,0);
      cens=loc((ss=0)#(ts<tau));
      if ncol(cens)>0 then do;
        uu=unique(ts[cens]);
        do k=1 to ncol(uu);
          u=uu[k]; risk=(ts>=u); dn=(ts=u)#(ss=0); nrisk=sum(risk);
          score_tail=loc(ts>u);
          if ncol(score_tail)>0 then do;
            tail_term=term_g[score_tail,]; tail_sum=tail_term[+,];
            correction=correction+((dn-risk*(sum(dn)/nrisk))/nrisk)*tail_sum;
          end;
        end;
      end;
      Ui[idx,]=term_g+correction;
    end;
  finish;

  start survahreg_cox_ui(time,tau,X,Z,yy,dist,ebz,Lam0,intEbar,eta_beta,eta_lam,Ui);
    n=nrow(time); p=ncol(X); q=ncol(Z); nt=nrow(dist); onesp=j(1,p,1);
    term1=X#(yy*onesp);
    scaled=term1#(ebz*onesp);
    wc=Z#(Lam0*j(1,q,1))-intEbar;
    Kgamma=t(scaled)*wc/n;
    term2=eta_beta*t(Kgamma);

    /* Aggregate score contributions at min(time, tau) on the
       unshifted grid before multiplying by the baseline hazard
       influence columns. */
    stop_times=time><tau;
    grouped=j(nt,p,0);
    do i=1 to n;
      k=loc(dist=stop_times[i]);
      grouped[k[1],]=grouped[k[1],]+scaled[i,];
    end;
    Ui=term1+term2+eta_lam*grouped/n;
  finish;
%mend;
