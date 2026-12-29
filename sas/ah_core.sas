/*---------------------------------------------------------------------
  ah_core.sas: Internal macros for %ah1 and %ah2

  Derived from the R package survAH. SAS/IML is required.
  The modules are defined in the PROC IML step of each caller.
---------------------------------------------------------------------*/

/* Define the IML modules for one- and two-sample analyses. */
%macro _survah_iml_core(diag=);
  start _survah_diag(istatus, icode, imessage);
    Status=blankstr(8); Code=blankstr(48); Message=blankstr(256);
    Status=istatus; Code=icode; Message=imessage;
    create &diag var {Status Code Message}; append; close &diag;

    /* Set the flag in the public macro's scope. */
    call symputx("_survah_diag_done","1","F");
  finish;

  /* KM estimates agree on both grids at event times.
     S[j] is survival immediately after grid[j].
     R[j] uses S[j-1] for the preceding interval. */
  start _survah_process(x,d,itau,grid,S,R,dH,G);
    n=nrow(x); ev=loc((d=1)#(x<=itau));
    times=0//itau;
    if ncol(ev)>0 then times=times//x[ev];
    grid=t(unique(times)); k=nrow(grid);
    S=j(k,1,1); R=j(k,1,0); inc=j(k,1,0); G=j(k,1,0);
    do j=1 to k;
      nr=sum(x>=grid[j]); ne=sum((x=grid[j])#(d=1));
      G[j]=nr/n;
      if nr>0 then inc[j]=ne/nr;
      if j>1 then do;
        S[j]=S[j-1]#(1-inc[j]);
        R[j]=R[j-1]+(grid[j]-grid[j-1])#S[j-1];
      end;
    end;

    /* Follow R's order of operations to minimize rounding differences. */
    H=cusum(inc); dH=H;
    if k>1 then dH[2:k]=H[2:k]-H[1:(k-1)];
  finish;

  /* Summary columns: n F R v_F v_R v_Q v_U need_stop max_time stopcode.
     stopcode: 1 = risk set exhausted, 2 = KM survival reached zero;
     1 takes priority if both hold. */
  start _survah_ah1(x,d,itau,a);
    run _survah_process(x,d,itau,grid,S,R,dH,G);
    n=nrow(x); k=nrow(grid); F=1-S[k]; Rt=R[k];
    vF=0; vR=0; vQ=0; vU=0;
    ev=loc(dH^=0);
    if ncol(ev)>0 then do;
      h=dH[ev]; g=G[ev]; rj=R[ev];
      vF=sum(h#((1-F)/F)##2/g);
      vR=sum(h#((Rt-rj)/Rt)##2/g);
      vQ=sum(h#(1/F-rj/Rt)##2/g);
      vU=sum(h#(1/Rt-F#rj/(Rt##2))##2/g);
    end;
    stopcode=0;
    if any(S=0) then stopcode=2;
    if max(x)<itau then stopcode=1;
    a=n||F||Rt||vF||vR||vQ||vU||(stopcode>0)||max(x)||stopcode;
  finish;

  /* Empty event sums are zero, even when Fbar = 0. */
  start _survah_var4strata(x,d,itau,Fbar,Rbar,vU,vQ);
    run _survah_process(x,d,itau,grid,S,R,dH,G);
    k=nrow(grid);
    vU=0; vQ=0; ev=loc(dH^=0);
    if ncol(ev)>0 then do;
      h=dH[ev]; g=G[ev]; rj=R[ev];

      /* S[k] and R[k] are S(tau) and R(tau) of this stratum. */
      vU=sum(h#(S[k]/Rbar+Fbar#(R[k]-rj)/(Rbar##2))##2/g);
      vQ=sum(h#(S[k]/Fbar+(R[k]-rj)/Rbar)##2/g);
    end;
  finish;

  /* For a zero estimate, keep both CI limits at zero,
     leave log-scale values missing, and set log_defined = 0. */
  start _survah_logrow(m,v,n,z);
    row=j(1,7,.); row[2]=sqrt(v/n); row[5]=m;
    if m>0 then do;
      row[1]=log(m); row[3]=row[1]-z#row[2];
      row[4]=row[1]+z#row[2]; row[6]=exp(row[3]); row[7]=exp(row[4]);
    end;
    else if m=0 then do; row[6]=0; row[7]=0; end;
    return(row);
  finish;

  /* Use 2*Phi(-|effect|/se) to avoid cancellation in the tails. When
     se = 0, p is 0 for nonzero effect and missing otherwise. */
  start _survah_pvalue(effect,se);
    p=.;
    if ^missing(effect) & ^missing(se) then do;
      if se>0 then p=2#cdf('NORMAL',-abs(effect)/se);
      else if se=0 & effect^=0 then p=0;
    end;
    return(p);
  finish;

  /* Contrast columns: est lower upper pvalue se variance
                       estimate_defined test_defined.
     scale=1: input is log ratio; scale=0: input is difference. */
  start _survah_contrast(effect,v,z,scale);
    row=j(1,8,.); row[,7:8]=0;
    if missing(effect) | missing(v) then return(row);
    if v<0 then return(row);
    se=sqrt(v); lo=effect-z#se; hi=effect+z#se;
    row[,1:3]=effect||lo||hi;
    if scale=1 then row[,1:3]=exp(row[,1:3]);
    row[4]=_survah_pvalue(effect,se); row[5]=se; row[6]=v;
    row[7]=(^missing(row[1])); row[8]=(^missing(row[4]));
    return(row);
  finish;

  /* Handle ratios when one or both average hazards are zero. */
  start _survah_ratio(a0,a1,v,z);
    if a0>0 & a1>0 then return(_survah_contrast(log(a1/a0),v,z,1));
    row=j(1,8,.); row[5]=sqrt(v); row[6]=v; row[,7:8]=0;
    if a0>0 & a1=0 then do;
      row[,1:4]=0; row[,7:8]=1;
    end;
    else if a0=0 & a1>0 then do;

      /* For an infinite ratio, retain R's p = 0 and leave
         the estimate missing. */
      row[4]=0; row[8]=1;
    end;
    return(row);
  finish;

  /* Both arms must be nonempty. The caller checks stopcode. */
  start _survah_pair(x,d,arm,itau,z,A,N,AH,C);
    A=j(2,10,.); N=j(2,4,.); AH=j(2,4,.); C=j(2,8,.);
    do b=0 to 1;
      idx=loc(arm=b); xx=x[idx]; dd=d[idx];
      run _survah_ah1(xx,dd,itau,aa); A[b+1,]=aa;
      N[b+1,]=nrow(xx)||sum((dd=1)#(xx<itau))||
               sum((dd=0)#(xx<itau))||sum(xx>=itau);
      r=_survah_logrow(aa[2]/aa[3],aa[6],aa[1],z);
      AH[b+1,]=r[,5:7]||r[2];
    end;
    ah0=A[1,2]/A[1,3]; ah1=A[2,2]/A[2,3];
    C[1,]=_survah_ratio(ah0,ah1,A[1,6]/A[1,1]+A[2,6]/A[2,1],z);
    C[2,]=_survah_contrast(ah1-ah0,A[1,7]/A[1,1]+A[2,7]/A[2,1],z,0);
  finish;

  start _survah_stoptext(a);
    if a[10]=1 then return('no subject at risk at tau');
    if a[10]=2 then return('Kaplan-Meier estimate of S(tau) is zero');
    return(' ');
  finish;

  start _survah_checkpair(A,context,ok);
    ok=0;
    do b=1 to 2;
      if A[b,8]=1 then do;
        msg=strip(context)+' arm '+strip(char(b-1))+': '+
            strip(_survah_stoptext(A[b,]))+
            '. Largest retained time='+strip(char(A[b,9]))+
            '. Nonparametric inference is unsupported; specify a smaller tau.';
        run _survah_diag('ERROR','NONPARAMETRIC_STOP',msg);
        print msg; return;
      end;
    end;
    ok=1;
  finish;
%mend _survah_iml_core;

/* Define the IML module for the stratified two-sample analysis.
   Complete all stratum-specific calculations before creating output.
   Weights are stratum proportions after applying the eta restriction. */
%macro _survah_iml_strata;
  start _survah_stratified(x,d,arm,st,itau,z,NN,SAH,SC,CC,ok);
    ok=0;
    levels=unique(st); ns=ncol(levels);
    if ns<=1 then do;
      run _survah_diag('ERROR','ONE_STRATUM','There is only one retained stratum.');
      return;
    end;
    F=j(ns,2,.); R=j(ns,2,.); nums=j(ns,2,.);
    eff=j(ns,2,.); vari=j(ns,2,.); lrkind=j(ns,1,0);
    do s=1 to ns;
      idx=loc(st=levels[s]); ax=arm[idx];
      context='Stratum '+strip(char(levels[s]));
      if sum(ax=0)=0 | sum(ax=1)=0 then do;
        run _survah_diag('ERROR','EMPTY_STRATUM_ARM',
            strip(context)+': both arms must be present after the eta restriction.');
        return;
      end;
      run _survah_pair(x[idx],d[idx],ax,itau,z,aa,pairN,pairAH,cc0);
      run _survah_checkpair(aa,context,pair_ok);
      if pair_ok=0 then return;
      F[s,]=t(aa[,2]); R[s,]=t(aa[,3]); nums[s,]=t(aa[,1]);
      a0=aa[1,2]/aa[1,3]; a1=aa[2,2]/aa[2,3];
      if a0>0 & a1>0 then eff[s,1]=log(a1/a0);
      else if a0>0 & a1=0 then lrkind[s]=-1;
      else if a0=0 & a1>0 then lrkind[s]=1;
      else lrkind[s]=2;
      eff[s,2]=a1-a0; vari[s,]=t(cc0[,6]);
    end;
    total=nums[,+]; wt=total/sum(total);
    Fbar=t(wt)*F; Rbar=t(wt)*R; abar=Fbar/Rbar;
    vU=j(ns,2,0); vQ=j(ns,2,0);
    do s=1 to ns;
      do b=0 to 1;
        idx=loc((st=levels[s])#(arm=b));
        run _survah_var4strata(x[idx],d[idx],itau,Fbar[b+1],Rbar[b+1],u,q);
        vU[s,b+1]=u; vQ[s,b+1]=q;
      end;
    end;

    /* The total sample size cancels from the variance formula. */
    VuBar=j(1,2,0); VqBar=j(1,2,0);
    SAH=j(2,7,.);
    do b=1 to 2;
      VuBar[b]=sum(vU[,b]#(wt##2)/nums[,b]);
      VqBar[b]=sum(vQ[,b]#(wt##2)/nums[,b]);
      rr=_survah_logrow(abar[b],VqBar[b],1,z);
      se=sqrt(VuBar[b]);
      SAH[b,]=abar[b]||(abar[b]-z#se)||(abar[b]+z#se)||
               rr[,6:7]||se||rr[2];
    end;
    SC=_survah_ratio(abar[1],abar[2],sum(VqBar),z)//
       _survah_contrast(abar[2]-abar[1],sum(VuBar),z,0);

    /* Leave the combined result missing if any stratum
       has zero or undefined variance. */
    CC=j(2,8,.); CC[,7:8]=0;
    do c=1 to 2;
      if ^any(missing(vari[,c])) & all(vari[,c]>0) then do;
        w=1/vari[,c]; vv=sum((w##2)#vari[,c])/(sum(w)##2);
        if c=1 & any(lrkind^=0) then do;
          if ^any(lrkind=2) then do;
            if any(lrkind=-1) & ^any(lrkind=1) then
              CC[c,]=_survah_ratio(1,0,vv,z);
            else if any(lrkind=1) & ^any(lrkind=-1) then
              CC[c,]=_survah_ratio(0,1,vv,z);
            else do; CC[c,5]=sqrt(vv); CC[c,6]=vv; end;
          end;
          else do; CC[c,5]=sqrt(vv); CC[c,6]=vv; end;
        end;
        else do;
          ee=sum(eff[,c]#w)/sum(w);
          CC[c,]=_survah_contrast(ee,vv,z,(c=1));
        end;
      end;
    end;

    /* Columns: stratum, total, arm0, arm1, is_total */
    NN=(t(levels)||total||nums||j(ns,1,0))//
       (.||sum(total)||nums[+,]||1);
    ok=1;
  finish;
%mend _survah_iml_strata;
