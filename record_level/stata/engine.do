* Registered estimator, implemented natively in Mata.
* Estimand/outcomes/exposure/sample: the model-specific contrasts and complete samples in 01--05.
* Units: runs, runner-days or complete runner-weeks. Bins are left-closed; 15--20 C is the reference.
* Unweighted except equal-runner checks (sqrt weights applied before within transformation).
* FE: pooled intercept, runner, runner-cell, clock event or runner seasonal slopes, as specified by caller.
* Controls/trends: passed unchanged from the registered model; no missing values are imputed.
* Identification uses the retained within variation. CR1 uses rank of the within design, not absorbed FE counts.
* Two-way covariance is clipped in column-scaled full-design coordinates, as in the approved engine.
version 15
capture mata: mata drop hr_*()
mata:
mata set matastrict off

real matrix hr_inverse(real matrix A, real scalar tol)
{
    real matrix Q
    real rowvector d, keep
    symeigensystem((A+A')/2,Q,d)
    keep=selectindex(d:>max(d)*tol)
    if (!cols(keep)) return(J(rows(A),cols(A),0))
    return(Q[,keep]*diag(1:/d[keep])*Q[,keep]')
}

real matrix hr_within(real matrix X, real colvector g, real matrix slopes)
{
    real colvector o, ix
    real matrix P, B, S
    real scalar i
    if (!rows(g)) return(X:-mean(X))
    o=order(g,1); P=panelsetup(g[o],1)
    for(i=1;i<=rows(P);i++) {
        ix=o[|P[i,1]\P[i,2]|]
        if (!cols(slopes)) X[ix,.]=X[ix,.]:-mean(X[ix,.])
        else {
            S=J(rows(ix),1,1),slopes[ix,.]
            B=pinv(S)*X[ix,.]
            X[ix,.]=X[ix,.]-S*B
        }
    }
    return(X)
}

real matrix hr_scores(real matrix X, real colvector e, real colvector g)
{
    real colvector o
    real matrix P
    o=order(g,1); P=panelsetup(g[o],1)
    return(panelsum(X[o,.]:*e[o],P))
}

void hr_fit(string scalar allvars, string scalar sample, string scalar fe, string scalar slopes,
            string scalar clusters, string scalar weight)
{
    external real matrix HR_INFL
    external real scalar HR_FACTOR, HR_N, HR_G, HR_K
    external string rowvector HR_NAMES
    real matrix D,W,S,Gm,Gs,Q,bread,Vz,V,Sc,sl
    real colvector y,e,g,sw,b,ix,cl,cl2,pair
    real rowvector dg,d,chosen
    string rowvector vars,cn
    real scalar n,k,p,gg,g2,g12,f,f2,f12,j
    vars=tokens(allvars); cn=tokens(clusters)
    D=st_data(.,vars,sample); y=D[,1]; W=D[,2..cols(D)]; n=rows(D)
    st_numscalar("__hr_mean",mean(y))
    if (weight!="") {
        sw=sqrt(st_data(.,weight,sample)); y=y:*sw; W=W:*sw
    }
    g=(fe=="" ? J(0,1,.) : st_data(.,fe,sample))
    sl=(slopes=="" ? J(n,0,.) : st_data(.,tokens(slopes),sample))
    W=hr_within(W,g,sl); y=hr_within(y,g,sl)
    chosen=selectindex(sqrt(colsum(W:^2)):>1e-9)
    W=W[,chosen]; vars=vars[1],vars[1:+chosen]
    Gm=quadcross(W,W); dg=sqrt(diagonal(Gm))'; dg=dg:+(dg:==0)
    Gs=Gm:/(dg'*dg)
    symeigensystem((Gs+Gs')/2,Q,d); k=sum(d:>max(d)*1e-12)
    bread=hr_inverse(Gs,1e-12)
    b=(bread*quadcross(W:/dg,y)):/dg'
    e=y-W*b
    cl=st_data(.,cn[1],sample)
    Sc=hr_scores(W:/dg,e,cl); gg=rows(Sc); f=gg/(gg-1)*(n-1)/(n-k)
    HR_INFL=(Sc*bread):/dg; HR_FACTOR=f
    Vz=f*bread*quadcross(Sc,Sc)*bread
    if (cols(cn)>1) {
        cl2=st_data(.,cn[2],sample)
        pair=st_data(.,"__hr_pair",sample)
        S=hr_scores(W:/dg,e,cl2); g2=rows(S); f2=g2/(g2-1)*(n-1)/(n-k)
        Vz=Vz+f2*bread*quadcross(S,S)*bread
        S=hr_scores(W:/dg,e,pair); g12=rows(S); f12=g12/(g12-1)*(n-1)/(n-k)
        Vz=Vz-f12*bread*quadcross(S,S)*bread
        symeigensystem((Vz+Vz')/2,Q,d)
        if (min(d)<0) Vz=Q*diag(rowmax((d' , J(cols(d),1,0))))*Q'
    }
    V=Vz:/(dg'*dg)
    // Only terms used by a reported contrast are posted; nuisance coefficients remain in the full-design covariance.
    chosen=J(1,0,.)
    for(j=2;j<=cols(vars);j++) {
        if (regexm(vars[j],"^(D|S[12]$|weekend_D|wbin_|lead[0-9]+_[DS]|lag[0-9]+_[DS]|forward_jump$|back_jump$|a3_precip_mm$)")) chosen=chosen,j-1
    }
    HR_NAMES=vars[1:+chosen]; HR_INFL=HR_INFL[,chosen]
    HR_N=n; HR_G=gg; HR_K=k
    st_matrix("__hr_b",b[chosen]'); st_matrix("__hr_V",V[chosen,chosen])
    st_local("hr_names",invtokens(HR_NAMES))
    st_numscalar("__hr_n",n); st_numscalar("__hr_g",gg); st_numscalar("__hr_k",k)
    st_numscalar("__hr_df",(cols(cn)>1 ? min((gg,g2))-1 : gg-1))
    st_store(.,"__hr_resid",sample,e)
}
end

capture program drop heat_fit
program define heat_fit, eclass
    syntax varlist(numeric) [if] [aweight], [fe(string) cluster(string)]
    if "`cluster'" == "" local cluster runner_id
    marksample touse
    local slopes ""
    if strpos("`fe'", "##") {
        local slopes "$HEAT_SEASON"
        local fe "runner_id"
        markout `touse' `slopes'
    }
    if "`fe'" != "" markout `touse' `fe'
    markout `touse' `cluster'
    local wvar ""
    if "`weight'" != "" {
        tempvar w
        quietly generate double `w' `exp'
        markout `touse' `w'
        quietly replace `touse'=0 if `w'<=0
        local wvar "`w'"
    }
    capture drop __hr_pair
    if `: word count `cluster'' > 1 quietly egen long __hr_pair=group(`cluster')
    capture drop __hr_resid
    quietly generate double __hr_resid=.
    mata: hr_fit("`varlist'","`touse'","`fe'","`slopes'","`cluster'","`wvar'")
    matrix colnames __hr_b = `hr_names'
    matrix colnames __hr_V = `hr_names'
    matrix rownames __hr_V = `hr_names'
    ereturn post __hr_b __hr_V, esample(`touse') obs(`=scalar(__hr_n)') dof(`=scalar(__hr_df)')
    ereturn scalar N_clust=scalar(__hr_g)
    ereturn scalar rank_within=scalar(__hr_k)
    ereturn scalar outcome_mean=scalar(__hr_mean)
    ereturn local cmd "heat_fit"
end
