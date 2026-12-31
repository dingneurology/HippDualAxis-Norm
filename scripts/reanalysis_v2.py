"""Targeted re-analyses for the revised manuscript. Uses ONLY the three-cohort
files (ADNI, MCSA, HABS-HD). Prints/saves aggregate statistics only."""
import os, sys, warnings, numpy as np, pandas as pd
from scipy import stats
from lifelines import CoxPHFitter, KaplanMeierFitter
import statsmodels.formula.api as smf
warnings.filterwarnings('ignore')
D=os.path.join(sys.argv[1],'data_harmonized_3cohort/'); OUT=sys.argv[2]; part=sys.argv[3]
C3=['ADNI','MCSA','HABS-HD']; K=['cohort','participant_id','visit']
def save(r,n): 
    r=pd.DataFrame(r); r.to_csv(f'{OUT}/{n}.csv',index=False); print('\n##',n); print(r.round(5).to_string(index=False))
bl=pd.read_csv(D+'harmonized_baseline_subject_3cohort.csv',low_memory=False)
sc=pd.read_csv(D+'harmonized_normative_scores_scanlevel_3cohort.csv',low_memory=False)
lo=pd.read_csv(D+'harmonized_loco_oos_baseline_z_3cohort.csv',low_memory=False)
assert set(bl.cohort)==set(C3)==set(sc.cohort)==set(lo.cohort)
zc=[c for c in sc if c.startswith(('z_','dZ_','D_z_'))]
dt=bl.merge(sc.loc[sc.is_baseline_mri==1,K+zc],on=K,how='left').merge(lo,on=K,how='left')
dt=dt[(dt.qc_pass_mri==1)&dt.z_Whole_hippocampus.notna()].copy()
dt['cn']=dt.is_cn.astype(str).str.lower().isin(['true','1','1.0'])
dt['log_ptau']=np.where(dt.plasma_ptau217_primary>0,np.log(dt.plasma_ptau217_primary.where(dt.plasma_ptau217_primary>0)),np.nan)
dt['edu']=dt.groupby('cohort').education_years.transform(lambda x:x.fillna(x.median()))
R7=['Hippocampal_tail','CA1_Sub_head','CA1_Sub_body','Presubiculum_head','Presubiculum_body','CA4_DG_head','CA4_DG_body']
F9=['Whole_head','Whole_body','Hippocampal_tail','CA1_Sub_head','CA1_Sub_body','Presubiculum_head','Presubiculum_body','CA4_DG_head','CA4_DG_body']
dt['dzl']=dt.z_loco_pure_CA1_Sub_head-dt.z_loco_pure_Hippocampal_tail; dt['Dl']=np.nan
W=pd.read_csv(os.path.join(sys.argv[1],'results_3cohort/step17_loco_frozen_ridge_weights_3cohort.csv'))
dt['dual']=np.nan
for h in C3:
    t=dt[(dt.cohort!=h)&(dt.ref_cl20_12m==1)][['z_'+r for r in R7]].dropna()
    iS=np.linalg.inv(np.cov(t.T)); m=t.mean().values
    x=dt.loc[dt.cohort==h,['z_loco_pure_'+r for r in R7]].values-m
    dt.loc[dt.cohort==h,'Dl']=np.sqrt(np.einsum('ij,jk,ik->i',x,iS,x))
    P=['z_'+r for r in F9]+['dZ_CA1SubHead_minus_Tail','D_z_7mod']; L=['z_loco_pure_'+r for r in F9]+['dzl','Dl']
    tr=dt[(dt.cohort!=h)&dt.cn&(dt.conv_cn_to_impaired_years>0)&dt.conv_cn_to_impaired_event.notna()][P].dropna()
    w=W[W.held_out_cohort==h].set_index('feature').ridge_weight.reindex(P).values
    mu,sd=tr.mean().values,tr.std().values; lt=((tr.values-mu)/sd)@w
    dt.loc[dt.cohort==h,'dual']=(((dt.loc[dt.cohort==h,L].values-mu)/sd)@w-lt.mean())/lt.std(ddof=1)
CN=('conv_cn_to_impaired_years','conv_cn_to_impaired_event'); MC=('conv_mci_to_dem_years','conv_mci_to_dem_event')
def cox(d,cols,te,strata=None):
    c=CoxPHFitter(); c.fit(d[cols+list(te)+([strata] if strata else [])],te[0],te[1],strata=strata); return c
def ivm(b,s):
    b,s=np.array(b),np.array(s); w=1/s**2; m=(w*b).sum()/w.sum(); q=(w*(b-m)**2).sum(); k=len(b)
    t2=max(0,(q-(k-1))/(w.sum()-(w**2).sum()/w.sum())); wr=1/(s**2+t2); mr=(wr*b).sum()/wr.sum(); p=lambda z:2*stats.norm.sf(abs(z))
    return dict(fe=m,fe_se=w.sum()**-.5,fe_p=p(m*w.sum()**.5),I2=100*max(0,(q-k+1)/q) if q>0 else 0,re=mr,re_se=wr.sum()**-.5,re_p=p(mr*wr.sum()**.5))
if part=='surv':
    A=['age_at_mri','female','edu','apoe4_carrier']; rows=[]
    ab=dt.ab_pos_cl20_12m.notna(); mci=(dt.cohort=='ADNI')&(dt.dx_3cat=='MCI')
    TR=[('ADNI_CN_ptau',(dt.cohort=='ADNI')&dt.cn,CN,'log_ptau'),('ADNI_CN_Abeta',(dt.cohort=='ADNI')&dt.cn,CN,'abeta_centiloid'),
        ('MCSA_CN_12m',(dt.cohort=='MCSA')&dt.cn&ab,CN,'abeta_centiloid'),('MCSA_CN_24m',(dt.cohort=='MCSA')&dt.cn&(dt.abeta_abs_gap_days<=730.5),CN,'abeta_centiloid'),
        ('HABSHD_CN_ptau',(dt.cohort=='HABS-HD')&dt.cn,CN,'log_ptau'),('ADNI_MCI_ptau',mci,MC,'log_ptau'),('ADNI_MCI_Abeta',mci,MC,'abeta_centiloid')]
    for n,mk,te,bm in TR:
        d=dt[mk&(dt[te[0]]>0)&dt[te[1]].notna()].dropna(subset=A+[bm,'z_loco_pure_Whole_hippocampus','dual']).copy()
        d['bm']=stats.zscore(d[bm]); d['wh']=-d.z_loco_pure_Whole_hippocampus; d['wc']=-d.z_loco_clin_Whole_hippocampus
        f2,f3,f4,fj=[cox(d,A+['bm']+x,te) for x in([],['wh'],['dual'],['wh','dual'])]
        ch=2*(fj.log_likelihood_-f3.log_likelihood_)
        rows.append(dict(track=n,n=len(d),events=int(d[te[1]].sum()),C2=f2.concordance_index_,C_whole=f3.concordance_index_,C_dual=f4.concordance_index_,C_joint=fj.concordance_index_,LRT_dual_over_whole_p=stats.chi2.sf(ch,1),beta_dual=fj.params_['dual'],se_dual=fj.standard_errors_['dual']))
    save(rows,'A3_increment_frozen_dual_over_whole')
    r=pd.DataFrame(rows).set_index('track'); mt=[]
    for nm,s in [('3 CN cohorts',['ADNI_CN_Abeta','MCSA_CN_12m','HABSHD_CN_ptau']),('3 CN cohorts (MCSA 24m)',['ADNI_CN_Abeta','MCSA_CN_24m','HABSHD_CN_ptau'])]:
        mt.append(dict(set=nm,**ivm(r.beta_dual[s],r.se_dual[s])))
    save(mt,'A3_meta_increment')
    p=r.LRT_dual_over_whole_p.drop('MCSA_CN_24m'); print('Holm/Bonf min p x6',p.min()*6)
    # presubiculum vs whole equality test
    rows=[];b=[];s=[]
    for c in C3:
        d=dt[(dt.cohort==c)&dt.cn&(dt.ab_pos_cl20_12m==0)&(dt[CN[0]]>0)&dt[CN[1]].notna()].dropna(subset=A).copy()
        d['pr']=-stats.zscore(d.z_Presubiculum_head,ddof=1); d['wh']=-stats.zscore(d.z_Whole_hippocampus,ddof=1)
        f=cox(d,A+['pr','wh'],CN); V=f.variance_matrix_; dd=f.params_['pr']-f.params_['wh']; se=(V.loc['pr','pr']+V.loc['wh','wh']-2*V.loc['pr','wh'])**.5
        b.append(dd);s.append(se); rows.append(dict(cohort=c,n=len(d),ev=int(d[CN[1]].sum()),HR_pr=np.exp(f.params_['pr']),HR_wh=np.exp(f.params_['wh']),diff=dd,se=se,p=2*stats.norm.sf(abs(dd/se))))
    save(rows,'B2_presub_vs_whole_equality'); save([ivm(b,s)],'B2_presub_vs_whole_meta')
if part=='enrich':
    rng=np.random.default_rng(20261225); rows=[]
    def np_(t,e,h):
        k=KaplanMeierFitter().fit(t,e); return 1-float(k.predict(h))
    def T(l): 
        x=dt[l]; return x
    ab=dt.ab_pos_cl20_12m
    for n,mk,te,h,scr in [('ADNI_CN',(dt.cohort=='ADNI')&dt.cn&dt.log_ptau.notna(),CN,5,'pt'),('MCSA_CN',(dt.cohort=='MCSA')&dt.cn&ab.notna(),CN,5,'ab'),('HABSHD_CN',(dt.cohort=='HABS-HD')&dt.cn&dt.log_ptau.notna(),CN,3,'pt'),('ADNI_MCI',(dt.cohort=='ADNI')&(dt.dx_3cat=='MCI')&ab.notna(),MC,3,'ab')]:
        d=dt[mk&(dt[te[0]]>0)&dt[te[1]].notna()&dt.z_loco_pure_Whole_hippocampus.notna()]
        pos=d[d.log_ptau>=d.log_ptau.quantile(2/3)] if scr=='pt' else d[d.ab_pos_cl20_12m==1]
        def arms(q): 
            w=q.z_loco_pure_Whole_hippocampus; p=q.z_loco_pure_Presubiculum_head
            return dict(whole50=q[w<=w.median()],whole33=q[w<=w.quantile(1/3)+1e-9],presub50=q[p<=p.median()],dual50=q[q.dual>=q.dual.median()])
        def sv(q):
            e0=np_(q[te[0]],q[te[1]],h); return {k:100*(1-e0/max(np_(a[te[0]],a[te[1]],h),1e-9)) for k,a in arms(q).items()}
        pt=sv(pos); bs=pd.DataFrame([sv(pos.sample(len(pos),replace=True,random_state=rng.integers(1<<31))) for _ in range(500)])
        fr={'whole50':.5,'whole33':1/3,'presub50':.5,'dual50':.5}
        for k in pt: rows.append(dict(cohort=n,arm=k,n_pos=len(pos),n_arm=len(arms(pos)[k]),saved_pct=pt[k],lo=bs[k].quantile(.025),hi=bs[k].quantile(.975),bmpos_MRI_screened_per_enrolled=1/fr[k]))
    save(rows,'B7_enrichment_CI')
if part=='long':
    b=bl[['cohort','participant_id','ab_pos_cl20_12m','tau_pos_mtl','tau_mtl_suvr','plasma_ptau217_primary','age_at_mri']].rename(columns={'age_at_mri':'age_bl'})
    s=sc.drop(columns=[c for c in b if c in sc and c not in('cohort','participant_id')],errors='ignore').merge(b,on=['cohort','participant_id'])
    mr=pd.read_csv(D+'harmonized_mri_scanlevel_3cohort.csv',usecols=K+['Whole_head','Whole_body','Hippocampal_tail','Presubiculum_head'],low_memory=False)
    s=s.merge(mr,on=K,how='left',suffixes=('','_v'))
    s=s[(s.qc_pass_mri==1)&s.years_from_bl_mri.notna()&s.z_Whole_hippocampus.notna()]
    g=s.groupby(['cohort','participant_id']); s['nsc']=g.visit.transform('size'); s['span']=g.years_from_bl_mri.transform('max')-g.years_from_bl_mri.transform('min')
    s=s[(s.nsc>=2)&(s.span>=.25)].copy(); s['cn']=s.is_cn.astype(str).str.lower().isin(['true','1','1.0'])
    s['miss']=s.scanner_group.str.contains('Missing'); g=s.groupby(['cohort','participant_id'])
    s['nk']=g.scanner_group.transform(lambda x:x[~x.str.contains('Missing')].nunique()); s['anym']=g.miss.transform('any')
    s['lt']=np.log(s.plasma_ptau217_primary.where(s.plasma_ptau217_primary>0))
    SETS={'all':lambda d:d,'no_recorded_switch':lambda d:d[d.nk<=1],'same_vendor_or_protocol_confirmed':lambda d:d[(d.nk==1)&~d.anym]}
    s['AT']=np.where((s.ab_pos_cl20_12m==1)&(s.tau_pos_mtl==1),1,np.where((s.ab_pos_cl20_12m==0)&(s.tau_pos_mtl==0),0,np.nan))
    EXP=[('Abeta_all','ab_pos_cl20_12m',C3,False,False),('Abeta_CN','ab_pos_cl20_12m',C3,True,False),('AT_all','AT',['ADNI','HABS-HD'],False,False),('ptau_all','lt',['ADNI','HABS-HD'],False,True)]
    CT={'body-head':('Whole_body','Whole_head'),'tail-body':('Hippocampal_tail','Whole_body'),'tail-head':('Hippocampal_tail','Whole_head')}
    rows=[];ms=[]
    sel=sys.argv[4:] or ['','']
    for sn,sf in SETS.items():
        if sel[0] and sn!=sel[0]: continue
        for en,ex,cs,co,sca in EXP:
            if sel[-1] and en!=sel[-1]: continue
            for cn_,(B,A) in CT.items():
                for sk in ('z','pct'):
                    acc=[]
                    for c in cs:
                        d=sf(s[(s.cohort==c)&s[ex].notna()&(s.cn if co else True)]).copy()
                        if d.participant_id.nunique()<25 or d[ex].nunique()<2: continue
                        d['e']=stats.zscore(d[ex]) if sca else d[ex]
                        d['y']=d['z_'+B]-d['z_'+A] if sk=='z' else 100*(np.log(d[B])-np.log(d[A])); d['yr']=d.years_from_bl_mri
                        fm='y~yr*e+age_bl+female'+('+C(scanner_group)' if d.scanner_group.nunique()>1 else ''); d=d.dropna(subset=['y','e','age_bl','female'])
                        rs='~yr'
                        try:
                            f=smf.mixedlm(fm,d,groups=d.participant_id,re_formula='~yr').fit(reml=True,method='lbfgs')
                            if (not f.converged) or np.linalg.eigvalsh(np.asarray(f.cov_re)/f.scale).min()<1e-4: raise ValueError
                        except Exception:
                            rs='~1'; f=smf.mixedlm(fm,d,groups=d.participant_id).fit(reml=True)
                        be,se=f.params['yr:e'],f.bse['yr:e']; acc.append((be,se))
                        rows.append(dict(set=sn,exposure=en,contrast=cn_,scale=sk,cohort=c,n=d.participant_id.nunique(),n_pos=int(d.groupby('participant_id').e.first().gt(0).sum()),scans=len(d),re=rs,diff=be,se=se,p=2*stats.norm.sf(abs(be/se))))
                    if len(acc)>1: ms.append(dict(set=sn,exposure=en,contrast=cn_,scale=sk,k=len(acc),**ivm(*zip(*acc))))
    tg='_'.join(x for x in sel if x); tg='__'+tg if tg else ''
    save(rows,'A2_longitudinal_by_cohort'+tg); save(ms,'A2_longitudinal_meta'+tg)
if part=='race':
    h=dt[(dt.cohort=='HABS-HD')&dt.king_mri_scale.notna()&dt.education_years.notna()].copy(); rows=[]
    cov0='+age_at_mri+education_years+female'; cov1=cov0+'+bmi+htn_flag+dm_flag+dyslip_flag+hba1c'
    Z=lambda x:(x-x.mean())/x.std()
    for lab,x in [('p-tau217','log_ptau'),('Abeta-CL','abeta_centiloid'),('tau-PET','tau_mtl_suvr')]:
        for cl,cv in [('basic',cov0),('+BMI,HTN,DM,lipids,HbA1c',cov1)]:
            d=h.dropna(subset=[x]+[v for v in cv.split('+') if v]+['eth_group']).copy()
            if lab=='Abeta-CL': d=d[d.abeta_abs_gap_days<=365.25]
            d=d[d.eth_group.isin(['White','Black','Hispanic'])]; d['x']=Z(d[x]); d['k']=Z(d.king_mri_scale)
            rd=smf.ols('z_Whole_hippocampus~(x+k)*eth_group'+cv,d).fit(); fu=smf.ols('z_Whole_hippocampus~x*k*eth_group'+cv,d).fit(); p3=fu.compare_f_test(rd)[1]
            for e in ['White','Black','Hispanic']:
                q=d[d.eth_group==e]; f=smf.ols('z_Whole_hippocampus~x*k'+cv,q).fit(cov_type='HC3')
                rows.append(dict(marker=lab,cov=cl,eth=e,n=len(q),king_ge2=int((q.king_mri_scale>=2).sum()),b_int=f.params['x:k'],se=f.bse['x:k'],p=f.pvalues['x:k'],p3way=p3))
    save(rows,'B4_ethnoracial_interaction')
