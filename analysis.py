#!/usr/bin/env python3
"""Reproducible quantitative analysis of the validated GDELT coverage sample."""
import os
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
import pathlib,json,math,re,collections,itertools,warnings,platform
import numpy as np,pandas as pd,scipy
from scipy import stats,optimize,sparse
from scipy.special import expit
from scipy.optimize import linear_sum_assignment
from sklearn.feature_extraction.text import TfidfVectorizer,ENGLISH_STOP_WORDS
from sklearn.decomposition import NMF
from sklearn.exceptions import ConvergenceWarning
import sklearn
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
ROOT=pathlib.Path(__file__).resolve().parent;D=ROOT/'data_final';O=ROOT/'outputs';F=ROOT/'figures';O.mkdir(exist_ok=True);F.mkdir(exist_ok=True)
YEARS=[2019,2020,2022];COLORS=['#315D85','#C47736','#2D8477'];SEED=1783
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.titleweight':'bold','axes.labelsize':10,'figure.facecolor':'white','savefig.facecolor':'white','axes.grid':False})
def output(df,name):df.to_csv(O/(name+'.csv'),index=False);return df
def save(fig,name):fig.tight_layout();fig.savefig(F/(name+'.png'),dpi=250,bbox_inches='tight');plt.close(fig)
def holm(p):
 p=np.asarray(p,float);order=np.argsort(p);adj=np.empty(len(p));adj[order]=np.minimum(1,np.maximum.accumulate(p[order]*(len(p)-np.arange(len(p)))));return adj

def design(df):
 year=np.asarray(df.year);mo=np.asarray(pd.to_datetime(df.day).dt.month);return np.column_stack([np.ones(len(df)),year==2020,year==2022,mo==11,mo==12]).astype(float)
def weeks(df,block_days=7):return np.asarray([f'{d.year}-{(d.date()-pd.Timestamp(d.year,10,1).date()).days//block_days:02d}' for d in pd.to_datetime(df.day)])
def meat(scores,labels):
 _,idx=np.unique(np.asarray(labels,dtype=str),return_inverse=True);g=int(idx.max()+1);n,k=scores.shape;sg=np.zeros((g,k));np.add.at(sg,idx,scores)
 if g<=1 or n<=k:raise ValueError('Insufficient observations or clusters')
 return (sg.T@sg)*(g/(g-1))*((n-1)/(n-k)),g

def fit(df,ycol,family,exposure=None,article=False,block_days=7):
 X=design(df);y=np.asarray(df[ycol],float);n,k=X.shape;assert np.linalg.matrix_rank(X)==k
 if family=='poisson':
  off=np.log(np.asarray(df[exposure],float));assert np.isfinite(off).all();b=np.zeros(k);b[0]=np.log(y.sum()/np.exp(off).sum());
  def calc(b):
   eta=X@b+off;mu=np.exp(np.clip(eta,-700,700));return np.sum(mu-y*eta),X.T@(mu-y)
  opt=optimize.minimize(calc,b,jac=True,method='BFGS',options={'gtol':1e-8,'maxiter':1000});b=opt.x;mu=np.exp(X@b+off);w=mu;ll=float(np.sum(y*np.log(mu)-mu-scipy.special.gammaln(y+1)));dev=float(2*np.sum(scipy.special.xlogy(y,y/mu)-(y-mu)));disp=float(np.sum((y-mu)**2/mu)/(n-k));grad=float(np.max(np.abs(X.T@(y-mu))))
 elif family=='logit':
  b=np.zeros(k);b[0]=np.log(np.mean(y)/(1-np.mean(y)))
  def calc(b):
   eta=X@b;return np.sum(np.logaddexp(0,eta)-y*eta),X.T@(expit(eta)-y)
  opt=optimize.minimize(calc,b,jac=True,method='BFGS',options={'gtol':1e-8,'maxiter':1000});b=opt.x;mu=expit(X@b);w=mu*(1-mu);ll=float(-calc(b)[0]);dev=float(-2*ll);disp=float(np.sum((y-mu)**2/w)/(n-k));grad=float(np.max(np.abs(X.T@(y-mu))))
 else:
  b=np.linalg.lstsq(X,y,rcond=None)[0];mu=X@b;w=np.ones(n);ll=np.nan;dev=float(np.sum((y-mu)**2));disp=float(dev/(n-k));grad=float(np.max(np.abs(X.T@(y-mu))))
 if grad>1e-4:raise ValueError(f'{family} score not converged: {grad}')
 H=X.T@(X*w[:,None]);bread=np.linalg.inv(H);scores=X*(y-mu)[:,None];tw=weeks(df,block_days);Mw,Gw=meat(scores,tw);cov=bread@Mw@bread;dfree=Gw-1;cov_method=f'year-{block_days}-day cluster';Gs=0
 if article:
  src=df.source_domain.astype(str).to_numpy();Ms,Gs=meat(scores,src);Mi,Gi=meat(scores,np.char.add(np.char.add(src.astype(str),'|'),tw.astype(str)));V=bread@(Ms+Mw-Mi)@bread;V=(V+V.T)/2
  if np.linalg.eigvalsh(V).min()>=-1e-10 and np.all(np.diag(V)>0):cov=V;cov_method=f'two-way source and year-{block_days}-day cluster';dfree=min(Gs,Gw)-1
  else:cov_method=f'year-{block_days}-day cluster (two-way covariance non-PSD)'
 # Wald tests are approximate cluster-robust t/F with conservative df = smaller cluster count minus one.
 R=np.eye(k)[1:3];rv=R@cov@R.T;rb=R@b;wald=float(rb@np.linalg.solve(rv,rb));om_p=float(stats.f.sf(wald/2,2,dfree));contrasts=[]
 for label,L in [('2020 vs 2019',[0,1,0,0,0]),('2022 vs 2019',[0,0,1,0,0]),('2022 vs 2020',[0,-1,1,0,0])]:
  L=np.asarray(L);est=float(L@b);se=float(np.sqrt(L@cov@L));t=est/se;p=float(2*stats.t.sf(abs(t),dfree));crit=stats.t.ppf(.975,dfree);lo=est-crit*se;hi=est+crit*se
  if family in ('poisson','logit'):effect,lo,hi=np.exp([est,lo,hi]);metric='IRR' if family=='poisson' else 'OR'
  else:effect=est;metric='tone-point difference'
  contrasts.append(dict(contrast=label,metric=metric,estimate=float(effect),ci_low=float(lo),ci_high=float(hi),log_or_linear_coefficient=est,cluster_se=se,t_stat=t,df=dfree,p_raw=p))
 for r,p in zip(contrasts,holm([x['p_raw'] for x in contrasts])):r['p_holm']=p
 coefs=[]
 for name,coef,se in zip(['Intercept','Year 2020','Year 2022','November','December'],b,np.sqrt(np.diag(cov))):coefs.append({'parameter':name,'coefficient':coef,'robust_se':se})
 diag=dict(model_family=family,n=n,k=k,cluster_block_days=block_days,time_clusters=Gw,source_clusters=Gs,covariance=cov_method,df=dfree,converged=grad<=1e-4,max_abs_score=grad,log_likelihood=ll,deviance_or_sse=dev,pearson_dispersion_or_residual_variance=disp,design_condition=float(np.linalg.cond(X)),wald_F=wald/2,p_omnibus=om_p)
 return diag,contrasts,coefs

def fit_models(d,c,matched):
 daily_m=d[d.md.isin(matched)].copy();article_m=c[c.md.isin(matched)].copy();dedup=c.sort_values(['day','article_url']).drop_duplicates(['year','headline_norm']);d=d.copy();d['extended']=d.core_matches+d.additional_matches;daily_m['extended']=daily_m.core_matches+daily_m.additional_matches
 specs=[('H1_coverage_primary',d,'core_matches','poisson','eligible_unique_urls',False),('H1_matched_dates',daily_m,'core_matches','poisson','eligible_unique_urls',False),('H1_complete_days',d[d.valid_coverage.eq(1)],'core_matches','poisson','eligible_unique_urls',False),('H1_broader_screen',d,'extended','poisson','eligible_unique_urls',False),('digital_coverage_exploratory',d,'core_digital_context','poisson','eligible_unique_urls',False),('H2_tone_primary',c,'tone','linear',None,True),('H2_matched_dates',article_m,'tone','linear',None,True),('H2_dedup_headlines',dedup,'tone','linear',None,True),('H3_digital_primary',c,'digital_context_flag','logit',None,True),('H3_matched_dates',article_m,'digital_context_flag','logit',None,True),('H3_dedup_headlines',dedup,'digital_context_flag','logit',None,True)]
 # Additional fixed sensitivity specifications: longer time clusters and stable-source coverage.
 sd=pd.read_csv(D/'source_day_coverage.csv'); common=sd.groupby('source_domain').year.nunique();common=set(common[common.eq(3)].index);stable=sd[sd.source_domain.isin(common)].groupby(['day','year'],as_index=False).agg(core_matches=('core','sum'),eligible_unique_urls=('eligible','sum'));stable['md']=stable.day.str[5:];output(stable,'common_source_daily_coverage');(O/'common_source_info.json').write_text(json.dumps({'common_source_domains':len(common),'observations':len(stable),'eligible_url_days':int(stable.eligible_unique_urls.sum()),'core_matches':int(stable.core_matches.sum())},indent=2));specs.append(('H1_common_source_pool',stable,'core_matches','poisson','eligible_unique_urls',False))
 diags=[];contr=[];coefs=[]
 for name,df,y,fam,ex,art in specs:
  result=fit(df,y,fam,ex,art);diag,rows,coeff=result;diags.append({'analysis':name,**diag});contr.extend({'analysis':name,**r} for r in rows);coefs.extend({'analysis':name,**r} for r in coeff)
 for name,df,y,fam,ex,art in [specs[0],specs[5],specs[8]]:
  name=name.replace('_primary','_14day_clusters');diagn,rs,cf=fit(df,y,fam,ex,art,block_days=14);diags.append({'analysis':name,**diagn});contr.extend({'analysis':name,**r} for r in rs);coefs.extend({'analysis':name,**r} for r in cf)
 diag=output(pd.DataFrame(diags),'model_diagnostics');contrast=output(pd.DataFrame(contr),'regression_contrasts');output(pd.DataFrame(coefs),'model_coefficients');primary=diag[diag.analysis.str.endswith('_primary')].copy();primary['holm_across_three_hypotheses']=holm(primary.p_omnibus);primary['decision']=np.where(primary.holm_across_three_hypotheses<.05,'reject null','do not reject null');output(primary,'hypothesis_tests')
 # Additional unadjusted tests are labelled as exploratory because articles may share sources/dates.
 groups=[c[c.year==y].tone.to_numpy() for y in YEARS];kw=stats.kruskal(*groups);chi=stats.chi2_contingency(pd.crosstab(c.year,c.digital_context_flag));explore=[dict(test='Kruskal-Wallis tone by year (unadjusted, exploratory)',statistic=kw.statistic,df=2,p_value=kw.pvalue,effect_name='epsilon_squared',effect=max(0,(kw.statistic-2)/(len(c)-3))),dict(test='Chi-square digital flag by year (unadjusted, exploratory)',statistic=chi.statistic,df=chi.dof,p_value=chi.pvalue,effect_name='Cramers_V',effect=np.sqrt(chi.statistic/len(c)))]
 output(pd.DataFrame(explore),'exploratory_tests');pair=[]
 for y,z in itertools.combinations(YEARS,2):
  x=c[c.year==y].tone.to_numpy();a=c[c.year==z].tone.to_numpy();test=stats.mannwhitneyu(a,x,alternative='two-sided');pair.append(dict(contrast=f'{z} vs {y}',U=test.statistic,p_value=test.pvalue,rank_biserial=2*test.statistic/(len(x)*len(a))-1))
 for r,p in zip(pair,holm([r['p_value'] for r in pair])):r['p_holm']=p
 output(pd.DataFrame(pair),'exploratory_tone_pairwise');return primary,contrast

def describe(d,c,matched,lookups):
 annual=[]
 for y in YEARS:
  z=d[d.year==y];a=z[z.md.isin(matched)];b=c[c.year==y];am=c[(c.year==y)&c.md.isin(matched)]
  annual.append(dict(year=y,days=len(z),complete_days=int(z.valid_coverage.sum()),batches_retrieved=int(z.batches_retrieved.sum()),batches_planned=int(z.batches_planned.sum()),raw_records=int(z.raw_records.sum()),eligible_url_days=int(z.eligible_unique_urls.sum()),core_articles=len(b),core_per_10000=10000*z.core_matches.sum()/z.eligible_unique_urls.sum(),matched_days=len(a),matched_eligible=int(a.eligible_unique_urls.sum()),matched_core=int(a.core_matches.sum()),matched_per_10000=10000*a.core_matches.sum()/a.eligible_unique_urls.sum(),digital_core=int(b.digital_context_flag.sum()),digital_percent=100*b.digital_context_flag.mean(),tone_mean=b.tone.mean(),tone_sd=b.tone.std(),tone_median=b.tone.median(),tone_q1=b.tone.quantile(.25),tone_q3=b.tone.quantile(.75),tone_min=b.tone.min(),tone_max=b.tone.max(),unique_source_domains=b.source_domain.nunique(),with_locations=int(b.countries_mentioned.notna().sum()),with_organisations=int(b.organisations.notna().sum()),matched_digital=int(am.digital_context_flag.sum())))
 annual=output(pd.DataFrame(annual),'descriptive_yearly');months=d.groupby(['year','month'],as_index=False).agg(days=('day','size'),eligible=('eligible_unique_urls','sum'),core=('core_matches','sum'),digital=('core_digital_context','sum'),retrieved=('batches_retrieved','sum'));months['core_per_10000']=10000*months.core/months.eligible;output(months,'descriptive_monthly');output(d[d.md.isin(matched)],'matched_complete_dates')
 sd=pd.read_csv(D/'source_day_coverage.csv');sg=sd.groupby('source_domain',as_index=False).agg(eligible=('eligible','sum'),core=('core','sum'),digital=('core_digital','sum'));sg['rate_per_10000']=10000*sg.core/sg.eligible;sg=sg.sort_values(['core','eligible'],ascending=False);output(sg,'source_coverage');src=sg[sg.core>0].copy();src['article_share']=src.core/src.core.sum();summary=dict(core_source_domains=int(len(src)),concentration_hhi=float(np.sum(src.article_share**2)),top10_share=float(src.head(10).article_share.sum()),single_match_domains=int((src.core==1).sum()),headline_norm_duplicates=int(c.duplicated(['year','headline_norm']).sum()));(O/'source_concentration.json').write_text(json.dumps(summary,indent=2))
 countries=c[['year','article_url','countries_mentioned']].dropna().assign(code=lambda x:x.countries_mentioned.str.split(';')).explode('code').drop_duplicates(['article_url','code']);countries=countries[countries.code.ne('')];countries['country']=countries.code.map(lookups).fillna(countries.code);count=countries.groupby(['code','country'],as_index=False).article_url.nunique().rename(columns={'article_url':'article_mentions'}).sort_values('article_mentions',ascending=False);count['pct_all_core']=100*count.article_mentions/len(c);output(count,'country_mentions');output(countries.groupby(['year','country','code'],as_index=False).article_url.nunique().rename(columns={'article_url':'article_mentions'}),'country_mentions_year')
 return annual,months,sg,count,summary

def topic_analysis(c):
 # remove selection vocabulary from titles, then normalise duplicate headlines within year.
 dd=c.sort_values(['day','article_url']).drop_duplicates(['year','headline_norm']).copy()
 stop=set(ENGLISH_STOP_WORDS)|{'misinformation','disinformation','fake','news','mis','dis','said','says','say','new','report','reports','reported'}
 vector=TfidfVectorizer(lowercase=True,stop_words=sorted(stop),min_df=3,max_df=.9,ngram_range=(1,2),sublinear_tf=True,token_pattern=r'(?u)\b[a-zA-Z][a-zA-Z]+\b');X=vector.fit_transform(dd.headline.fillna(''));terms=vector.get_feature_names_out();keep=np.asarray(X.getnnz(axis=1)>0);excluded=int((~keep).sum());dd=dd.iloc[np.flatnonzero(keep)].copy();X=X[keep]
 scores=np.asarray(X.mean(axis=0)).ravel();freq=np.asarray((X>0).sum(axis=0)).ravel();terms_df=pd.DataFrame({'term':terms,'mean_tfidf':scores,'document_frequency':freq}).sort_values('mean_tfidf',ascending=False);output(terms_df,'tfidf_terms')
 B=(X>0).astype(np.int32);co=(B.T@B).toarray();N=X.shape[0];freq2=np.diag(co)
 def coherence(H):
  vals=[]
  for row in H:
   top=np.argsort(row)[-8:];vals_topic=[]
   for i,j in itertools.combinations(top,2):
    joint=co[i,j]
    if joint==0:v=-1.
    else:
     pj=joint/N;v=math.log(pj/((freq2[i]/N)*(freq2[j]/N)))/(-math.log(pj)) if pj<1 else 0.
    vals_topic.append(v)
   vals.append(np.mean(vals_topic))
  return float(np.mean(vals))
 def unit(H):return H/np.maximum(np.linalg.norm(H,axis=1,keepdims=True),1e-12)
 evaluation=[];fits={}
 for k in range(3,9):
  rr=[]
  for seed in (1783,1784,1785,1786):
   with warnings.catch_warnings(record=True) as w:
    warnings.simplefilter('always',ConvergenceWarning);m=NMF(n_components=k,init='random',random_state=seed,max_iter=1000,tol=1e-4);W=m.fit_transform(X)
   rr.append((m,W,not any(issubclass(a.category,ConvergenceWarning) for a in w)))
  best=min(rr,key=lambda p:p[0].reconstruction_err_);mod,W,conv=best;H=mod.components_;Hn=unit(H);stability=[]
  for m,w,cv in rr:
   if m is mod:continue
   sim=Hn@unit(m.components_).T;i,j=linear_sum_assignment(-sim);stability.append(float(sim[i,j].mean()))
  assignments=W.argmax(axis=1);support=np.bincount(assignments,minlength=k)/len(assignments);row=dict(k=k,npmi=coherence(H),mean_matched_cosine=np.mean(stability),min_topic_share=float(support.min()),reconstruction_error=mod.reconstruction_err_,all_runs_converged=all(v[2] for v in rr),best_seed=mod.random_state,documents=N,vocabulary=len(terms));evaluation.append(row);fits[k]=(mod,W)
 ev=pd.DataFrame(evaluation);eligible=ev[(ev.min_topic_share>=.05)&(ev.mean_matched_cosine>=.60)&ev.all_runs_converged]
 if eligible.empty:eligible=ev[(ev.min_topic_share>=.05)&(ev.mean_matched_cosine>=.55)];rule='fallback: support >= 5%, stability >= 0.55; highest NPMI'
 else:rule='support >= 5%, stability >= 0.60, all converged; highest NPMI'
 if eligible.empty:eligible=ev;rule='no candidate met support/stability rule; highest stability, exploratory only';rank=eligible.sort_values(['mean_matched_cosine','npmi','k'],ascending=[False,False,True]);
 else:rank=eligible.sort_values(['npmi','mean_matched_cosine','k'],ascending=[False,False,True])
 k=int(rank.iloc[0].k);ev['selected']=ev.k==k;output(ev,'nmf_model_selection');mod,W=fits[k];H=mod.components_;labels={i:' / '.join(terms[np.argsort(H[i])[-3:][::-1]]) for i in range(k)}
 topic_terms=[]
 for i in range(k):
  for rank,idx in enumerate(np.argsort(H[i])[-12:][::-1],1):topic_terms.append(dict(topic=i+1,label=labels[i],rank=rank,term=terms[idx],weight=H[i,idx]))
 output(pd.DataFrame(topic_terms),'nmf_topic_terms');dd['topic']=W.argmax(axis=1)+1;dd['topic_label']=dd.topic.map({i+1:l for i,l in labels.items()});dd['topic_weight_share']=np.max(W,axis=1)/np.maximum(W.sum(axis=1),1e-12);output(dd[['year','day','article_url','headline','topic','topic_label','topic_weight_share']],'nmf_document_assignments');dist=pd.crosstab(dd.year,dd.topic).reindex(index=YEARS,columns=range(1,k+1),fill_value=0);dist.index.name='year';dist.reset_index().to_csv(O/'nmf_topic_counts_by_year.csv',index=False);percent=dist.div(dist.sum(axis=1),axis=0)*100;percent.index.name='year';percent.reset_index().to_csv(O/'nmf_topic_percent_by_year.csv',index=False);info={'input_core_articles':len(c),'unique_normalised_headlines_within_year':len(c.drop_duplicates(['year','headline_norm'])),'zero_vector_exclusions':excluded,'modelled_headlines':len(dd),'vocabulary_size':len(terms),'k_selected':k,'selection_rule':rule,'labels':{i+1:l for i,l in labels.items()}};(O/'nmf_info.json').write_text(json.dumps(info,indent=2));return terms_df,ev,dist,percent,info

def network_analysis(c,lookups):
 results={}
 for kind in ('themes','organisations'):
  country_names={v.lower().strip() for v in lookups.values()}
  docs=[]
  for v in c[kind].fillna(''):
   toks={x.strip() for x in v.split(';') if x.strip()}
   if kind=='themes':toks={x for x in toks if not x.startswith(('TAX_','WB_'))}
   else:toks={x.lower() for x in toks if x.lower() not in country_names}
   docs.append(toks)
  freq=collections.Counter(x for t in docs for x in t);nodes=[x for x,n in freq.most_common(12) if n>=5];edges=collections.Counter(p for doc in docs for p in itertools.combinations(sorted(doc&set(nodes)),2));e=[]
  for (a,b),n in edges.items():
   j=n/(freq[a]+freq[b]-n)
   if n>=5 and j>=.05:e.append(dict(node_a=a,node_b=b,co_mentions=n,jaccard=j))
  ef=pd.DataFrame(e).sort_values(['co_mentions','jaccard'],ascending=False);degree=collections.Counter();strength=collections.Counter()
  for _,r in ef.iterrows():degree.update([r.node_a,r.node_b]);strength[r.node_a]+=r.co_mentions;strength[r.node_b]+=r.co_mentions
  nf=pd.DataFrame([dict(node=x,article_mentions=freq[x],degree=degree[x],weighted_strength=strength[x]) for x in nodes]);nf=nf.sort_values(['weighted_strength','article_mentions'],ascending=False);output(ef,f'network_{kind}_edges');output(nf,f'network_{kind}_nodes');output(pd.DataFrame(freq.most_common(),columns=['node','article_mentions']),f'{kind}_frequency_all');results[kind]=(nf,ef)
 return results

def figures(annual,months,contrast,c,terms,ev,dist,percent,topic_info,country,source,net):
 ybase=np.arange(3);fig,ax=plt.subplots(figsize=(7.5,4.3));w=.34
 for vals,delta,label,color in [(annual.core_per_10000,-w/2,'All retrieved dates','#315D85'),(annual.matched_per_10000,w/2,'60 matched complete dates/year','#2D8477')]:
  b=ax.bar(ybase+delta,vals,w,label=label,color=color);ax.bar_label(b,fmt='%.2f',padding=3,fontsize=9)
 ax.set_xticks(ybase,YEARS);ax.set_ylabel('Core headline matches per 10,000 eligible URL-days');ax.set_ylim(0,max(annual.core_per_10000.max(),annual.matched_per_10000.max())*1.23);ax.set_title('Normalised media coverage by year');ax.legend(loc='upper left',frameon=False);save(fig,'Figure_4_1_normalised_coverage')
 fig,ax=plt.subplots(figsize=(7.5,4.2));
 for j,y in enumerate(YEARS):
  z=months[months.year==y];ax.plot(z.month,z.core_per_10000,'o-',color=COLORS[j],label=str(y),lw=2)
 ax.set_xticks([10,11,12],['October','November','December']);ax.set_ylabel('Matches per 10,000 eligible URL-days');ax.set_title('Monthly relative media coverage in the sampled periods');ax.legend(frameon=False,ncol=3);ax.grid(axis='y',alpha=.18);save(fig,'Figure_4_2_monthly_trend')
 fig,ax=plt.subplots(figsize=(8,4.3));a=contrast[contrast.analysis.isin(['H1_coverage_primary','H1_matched_dates'])].copy();a['label']=a.contrast+' — '+a.analysis.map({'H1_coverage_primary':'all dates','H1_matched_dates':'matched dates'});a=a.sort_values(['contrast','analysis'],ascending=[True,False]);pos=np.arange(len(a));ax.errorbar(a.estimate,pos,xerr=[a.estimate-a.ci_low,a.ci_high-a.estimate],fmt='o',color='#315D85',ecolor='#738da8',capsize=3);ax.axvline(1,color='gray',ls='--');ax.set_yticks(pos,a.label);ax.invert_yaxis();ax.set_xlabel('Adjusted incidence rate ratio (95% cluster-robust CI)');ax.set_title('Year contrasts: normalised media coverage');save(fig,'Figure_4_3_rate_ratio_sensitivity')
 fig,ax=plt.subplots(figsize=(7.2,4.2));data=[c[c.year==y].tone for y in YEARS];bp=ax.boxplot(data,patch_artist=True,showfliers=True,medianprops={'color':'black','linewidth':1.8},flierprops={'markersize':2.5,'alpha':.5});
 for box,col in zip(bp['boxes'],COLORS):box.set_facecolor(col);box.set_alpha(.65)
 ax.set_xticks([1,2,3],[f'{y}\nn={len(x)}' for y,x in zip(YEARS,data)]);ax.axhline(0,color='gray',lw=.8,ls='--');ax.set_ylabel('GDELT document tone score');ax.set_title('Distribution of document tone by year');save(fig,'Figure_4_4_tone_boxplot')
 fig,ax=plt.subplots(figsize=(7,4.0));bars=ax.bar([str(x) for x in YEARS],annual.digital_percent,color=COLORS);ax.bar_label(bars,labels=[f'{v:.1f}%\n({k}/{n})' for v,k,n in zip(annual.digital_percent,annual.digital_core,annual.core_articles)],padding=3);ax.set_ylim(0,100);ax.set_ylabel('Share of core candidates (%)');ax.set_title('Digital-context indicator among core articles');save(fig,'Figure_4_5_digital_context')
 fig,ax=plt.subplots(figsize=(7.3,5.0));t=terms.head(14).iloc[::-1];ax.barh(t.term,t.mean_tfidf,color='#315D85');ax.set_xlabel('Mean TF-IDF across modelled headlines');ax.set_title('Most prominent non-selection headline terms');save(fig,'Figure_4_6_tfidf_terms')
 fig,ax=plt.subplots(figsize=(8.4,4.5));bottom=np.zeros(3);palette=plt.get_cmap('tab10');
 for j,topic in enumerate(percent.columns):
  vals=percent[topic].to_numpy();ax.bar([str(y) for y in YEARS],vals,bottom=bottom,label=f'T{topic}: {topic_info["labels"][topic]}',color=palette(j));bottom+=vals
 ax.set_ylabel('Share of modelled headlines (%)');ax.set_ylim(0,100);ax.set_title('Exploratory NMF topic composition by year');ax.legend(loc='center left',bbox_to_anchor=(1.02,.5),frameon=False,fontsize=8);save(fig,'Figure_4_7_topic_composition')
 fig,ax=plt.subplots(figsize=(7.6,5.0));t=country.head(12).iloc[::-1];bars=ax.barh(t.country,t.article_mentions,color='#2D8477');ax.bar_label(bars,padding=3,fontsize=9);ax.set_xlim(0,t.article_mentions.max()*1.2);ax.set_xlabel('Core articles mentioning country (multiple places possible)');ax.set_title('Most frequently mentioned countries');save(fig,'Figure_4_8_country_mentions')
 # Network show top 20 weighted edges for legibility, with analytical edge list separately supplied.
 for j,(kind,(nodes,edges)) in enumerate(net.items(),9):
  nodes=nodes.sort_values('article_mentions',ascending=False);names=nodes.node.tolist();theta=np.linspace(np.pi/2,np.pi/2-2*np.pi,len(names),endpoint=False);coords={n:(np.cos(th),np.sin(th)) for n,th in zip(names,theta)};fig,ax=plt.subplots(figsize=(9,8));display=edges.head(20);mx=display.co_mentions.max()
  for _,e in display.iterrows():
   x,y=coords[e.node_a];a,b=coords[e.node_b];ax.plot([x,a],[y,b],color='#7b91a8',alpha=.25+.5*e.co_mentions/mx,lw=.7+3*e.co_mentions/mx,zorder=1)
  for _,r in nodes.iterrows():
   x,y=coords[r.node];ax.scatter(x,y,s=60+800*r.article_mentions/nodes.article_mentions.max(),color='#315D85',edgecolor='white',linewidth=1.2,zorder=2);label=r.node.replace('_',' ').title() if kind=='themes' else r.node.title();label=label.replace('Uspec Politics General1','Politics general').replace('Crisislex Crisislexrec','CrisisLex').replace('Epu Policy','EPU policy').replace('Media Msm','Mainstream media').replace('Media Social','Social media');label=label.replace('Youtube','YouTube').replace('Cnn','CNN')+f' ({int(r.article_mentions)})';ax.text(x*1.17,y*1.17,label,ha='left' if x>.2 else ('right' if x<-.2 else 'center'),va='center',fontsize=9)
  ax.set_xlim(-1.8,1.8);ax.set_ylim(-1.35,1.35);ax.axis('off');ax.set_title(f'GKG {kind} co-mention network',fontsize=13);ax.text(.5,.965,'Node size: article mentions | Edge width: co-mentions (20 strongest)',transform=ax.transAxes,ha='center',fontsize=9);save(fig,f'Figure_4_{j}_{kind}_network')
 fig,ax=plt.subplots(figsize=(7.5,4.3));t=source[source.core>0].head(12).iloc[::-1];bars=ax.barh(t.source_domain,t.core,color='#315D85');ax.bar_label(bars,padding=3,fontsize=9);ax.set_xlim(0,t.core.max()*1.2);ax.set_xlabel('Core articles in sampled coverage');ax.set_title('Media domains with the most core topic coverage');save(fig,'Figure_4_11_source_coverage')

def run():
 d=pd.read_csv(D/'daily_coverage.csv');c0=pd.read_csv(D/'unique_candidate_articles.csv');c=c0[c0.selection.eq('core')].copy();assert len(c)==1011 and c.article_url.nunique()==1011 and len(d)==276 and d.eligible_unique_urls.sum()==1524931 and len(c)==d.core_matches.sum();assert c.tone.notna().all() and c.digital_context_flag.sum()==695
 for df in (d,c):df['month']=pd.to_datetime(df.day).dt.month;df['md']=df.day.str[5:];
 c['headline_norm']=c.headline.str.lower().str.replace(r'[^\w\s]',' ',regex=True).str.replace(r'\s+',' ',regex=True).str.strip();matched=d.pivot(index='md',columns='year',values='valid_coverage').eq(1).all(axis=1);matched=matched[matched].index.tolist();assert len(matched)==60
 lookups={}
 for line in (ROOT/'data/fips_country_lookup.txt').read_text(encoding='utf-8').splitlines():
  if '\t' in line:
   k,v=line.split('\t',1);lookups[k.strip()]=v.strip()
 annual,months,source,country,source_info=describe(d,c,matched,lookups);primary,contrast=fit_models(d,c,matched);print('Primary inference\n',primary[['analysis','n','covariance','p_omnibus','holm_across_three_hypotheses','decision']].to_string(index=False),flush=True)
 terms,ev,dist,percent,topic_info=topic_analysis(c);print('NMF selection\n',ev.to_string(index=False),flush=True);net=network_analysis(c,lookups);figures(annual,months,contrast,c,terms,ev,dist,percent,topic_info,country,source,net)
 counts={'core_articles':len(c),'digital_context':int(c.digital_context_flag.sum()),'eligible_url_days':int(d.eligible_unique_urls.sum()),'sampled_days':len(d),'matched_dates_per_year':len(matched),'matched_daily_observations':int(d.md.isin(matched).sum()),'matched_article_observations':int(c.md.isin(matched).sum()),'core_distinct_headlines_within_year':int(c.drop_duplicates(['year','headline_norm']).shape[0]),'core_country_metadata':int(c.countries_mentioned.notna().sum()),'core_org_metadata':int(c.organisations.notna().sum()),'software':{'python':platform.python_version(),'pandas':pd.__version__,'numpy':np.__version__,'scipy':scipy.__version__,'scikit_learn':sklearn.__version__,'matplotlib':matplotlib.__version__}};(O/'analysis_summary.json').write_text(json.dumps(counts,indent=2));print('ANALYSIS SUMMARY\n',json.dumps(counts,indent=2),flush=True)
if __name__=='__main__':run()
