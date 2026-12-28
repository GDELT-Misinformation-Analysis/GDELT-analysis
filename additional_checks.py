"""Measurement and geographical sensitivity checks for GDELT data."""
import pandas as pd
import numpy as np
from analysis import D, O, fit, holm

def run():
    data = pd.read_csv(D / 'unique_candidate_articles.csv')
    c = data[data.selection.eq('core')].copy()
    c['headline_flag'] = c.digital_context_terms.notna().astype(int)
    c['theme_flag'] = c.digital_context_themes.notna().astype(int)
    c['theme_available'] = c.themes.notna()
    assert ((c.headline_flag | c.theme_flag) == c.digital_context_flag).all()
    rows = []
    for year, q in c.groupby('year'):
        both = q[q.theme_available]
        rows.append(dict(year=year,n=len(q),combined=q.digital_context_flag.sum(),
            headline_only_measure=q.headline_flag.sum(),theme_available=len(both),
            theme_positive=both.theme_flag.sum(),combined_complete=both.digital_context_flag.sum(),
            headline_component_only=((q.headline_flag==1)&(q.theme_flag==0)).sum(),
            theme_component_only=((q.headline_flag==0)&(q.theme_flag==1)).sum(),
            both_components=((q.headline_flag==1)&(q.theme_flag==1)).sum(),
            combined_pct=100*q.digital_context_flag.mean(),headline_pct=100*q.headline_flag.mean(),
            theme_complete_pct=100*both.theme_flag.mean(),combined_complete_pct=100*both.digital_context_flag.mean()))
    counts = pd.DataFrame(rows)
    counts.to_csv(O / 'digital_measurement_descriptives.csv', index=False)
    complete=c[c.theme_available].copy()
    specs=[('headline_terms_all',c,'headline_flag'),
           ('theme_codes_available',complete,'theme_flag'),
           ('combined_theme_available',complete,'digital_context_flag')]
    diags=[]; contrasts=[]
    for name, subset, var in specs:
        d, cs, _ = fit(subset,var,'logit',article=True)
        diags.append(dict(analysis=name,**d))
        contrasts.extend(dict(analysis=name,**r) for r in cs)
    diag=pd.DataFrame(diags)
    diag['holm_across_three_sensitivities']=holm(diag.p_omnibus)
    diag.to_csv(O/'digital_measurement_models.csv',index=False)
    pd.DataFrame(contrasts).to_csv(O/'digital_measurement_contrasts.csv',index=False)
    countries=pd.read_csv(O/'country_mentions_year.csv')
    top=pd.read_csv(O/'country_mentions.csv').head(5)
    loc=c.groupby('year').countries_mentioned.count()
    wide=countries[countries.code.isin(top.code)].copy()
    wide['location_available_n']=wide.year.map(loc)
    wide['share_of_location_available_pct']=100*wide.article_mentions/wide.location_available_n
    wide.to_csv(O/'country_top5_by_year_location_available.csv',index=False)
    print('Digital indicator comparison\n',counts.round(3).to_string(index=False))
    print('\nSensitivity models\n',diag[['analysis','n','covariance','wald_F','p_omnibus','holm_across_three_sensitivities']].to_string(index=False))
    print('\nCountry mentions among articles with location metadata\n',wide.round(2).to_string(index=False))
    assert counts.combined.sum()==695 and counts.theme_available.sum()==980
    assert counts.headline_component_only.sum()==27 and counts.theme_component_only.sum()==395 and counts.both_components.sum()==273

if __name__=='__main__':
    run()
