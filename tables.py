"""Reconstruct and format the two manuscript tables."""
import numpy as np
import pandas as pd
from . import statistics as original


def tables(rot,source):
    cells=pd.read_csv(source/rot/'frontier_cells.csv').query('scale == 1')
    sites=cells.intersection.nunique()
    draws=np.random.default_rng(20261128).integers(sites,size=(original.BOOTSTRAPS,sites))
    one,two=[],[]
    for policy in original.POLICIES:
        part=cells.loc[cells.policy==policy]
        by_site=part.pivot_table(index='intersection',columns='profile',values='coverage')
        per_replay=by_site.mean()
        low,high=np.quantile(by_site.to_numpy()[draws].mean(axis=1).min(axis=1),[.025,.975])
        one.append(dict(rotation=rot,policy=policy,limiting_profile=per_replay.idxmin(),
                        worst_coverage=per_replay.min(),site_ci_low=low,site_ci_high=high,
                        mean_coverage=per_replay.mean(),test_radius_m=part.radius_m.mean(),
                        source_radius_m=part.source_radius_m.mean()))
    rng=np.random.default_rng(8027)
    # The historical stream first resampled three endpoint contrasts, using sorted sites.
    endpoints=pd.read_csv(source/rot/'endpoint_site_effects.csv').sort_values('intersection')
    for name in ('delay','partial','blackout'):
        original.site_statistics(endpoints[name],rng)
    paired=cells.pivot(index=['profile','intersection','seed'],columns='policy',values='coverage')
    for key,replay,exposed,control in original.CONTRASTS:
        row=paired.loc[replay]
        effects=(row[exposed]-row[control]).groupby(level='intersection').mean()
        two.append(dict(rotation=rot,contrast=key,**original.site_statistics(effects,rng)))
    for row,adjusted in zip(two,original.holm([x['p_raw'] for x in two])):
        row['p_holm']=adjusted
    return one,two


def render_main(one,two):
    profiles={'d300_half':'3-track cap','d300_blackout':'Blackout','d000':'0 ms','d300':'300 ms','d200_drop50':'200 ms + loss','d1000':'1 s'}
    labels={'blackout_count':'Blackout: count minus pooled','aged_split':'1 s: count + age minus count'}
    letters=[]
    for i in one.itertuples():
        letters.append(f'{i.rotation} & {i.policy} & {profiles[i.limiting_profile]} & {100*i.worst_coverage:.1f} & '
                       f'[{100*i.site_ci_low:.1f}, {100*i.site_ci_high:.1f}] & {100*i.mean_coverage:.1f} & {i.test_radius_m:.3f} '+r'\\')
    lines=[]
    for i in two.itertuples():
        lines.append(f'{i.rotation} & {labels[i.contrast]} & {100*i.delta:+.1f} & [{100*i.lo:+.1f}, {100*i.hi:+.1f}] & '
                     f'{i.p_raw:g} & {i.p_holm:g} '+r'\\')
    return '\n'.join(letters),'\n'.join(lines)


def compare_csv(frame,reference,keys,tolerance=2e-10):
    import numpy as np
    import pandas as pd
    a=frame.set_index(keys).sort_index()
    b=pd.read_csv(reference).set_index(keys).sort_index()
    if not a.index.is_unique or not a.index.equals(b.index) or set(a)!=set(b):
        raise ValueError('Schema or row keys differ for '+reference.name)
    diffs={}
    for col in b:
        if pd.api.types.is_numeric_dtype(b[col]):
            np.testing.assert_allclose(a[col],b[col],atol=tolerance,rtol=0,equal_nan=True,err_msg=col)
            diffs[col]=float((a[col]-b[col]).abs().max(skipna=True)) if a[col].notna().any() else 0.0
        elif not a[col].fillna('').astype(str).equals(b[col].fillna('').astype(str)):
            raise ValueError('Label mismatch in '+reference.name+' / '+col)
    return max(diffs.values(),default=0.0)
