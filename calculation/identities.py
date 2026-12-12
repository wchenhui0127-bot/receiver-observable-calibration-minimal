"""Independent empirical radius and worst-coverage identities."""
import numpy as np
import pandas as pd


def p2(mass):
    out=[]
    keys=['seed','policy','profile']
    if mass.duplicated(keys+['group']).any():
        raise ValueError('Repeated group mass')
    for (fit,policy,profile),g in mass.groupby(keys):
        if len(g)!={'Count only':3,'Count and age':4}[policy]:
            raise ValueError('Missing group, including groups with zero test mass')
        matched=float(g.gap @ g.source_mass_m)
        if abs(matched)>2e-11 or g.direct_difference_m.nunique()!=1:
            raise ValueError('Source or direct radius invariant failed')
        rhs=float(g.gap @ (g.test_mass_m-g.source_mass_m))
        direct=g.direct_difference_m.iloc[0]
        out.append(dict(seed=fit,policy=policy,profile=profile,source_balance_m=matched,
                        mass_identity_m=rhs,direct_m=direct,error_m=abs(rhs-direct)))
    result=pd.DataFrame(out)
    np.testing.assert_allclose(result.mass_identity_m,result.direct_m,rtol=0,atol=2e-11)
    return result


def p3(cells):
    # Compare both rules at exactly the same site, seed and replay indices.
    t=cells.loc[cells.scale==1].pivot(index=['intersection','seed','profile'],
                                     columns='policy',values='coverage')
    expected={'d000','d300','d200_drop50','d1000','d300_half','d300_blackout'}
    if (t.isna().any().any() or set(t.index.get_level_values('profile'))!=expected
        or set(t.columns)!={'Pooled','Count only','Count and age'}
        or len(t)!=6*t.index.get_level_values('intersection').nunique()*t.index.get_level_values('seed').nunique()):
        raise ValueError('Incomplete replay panel')
    c=t.groupby(level=['intersection','profile']).mean().groupby(level='profile').mean()
    base=c['Pooled']
    rows=[]
    for policy in ['Count only','Count and age']:
        margin=base-base.min()
        change=c[policy]-base
        rhs=(margin+change).min()
        direct=c[policy].min()-base.min()
        np.testing.assert_allclose(rhs,direct,atol=2e-12,rtol=0)
        for replay in c.index:
            rows.append(dict(profile=replay,policy=policy,pooled_margin=margin[replay],
                        paired_change=change[replay],minimum_gain=rhs,direct_gain=direct,
                        limiting_replay=c[policy].idxmin(),error=abs(rhs-direct)))
    return pd.DataFrame(rows)
