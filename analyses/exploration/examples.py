"""Additional post hoc illustrations from frozen rows. No parameter updates."""
from compare import *
def illustrations(df):
    g=df[(df.rmse<=5)&df.max5&(df.id!='BASE')]
    weak=g[(g[D[0]]<0)&(g[D[1]]>0)&(g[D[2]]>0)&g.peak]
    same=g[g['rank']&(g[D[1]].round(2)==round(observed()[2][1],2))]
    keys={'middle':same.nsmallest(1,'loss').id.iloc[0],
          'primacy':weak.nsmallest(1,'effect_RMSE').id.iloc[0],
          'primacy_middle':weak.iloc[(weak[D[1]]-observed()[2][1]).abs().argmin()].id,
          'primacy_accuracy':weak.nsmallest(1,'double_RMSE').id.iloc[0]}
    return keys
if __name__=='__main__':
    df=pd.read_csv('candidates.csv',float_precision='round_trip')
    k=illustrations(df)
    print(k)
    ids=['BASE',*json.load(open('picks.json')).values(),*k.values()]
    df[df.id.isin(ids)].to_csv('comparisons.csv',index=False)
    json.dump(k,open('examples.json','w'),indent=2)
