"""Zero-gap comparison using only the archived full-precision fit."""
from pathlib import Path
import json,csv
from predict import predict,PAIRS,BASE
import crosscheck
def compare():
    pred,diag=predict()
    check=crosscheck.predict(diag['theta'])
    assert len(pred)==6 and set(pred)==set(check)
    diag['independent_integration_max_probability_difference']=max(abs(pred[k]-check[k]) for k in pred)
    assert diag['independent_integration_max_probability_difference']<1e-9
    # Figure 3 data enter only after computing and verifying the six fixed predictions.
    with open(BASE/'kiani_fig3.csv') as f:
        data={(float(r['first_pct']),float(r['second_pct'])):float(r['correct_pct']) for r in csv.DictReader(f)}
    assert set(pred)==set(data)
    with open(BASE/'ordered_accuracy.csv','w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['first_coherence_pct','second_coherence_pct','order','model_0ms_pct','observed_pooled_gaps_pct'])
        for a,b in PAIRS:
            for i,j in [(a,b),(b,a)]:
                w.writerow([i,j,'WS' if i<j else 'SW',100*pred[i,j],data[i,j]])
    with open(BASE/'pair_comparison.csv','w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['weak_pct','strong_pct','model_WS_pct','model_SW_pct','model_delta_pp','observed_WS_pct','observed_SW_pct','observed_delta_pp'])
        for a,b in PAIRS:
            w.writerow([a,b,100*pred[a,b],100*pred[b,a],100*(pred[a,b]-pred[b,a]),data[a,b],data[b,a],data[a,b]-data[b,a]])
    with open(BASE/'numerical_checks.json','w') as f:json.dump(diag,f,indent=2)
    print('Maximum independent probability difference',diag['independent_integration_max_probability_difference'])
    print((BASE/'pair_comparison.csv').read_text())
if __name__=='__main__':compare()
