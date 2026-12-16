"""Screen a published empirical example instead of forcing it into the theorem.
Frequencies transcribed from Hessen (2025), Table 1, DOI 10.1016/j.jspi.2024.106243.
"""
from fractions import Fraction as Q
from pathlib import Path
import json,csv

def main():
    counts=[1,1,3,9,18,59,67,91,144,149,
            192,192,192,201,204,217,181,184,170,201,
            147,163,147,140,147,126,113,100,106,107,
            91,83,73,72,75,50,37,38,23,15]
    N=sum(counts);assert N==4329
    mean=sum(Q(i)*n for i,n in enumerate(counts,1))/N
    second=sum(Q(i*i)*n for i,n in enumerate(counts,1))/N
    variance=second-mean**2;k=mean.numerator//mean.denominator;r=mean-k
    gap=variance-r*(1-r)
    assert gap>Q(1,8192)
    out={'source':'Hessen (2025), Table 1','doi':'10.1016/j.jspi.2024.106243',
         'sample_size':N,'mean':str(mean),'variance':str(variance),'integer_shift':k,
         'fractional_mean':str(r),'variance_gap_after_shift':str(gap),
         'gap_decimal':float(gap),'within_certified_region':False,
         'conclusion':'Not a valid near-boundary application; no fit or conditional subset selection is used.'}
    root=Path(__file__).resolve().parents[1]
    (root/'results/empirical_screen.json').write_text(json.dumps(out,indent=2))
    with (root/'results/Hessen_ACT_transcribed.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['score','frequency']);w.writerows(enumerate(counts,1))
    print(json.dumps(out,indent=2),flush=True)
if __name__=='__main__':main()
