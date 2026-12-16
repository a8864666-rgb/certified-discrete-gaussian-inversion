"""Publication-style plots of synthetic checks; no measured data are implied."""
from pathlib import Path
from fractions import Fraction as Q
import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from flint import arb,ctx
ctx.prec=256
ROOT=Path(__file__).resolve().parents[1]
def val(s):return float(arb(s).mid())
def main():
    kinetic=json.loads((ROOT/'results/kinetic.json').read_text())['cases']
    row=next(r for r in kinetic if r['r']=='1/3' and r['h']==13)
    traj=row['finite_grid_certificate']['trajectories'];d=Q(row['delta'])
    H0=arb(traj[0]['entropy'])
    omega=[float(Q(t['omega'])) for t in traj]
    gain=[float(((arb(t['entropy'])-H0)/arb(str(d))).mid()) for t in traj]
    charge=json.loads((ROOT/'results/charge.json').read_text())['cases']
    selected=[r for r in charge if r['true_eta']=='0' and r['scenario']=='dimensionless sweep']
    physical=[r for r in charge if r['scenario'].startswith('published model scale')]
    with plt.rc_context({'font.size':10,'axes.spines.top':False,'axes.spines.right':False}):
        fig,axs=plt.subplots(1,2,figsize=(10,3.7),layout='constrained')
        axs[0].plot(omega,gain,'o-',color='#166c66',lw=1.8)
        axs[0].set(xlabel=r'Relaxation fraction $\omega$',ylabel=r'$(S(p_\omega)-S(p_0))/\delta$',
                   title='(a) Certified finite-grid collision kernel')
        axs[0].text(.03,.94,r'$r=1/3,\ \delta=2^{-13}$',transform=axs[0].transAxes,va='top')
        axs[0].grid(alpha=.2)
        axs[1].semilogy([float(Q(r['true_m'])) for r in selected],[r['iid_N95_midpoint'] for r in selected],
                       'o-',color='#5a58ad',label='Dimensionless model sweep')
        axs[1].scatter([float(Q(r['true_m'])) for r in physical],[r['iid_N95_midpoint'] for r in physical],
                       marker='s',s=60,color='#be6234',label='Published simulation scales',zorder=4)
        axs[1].set(xlabel=r'$m=E_C/(k_BT)$',ylabel=r'$N_{95}$: independent charge draws',
                   title='(b) Rare-state observation burden')
        axs[1].grid(alpha=.2);axs[1].legend(fontsize=8,loc='upper left')
        fig.savefig(ROOT/'manuscript/application_checks.pdf')
        fig.savefig(ROOT/'manuscript/application_checks.png',dpi=180)
    print('Application figures written.',flush=True)
if __name__=='__main__':main()
