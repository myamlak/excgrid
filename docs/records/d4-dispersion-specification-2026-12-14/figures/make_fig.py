import json,sys
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
el=json.load(open(sys.argv[1])); out=sys.argv[2]
sym="H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At".split()
Z=list(range(1,86)); fl=1e-10
g=lambda v:[max(el[f"{z}|{v}"],fl) for z in Z]
plt.rcParams.update({'font.size':8,'font.family':'serif'})
fig,ax=plt.subplots(figsize=(7.0,2.7))
ser=[('ablate-cap','cap reverted','#4477AA','o',10),('ablate-counts','binning column reverted','#EE6677','s',22),
     ('ablate-clip','zero clip reverted','#228833','^',22),('ablate-xelement','secondary index reverted','#CCBB44','D',20),
     ('ablate-charge','secondary charge reverted','#AA3377','v',22),('ablate-precision','seven-decimal data','#66CCEE','x',14)]
for v,lab,c,m,s in ser: ax.scatter(Z,g(v),s=s,c=c,marker=m,label=lab,linewidths=0.8,zorder=2)
ax.plot(Z,g('fixed'),'k.-',lw=0.8,ms=4,label='released (all seven)',zorder=3)
ax.axhline(1e-6,ls=':',c='0.4',lw=0.8)
ax.set_yscale('log'); ax.set_ylim(5e-11,10); ax.set_xlim(0,86)
ax.set_xlabel('atomic number $Z$'); ax.set_ylabel('largest relative difference')
for z in (3,11,21,24,39,41,56,57,72,73): 
    y=max(max(el[f"{z}|{v}"] for v,*_ in ser),fl); ax.annotate(sym[z-1],(z,y),xytext=(0,4),textcoords='offset points',ha='center',fontsize=7)
ax.legend(ncol=4,fontsize=6.5,loc='upper center',bbox_to_anchor=(0.5,1.22),frameon=False)
fig.tight_layout(); fig.savefig(out,bbox_inches='tight')
