# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Mohammed A H Alsaedi
# ==============================================================================
# Script  : figure_scripts/make_figs_b.py
# Purpose : Draws article Figure 8 (specification ladder), Figure 10 (methylation-
#           expression coupling by region class) and Figure 11 (evidence profile of
#           PVT1 and VPS9D1-AS1) from the result tables.
# Params  : environment variables (optional)
#             MYC_FIG_INPUT       folder holding the input tables  (default: figure_inputs)
#             MYC_FIG_OUT         folder for the figure files      (default: article_figures)
#             MYC_VPS9D1AS1_XLSX  workbook for Figure 11A  (default: <MYC_FIG_INPUT>/VPS9D1-AS1_Complete_Analysis.xlsx)
# Inputs  : copy these files into MYC_FIG_INPUT:
#             from MYC_revised_pipeline_v2.R (results_v2/tables/):
#               specs_by_cancer.csv, specs_signature_threeway.csv,
#               signature_gene_status_by_spec.csv, DMR_expression_correlations_signature.csv,
#               DMR_expression_by_region_class.csv, DMR_threshold_sensitivity.csv
#             from 07_final_genes_promoter_and_coexpression.R
#             (results_v2/final_two_genes_extraction/):
#               BOTH_DMR_coupling.csv, BOTH_exact_promoter_check.csv, BOTH_DE_summary.csv
#             Figure 11A: per-tumour TMM log2-CPM of PVT1 and VPS9D1-AS1 by MYC group,
#               read from sheet Sample_Level_Data of VPS9D1-AS1_Complete_Analysis.xlsx;
#               this workbook is not produced by a script in this release.
#           Values written into the script, copied from the console output of
#           06_final_genes_PVT1_VPS9D1AS1_downstream.R (marked "Script 06" below): the
#           specifications in which VPS9D1-AS1 is a three-way candidate (Figure 8C),
#           copy-number gain percentages by MYC group (Figure 11D, left) and
#           DMR-threshold retention counts (Figure 11E; cross-checked at the end
#           against DMR_threshold_sensitivity.csv).
# Outputs : <MYC_FIG_OUT>/Figure8_specification_ladder, Figure10_coupling_by_region_class,
#           Figure11_evidence_profile (.png at 300 dpi and .pdf)
# Notes   : Python 3 with numpy, pandas, openpyxl and matplotlib (the article figures
#           were drawn with matplotlib 3.11.2). Point jitter in Figure 11A uses a fixed
#           seed (numpy default_rng(1)). Only the path settings and this header differ
#           from the script as run for the article.
# ==============================================================================
import os, numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
P=os.path.join(os.environ.get('MYC_FIG_INPUT','figure_inputs'),''); OUT=os.path.join(os.environ.get('MYC_FIG_OUT','article_figures'),''); os.makedirs(OUT,exist_ok=True)
XL=os.environ.get('MYC_VPS9D1AS1_XLSX',P+'VPS9D1-AS1_Complete_Analysis.xlsx')
COL={'BRCA':'#E41A1C','LIHC':'#33A02C','COAD':'#1F78B4'}; GC={'PVT1':'#7B3294','VPS9D1-AS1':'#E66101'}
C3=['BRCA','LIHC','COAD']
def save(fig,name):
    fig.savefig(OUT+name+'.png',dpi=300,bbox_inches='tight'); fig.savefig(OUT+name+'.pdf',bbox_inches='tight'); plt.close(fig)

# ---------------- Figure 8
sc=pd.read_csv(P+'specs_by_cancer.csv'); th=pd.read_csv(P+'specs_signature_threeway.csv'); gs=pd.read_csv(P+'signature_gene_status_by_spec.csv')
specs=list(th.spec)
vps_specs={'L1_voom','L2_purity','L3_methQC','P_CNadj','P_primary','S_PC1','S_impute20','S_noAdj','S_noProlif','S_prolifOnly','S_ssGSEA'}  # Script 06 [01]
cand=gs.groupby(['spec','gene']).candidate.sum().unstack()
fig=plt.figure(figsize=(12,10.5)); gsp=fig.add_gridspec(3,1,height_ratios=[1.15,1,0.62],hspace=0.55)
ax=fig.add_subplot(gsp[0]); w=0.26; x=np.arange(len(specs))
for k,c in enumerate(C3):
    v=[int(sc[(sc.spec==s)&(sc.cancer==c)].candidates.iloc[0]) for s in specs]
    ax.bar(x+(k-1)*w,np.maximum(v,0.8),w,color=COL[c],label=c)
    for xi,vi in zip(x,v):
        if vi==0: ax.text(xi+(k-1)*w,1.0,'0',ha='center',fontsize=6)
ax.set_yscale('log'); ax.set_xticks(x); ax.set_xticklabels(specs,rotation=40,ha='right'); ax.set_ylabel('candidate genes per cohort (log scale)'); ax.legend(frameon=False,ncol=3,loc='upper right'); ax.set_title('A  Candidates (up-regulated and DMR-proximal) per cohort',loc='left',fontweight='bold')
ax=fig.add_subplot(gsp[1]); a=th.three_way_n.values; b=th.retained_of_15.values
ax.bar(x-0.2,a,0.4,color='#9ECAE1',label='genes shared by all three cohorts'); ax.bar(x+0.2,b,0.4,color='#08519C',label='of which among the original 15')
for xi,ai,bi in zip(x,a,b): ax.text(xi-0.2,ai+0.4,str(ai),ha='center',fontsize=7.5); ax.text(xi+0.2,bi+0.4,str(bi),ha='center',fontsize=7.5)
ax.set_xticks(x); ax.set_xticklabels(specs,rotation=40,ha='right'); ax.set_ylabel('three-way genes'); ax.legend(frameon=False); ax.set_title('B  Three-way intersection across specifications',loc='left',fontweight='bold')
ax=fig.add_subplot(gsp[2]); rows=['PVT1','VPS9D1-AS1','MYC']
for i,g in enumerate(rows):
    for j,s in enumerate(specs):
        if g=='VPS9D1-AS1':
            if s in vps_specs: ax.scatter(j,i,s=95,color=GC['VPS9D1-AS1'])
            else: ax.scatter(j,i,s=95,facecolor='white',edgecolor='#999',lw=0.8)
        else:
            n=cand.loc[s,g]; ax.scatter(j,i,s=95,color=('#444' if n==3 else 'white'),edgecolor='#444',lw=0.8)
            if 0<n<3: ax.text(j,i,int(n),ha='center',va='center',fontsize=6.5)
ax.set_yticks(range(3)); ax.set_yticklabels(rows); ax.set_xticks(x); ax.set_xticklabels(specs,rotation=40,ha='right'); ax.invert_yaxis(); ax.set_xlim(-0.6,len(specs)-0.4)
ax.set_title('C  Candidate in all three cohorts (filled); open circle, fewer than three cohorts (number of cohorts shown for PVT1 where not zero)',loc='left',fontweight='bold',fontsize=9)
save(fig,'Figure8_specification_ladder')

# ---------------- Figure 10
d=pd.read_csv(P+'DMR_expression_correlations_signature.csv')[['cancer','symbol','region_class','rho_adj_prolif_purity','q_adj']]
b=pd.read_csv(P+'BOTH_DMR_coupling.csv'); b=b[b.symbol=='VPS9D1-AS1'][['cancer','symbol','region_class','rho_adj_prolif_purity','q_adj']]
d=pd.concat([d,b]); genes=sorted(d.symbol.unique(),key=lambda g:(g!='PVT1',g!='VPS9D1-AS1',g))
mk={'promoter':'o','gene_body':'s','flank':'^'}
fig,(ax,ax2)=plt.subplots(1,2,figsize=(12,5.4),gridspec_kw={'width_ratios':[2.1,1]})
for _,r in d.iterrows():
    y=genes.index(r.symbol)+{'BRCA':-0.22,'LIHC':0,'COAD':0.22}[r.cancer]
    ax.scatter(r.rho_adj_prolif_purity,y,marker=mk[r.region_class],s=48,facecolor=(COL[r.cancer] if r.q_adj<0.05 else 'white'),edgecolor=COL[r.cancer],lw=1.2)
ax.axvline(0,color='#888',lw=0.8); ax.set_yticks(range(len(genes))); ax.set_yticklabels(genes); ax.invert_yaxis()
for t in ax.get_yticklabels():
    if t.get_text() in GC: t.set_fontweight('bold')
ax.set_xlabel('partial Spearman rho: DMR methylation vs expression\n(adjusted for proliferation and purity; all matched tumours)'); ax.set_title('A  Signature-gene and VPS9D1-AS1 DMRs',loc='left',fontweight='bold')
h=[Line2D([],[],marker=m,ls='',color='k',mfc='none',label=k.replace('_',' ')) for k,m in mk.items()]+[Line2D([],[],marker='o',ls='',color=COL[c],label=c) for c in C3]+[Line2D([],[],marker='o',ls='',color='k',label='filled: BH q < 0.05'),Line2D([],[],marker='o',ls='',color='k',mfc='white',label='open: q >= 0.05')]
ax.legend(handles=h,frameon=False,fontsize=7.5,loc='lower left',ncol=2)
rc=pd.read_csv(P+'DMR_expression_by_region_class.csv'); classes=['promoter','gene_body','flank']; wd=0.26
for k,c in enumerate(C3):
    v=[rc[(rc.cancer==c)&(rc.region_class==cl)].median_rho_adj.iloc[0] for cl in classes]; ax2.bar(np.arange(3)+(k-1)*wd,v,wd,color=COL[c],label=c)
ax2.axhline(0,color='#888',lw=0.8); ax2.set_xticks(range(3)); ax2.set_xticklabels(['promoter','gene body','flank\n(<= 10 kb)']); ax2.set_ylabel('median partial rho (all DMR-gene pairs)'); ax2.legend(frameon=False); ax2.set_title('B  By region class',loc='left',fontweight='bold')
fig.tight_layout(); save(fig,'Figure10_coupling_by_region_class')

# ---------------- Figure 11
xl=pd.read_excel(XL,sheet_name='Sample_Level_Data',header=3); xl=xl[xl.Cohort.isin(C3)]
pe=pd.read_csv(P+'BOTH_exact_promoter_check.csv'); cp=pd.read_csv(P+'BOTH_DMR_coupling.csv'); de=pd.read_csv(P+'BOTH_DE_summary.csv')
CN={('PVT1','BRCA'):(55.90,73.82),('PVT1','LIHC'):(50.00,79.35),('PVT1','COAD'):(48.65,91.89),('VPS9D1-AS1','BRCA'):(19.51,21.31),('VPS9D1-AS1','LIHC'):(24.05,24.39),('VPS9D1-AS1','COAD'):(41.30,50.91)}  # Script 06 [04]
fig=plt.figure(figsize=(15,10.5)); G=fig.add_gridspec(2,6,hspace=0.5,wspace=0.9)
sub=G[0,0:4].subgridspec(1,3,wspace=0.28)
for i,c in enumerate(C3):
    ax=fig.add_subplot(sub[i]); dd=xl[xl.Cohort==c]; pos=[0,1,2.6,3.6]; k=0
    for g in ['PVT1','VPS9D1-AS1']:
        for grp,colr in [('MYC-low','#5B9BD5'),('MYC-high','#D9534F')]:
            v=dd[dd.MYC_Group==grp][g].astype(float).values
            ax.boxplot(v,positions=[pos[k]],widths=0.7,patch_artist=True,showfliers=False,medianprops=dict(color='k'),boxprops=dict(facecolor=colr,alpha=0.75),whiskerprops=dict(color='#444'),capprops=dict(color='#444'))
            ax.scatter(pos[k]+np.random.default_rng(1).normal(0,0.09,len(v)),v,s=3,color=colr,alpha=0.35,lw=0); k+=1
    ax.set_xticks([0.5,3.1]); ax.set_xticklabels(['PVT1','VPS9D1-AS1'],style='italic'); ax.axhline(0,ls='--',lw=0.6,color='#999'); ax.set_title(f'{c} ({len(dd)//2} / {len(dd)//2})',color=COL[c],fontweight='bold',fontsize=10)
    if i==0: ax.set_ylabel('TMM log2-CPM'); ax.legend(handles=[Line2D([],[],marker='s',ls='',color='#5B9BD5',label='MYC-low'),Line2D([],[],marker='s',ls='',color='#D9534F',label='MYC-high')],frameon=False,fontsize=7.5,loc='upper left')
fig.text(0.115,0.905,'A',fontsize=15,fontweight='bold')
ax=fig.add_subplot(G[0,4:6]); xs=[]
for gi,g in enumerate(['PVT1','VPS9D1-AS1']):
    for ci,c in enumerate(C3):
        r=pe[(pe.gene==g)&(pe.cancer==c)].iloc[0]; x=gi*4+ci; ax.plot([x,x],[r.median_beta_hi,r.median_beta_low],color='#888',lw=1.5)
        ax.scatter(x,r.median_beta_low,color='#5B9BD5',s=55,zorder=3); ax.scatter(x,r.median_beta_hi,color='#D9534F',s=55,zorder=3); xs.append((x,c))
ax.set_xticks([x for x,_ in xs]); ax.set_xticklabels([c for _,c in xs],rotation=45,ha='right',fontsize=8)
ax.text(1,0.82,'PVT1 (3 CpGs)',ha='center',style='italic'); ax.text(5,0.82,'VPS9D1-AS1 (4 CpGs)',ha='center',style='italic')
ax.set_ylim(0,0.9); ax.set_ylabel('median promoter beta'); ax.annotate('COAD MYC-low\nalready at 0.135\n(methylation floor)',xy=(6,0.1352),xytext=(5.6,0.36),fontsize=7.5,ha='center',arrowprops=dict(arrowstyle='->',color='#444'))
ax.legend(handles=[Line2D([],[],marker='o',ls='',color='#5B9BD5',label='MYC-low'),Line2D([],[],marker='o',ls='',color='#D9534F',label='MYC-high')],frameon=False,fontsize=7.5,loc='upper right',bbox_to_anchor=(1.0,0.86))
ax.set_title('Exact TSS promoter probes',fontsize=9)
fig.text(0.69,0.905,'B',fontsize=15,fontweight='bold')
ax=fig.add_subplot(G[1,0:2]); adj=['rho_adj_prolif_purity','rho_adj_prolif_purity_MYC','rho_adj_CN']
for _,r in cp.iterrows():
    if r.symbol=='PVT1' and r.dmr_id==4400: continue
    if r.symbol not in ('PVT1','VPS9D1-AS1'): continue
    colr=COL[r.cancer]; ls='-' if r.symbol=='PVT1' else '--'; mkr='o' if r.symbol=='PVT1' else ('s' if r.region_class=='promoter' else 'D')
    ax.plot(range(3),[r[a] for a in adj],ls=ls,color=colr,marker=mkr,mfc=(colr if r.region_class=='promoter' else 'white'),lw=1.4,ms=6)
ax.axhline(0,color='#888',lw=0.8); ax.set_xticks(range(3)); ax.set_xticklabels(['prolif. +\npurity','+ MYC\nexpression','+ copy\nnumber']); ax.set_ylabel('partial Spearman rho\n(DMR methylation vs expression)')
ax.legend(handles=[Line2D([],[],ls='-',marker='o',color='k',label='PVT1 promoter DMR'),Line2D([],[],ls='--',marker='s',color='k',label='VPS9D1-AS1 promoter DMR'),Line2D([],[],ls='--',marker='D',mfc='white',color='k',label='VPS9D1-AS1 COAD flank DMR')]+[Line2D([],[],marker='o',ls='',color=COL[c],label=c) for c in C3],frameon=False,fontsize=7,loc='center left',bbox_to_anchor=(0.0,0.60))
fig.text(0.115,0.47,'C',fontsize=15,fontweight='bold')
sub=G[1,2:4].subgridspec(1,2,wspace=0.55); ax1=fig.add_subplot(sub[0]); ax2=fig.add_subplot(sub[1])
for gi,g in enumerate(['PVT1','VPS9D1-AS1']):
    for ci,c in enumerate(C3):
        lo,hi=CN[(g,c)]; x=gi*4+ci; ax1.bar(x-0.17,lo,0.34,color='#D0D0D0',ec='k',lw=0.4); ax1.bar(x+0.17,hi,0.34,color='#4D4D4D',ec='k',lw=0.4)
ax1.set_xticks([0,1,2,4,5,6]); ax1.set_xticklabels(C3*2,rotation=45,ha='right',fontsize=8); ax1.set_ylim(0,118); ax1.set_ylabel('tumours with copy number >= 3 (%)'); ax1.set_title('Gain by MYC group',fontsize=9)
ax1.legend(handles=[plt.Rectangle((0,0),1,1,fc='#D0D0D0',ec='k',label='MYC-low'),plt.Rectangle((0,0),1,1,fc='#4D4D4D',ec='k',label='MYC-high')],frameon=False,fontsize=7.5,loc='upper left',ncol=1)
for gi,g in enumerate(['PVT1','VPS9D1-AS1']):
    for ci,c in enumerate(C3):
        pr=de[(de.gene==g)&(de.cancer==c)&(de.spec=='P_primary')].logFC.iloc[0]; cn=de[(de.gene==g)&(de.cancer==c)&(de.spec=='P_CNadj')].logFC.iloc[0]; x=gi*4+ci
        ax2.bar(x-0.17,pr,0.34,color='#4D4D4D',ec='k',lw=0.4); ax2.bar(x+0.17,cn,0.34,color='#F4A582',ec='k',lw=0.4)
ax2.axhline(0.5,ls='--',color='red',lw=1); ax2.set_xticks([0,1,2,4,5,6]); ax2.set_xticklabels(C3*2,rotation=45,ha='right',fontsize=8); ax2.set_ylim(0,2.5); ax2.set_ylabel('log2FC, MYC-high vs MYC-low'); ax2.set_title('Primary vs CN-adjusted',fontsize=9)
ax2.legend(handles=[plt.Rectangle((0,0),1,1,fc='#4D4D4D',ec='k',label='primary'),plt.Rectangle((0,0),1,1,fc='#F4A582',ec='k',label='CN-adjusted')],frameon=False,fontsize=7.5,loc='upper right',ncol=1)
for a in (ax1,ax2):
    a.text(1,-0.22,'PVT1',ha='center',style='italic',fontsize=8,transform=a.get_xaxis_transform()); a.text(5,-0.22,'VPS9D1-AS1',ha='center',style='italic',fontsize=8,transform=a.get_xaxis_transform())
fig.text(0.40,0.47,'D',fontsize=15,fontweight='bold')
ax=fig.add_subplot(G[1,4:6]); vals=[('PVT1',14,GC['PVT1']),('VPS9D1-AS1',14,GC['VPS9D1-AS1']),('MYC',5,'#AAAAAA')]  # Script 06 [02]; PVT1/MYC also DMR_threshold_sensitivity.csv
for i,(g,v,cl) in enumerate(vals): ax.barh(i,v,color=cl,ec='k',lw=0.5); ax.text(v+0.3,i,str(v),va='center',fontsize=9)
ax.set_yticks(range(3)); ax.set_yticklabels([g for g,_,_ in vals],style='italic'); ax.invert_yaxis(); ax.set_xlim(0,30); ax.set_xlabel('threshold combinations retaining the gene (of 30)')
fig.text(0.69,0.47,'E',fontsize=15,fontweight='bold')
save(fig,'Figure11_evidence_profile')
# cross-check retention counts from the table
t=pd.read_csv(P+'DMR_threshold_sensitivity.csv'); r=t.retained.fillna('')
print('table check PVT1',r.str.contains('PVT1').sum(),'MYC',r.str.contains(r'\bMYC\b').sum())
