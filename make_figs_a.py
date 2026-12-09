# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Mohammed A H Alsaedi
# ==============================================================================
# Script  : figure_scripts/make_figs_a.py
# Purpose : Draws article Figure 1 (two-stage workflow) and Figure 3 (co-expression
#           heatmaps of the fifteen genes on TMM log2-CPM across all primary tumours).
# Params  : environment variables (optional)
#             MYC_FIG_INPUT  folder holding the inputs below      (default: figure_inputs)
#             MYC_FIG_OUT    folder for the figure files           (default: article_figures)
# Inputs  : Figure 1 is a schematic; its counts are written into the script and are
#           the values reported in the article (Sections 2.1, 3.2 and 3.7; Table 3).
#           Figure 3 reads the 15 x 15 Pearson correlation values from the TEXT layer
#           of the co-expression heatmap PDFs written by
#           04_enrichment_and_coexpression_revision.R, one per cohort, named
#           FigS10_coexpression_<cohort>.pdf in the run used for the article (the same
#           files are named coexpression_heatmap_SET15_<cohort>.pdf in this release).
#           The script opens them as UTF-8 text, so supply a plain-text extraction of
#           each PDF under that name; script 04 also writes the matrices as
#           coexpression_matrix_SET15_<cohort>.csv.
# Outputs : <MYC_FIG_OUT>/Figure1_workflow.(png|pdf), Figure3_coexpression.(png|pdf)
#           (300 dpi PNG); Figure 3 summary values are printed to the console.
# Notes   : Python 3 with numpy, pandas and matplotlib (the article figures were drawn
#           with matplotlib 3.11.2). No random steps. Only the path settings and this
#           header differ from the script as run for the article.
# ==============================================================================
import os, re, numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
FIG_IN=os.environ.get('MYC_FIG_INPUT','figure_inputs')
OUT=os.path.join(os.environ.get('MYC_FIG_OUT','article_figures'),''); os.makedirs(OUT,exist_ok=True)
COL={'BRCA':'#E41A1C','LIHC':'#33A02C','COAD':'#1F78B4'}

def box(ax,x,y,w,h,txt,fc,ec='#333',fs=8.6,bold=False):
    ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=0.004,rounding_size=0.012',fc=fc,ec=ec,lw=1.0))
    ax.text(x+w/2,y+h/2,txt,ha='center',va='center',fontsize=fs,fontweight='bold' if bold else 'normal',linespacing=1.3)
def arrow(ax,x1,y1,x2,y2):
    ax.add_patch(FancyArrowPatch((x1,y1),(x2,y2),arrowstyle='-|>',mutation_scale=11,lw=1.2,color='#333',shrinkA=0,shrinkB=0))
fig,ax=plt.subplots(figsize=(12,10)); ax.set_xlim(0,1); ax.set_ylim(0,1); ax.axis('off')
L,R,W=.025,.52,.455
box(ax,.025,.935,.95,.055,'TCGA BRCA, LIHC and COAD: matched RNA-seq and 450K methylation arrays\nMYC-high (top quartile) versus MYC-low (bottom quartile) primary tumours','#EDEDED',bold=True)
ax.text(L+W/2,.905,'STAGE 1: discovery screen',ha='center',fontsize=11,fontweight='bold',color='#08519C')
ax.text(R+W/2,.905,'STAGE 2: stringent refinement',ha='center',fontsize=11,fontweight='bold',color='#A50F15')
ys=[(.795,.09),(.64,.125),(.545,.065),(.425,.085),(.215,.15)]
s1=['Matched patients: 789 / 371 / 295\nStratified tumours: 396 / 186 / 148\n(MYC-high / MYC-low: 198/198, 93/93, 74/74)',
    'Baseline model: limma on log2(count + 1) with raw-count\nproliferation score; DMRcate, no effect-size filter\nUp-regulated genes: 6,500 / 5,905 / 3,561\nHypomethylated DMRs: 9,571 / 739 / 6,911',
    'Candidates (up-regulated and DMR-proximal)\nBRCA 2,588 | LIHC 366 | COAD 994',
    '15 genes shared by all three cohorts\nMYC, PVT1, CASC11, BOP1, SNHG17, BYSL, CHD7,\nMLLT10, FOXK1, SNHG16, SNORA71B, SLC7A1,\nZBTB10, PRKAR1B, FCHSD1',
    'Characterisation of the fifteen genes\nexpression (TMM/voom) | co-expression | enrichment\nsurvival | tumour-versus-normal | copy number\nDepMap CRISPR (ten protein-coding genes)']
s2=['Matched patients: 782 / 371 / 295\nStratified tumours: 392 / 186 / 148\n(MYC-high / MYC-low: 196/196, 93/93, 74/74)',
    'edgeR TMM, filterByExpr and limma-voom; z-scored\nproliferation score and CPE purity; 450K probe QC\nDMR filters: >= 3 CpGs, |mean delta-beta| >= 0.05,\nStouffer FDR < 0.05; promoter / gene-body / flank class',
    'P_primary candidates: 391 / 88 / 469\nP_CNadj candidates: 392 / 88 / 324',
    None,
    'Final-gene profile\nPVT1 (8q24.21) and VPS9D1-AS1 (16q24.3)\nexpression | promoter methylation | coupling | copy number\nsurvival | tumour-versus-normal | 30 DMR-threshold combinations']
f1=['#DEEBF7','#DEEBF7','#C6DBEF','#9ECAE1','#F7FBFF']; f2=['#FEE0D2','#FEE0D2','#FCBBA1',None,'#FFF5F0']
for k,((y,h),a,b) in enumerate(zip(ys,s1,s2)):
    box(ax,L,y,W,h,a,f1[k],bold=(k in (2,3)))
    if b: box(ax,R,y,W,h,b,f2[k],bold=(k==2))
    if k<4:
        ny=ys[k+1][0]+ys[k+1][1]
        arrow(ax,L+W/2,y,L+W/2,ny)
        if k<2: arrow(ax,R+W/2,y,R+W/2,ny)
box(ax,R,ys[3][0],.215,ys[3][1],'P_primary: 2 genes\nPVT1, VPS9D1-AS1','#FC9272',bold=True)
box(ax,R+.24,ys[3][0],.215,ys[3][1],'P_CNadj: 1 gene\nVPS9D1-AS1','#FB6A4A',bold=True)
arrow(ax,R+W/2-.06,ys[2][0],R+.1075,ys[3][0]+ys[3][1]); arrow(ax,R+W/2+.06,ys[2][0],R+.24+.1075,ys[3][0]+ys[3][1])
arrow(ax,R+W/2,ys[3][0],R+W/2,ys[4][0]+ys[4][1])
box(ax,.025,.035,.95,.13,'Specification ladder (14 specifications): L0 baseline re-run > L1 TMM/voom > L2 + purity > L3 + methylation QC >\nP_primary + DMR filters > P_CNadj + copy number (three-way genes: 23 > 9 > 8 > 8 > 2 > 1)\nSensitivity specifications: S_noProlif, S_noAdj, S_prolifOnly, S_impute20, S_completeCase, S_PC1, S_ssGSEA, S_subtype','#F2F0F7',fs=8.2)
arrow(ax,L+W/2,ys[4][0],L+W/2,.165); arrow(ax,R+W/2,ys[4][0],R+W/2,.165)
fig.savefig(OUT+'Figure1_workflow.png',dpi=300,bbox_inches='tight'); fig.savefig(OUT+'Figure1_workflow.pdf',bbox_inches='tight'); plt.close(fig)

# ------------------------------------------------------------------ Figure 3
G15=['MYC','PVT1','CASC11','BOP1','SNHG17','BYSL','CHD7','MLLT10','FOXK1','SNHG16','SNORA71B','SLC7A1','ZBTB10','PRKAR1B','FCHSD1']
mats={}
for c in ['BRCA','LIHC','COAD']:
    txt=open(os.path.join(FIG_IN,f'FigS10_coexpression_{c}.pdf'),encoding='utf8').read().replace('−','-')
    nums=[float(t) for t in txt.split() if re.fullmatch(r'-?\d\.\d\d',t)]
    assert len(nums)>=225,(c,len(nums))
    M=np.array(nums[:225]).reshape(15,15)
    order=[l.strip() for l in txt.splitlines() if l.strip() in G15][:15]
    assert len(order)==15 and np.abs(M-M.T).max()==0, c
    mats[c]=(M,order)
summ={}
fig,axs=plt.subplots(1,3,figsize=(16,5.6))
for ax,c in zip(axs,['BRCA','LIHC','COAD']):
    M,order=mats[c]; iu=np.triu_indices(15,1); m=np.abs(M[iu]).mean(); summ[c]=m
    im=ax.imshow(M,cmap='RdBu_r',vmin=-1,vmax=1)
    ax.set_xticks(range(15)); ax.set_yticks(range(15)); ax.set_xticklabels(order,rotation=90,fontsize=7.5); ax.set_yticklabels(order,fontsize=7.5)
    for i in range(15):
        for j in range(15):
            ax.text(j,i,f'{M[i,j]:.2f}',ha='center',va='center',fontsize=4.8,color='white' if abs(M[i,j])>0.62 else 'black')
    n={'BRCA':1111,'LIHC':371,'COAD':481}[c]
    ax.set_title(f'{c} (n = {n:,} tumours)\nmean |r| = {m:.2f}',fontsize=10,fontweight='bold',color=COL[c])
    for s in ax.spines.values(): s.set_visible(False)
cb=fig.colorbar(im,ax=axs,fraction=0.015,pad=0.01); cb.set_label('Pearson r (TMM log2-CPM)')
fig.savefig(OUT+'Figure3_coexpression.png',dpi=300,bbox_inches='tight'); fig.savefig(OUT+'Figure3_coexpression.pdf',bbox_inches='tight'); plt.close(fig)
for c in summ:
    M,order=mats[c]; iu=np.triu_indices(15,1); v=M[iu]; k=np.argmax(v); idx={g:order.index(g) for g in order}
    core=np.mean([M[idx['MYC'],idx['BOP1']],M[idx['MYC'],idx['BYSL']],M[idx['BOP1'],idx['BYSL']]])
    print(c,'mean|r|=%.3f'%summ[c],'top',order[iu[0][k]],order[iu[1][k]],v[k],'|r|>=0.5:',(np.abs(v)>=0.5).sum(),'core %.2f'%core)
