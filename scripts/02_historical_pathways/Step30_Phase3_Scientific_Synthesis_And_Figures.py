"""Step 30: descriptive synthesis of the existing Phase 2 and Phase 3 results.
Run from phase 3/Scripts. Requires pandas, numpy, matplotlib (already used in Step 23).
No new statistical tests, downloads, or gene mapping changes.
"""
from pathlib import Path
import hashlib
import json
import textwrap
import platform
from datetime import datetime, timezone
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / 'Results'
OUT = RESULTS / 'Step30'
FIG = OUT / 'Figures'
TAB = OUT / 'Tables'


def require(condition, message):
    if not condition:
        raise ValueError(message)


def load(path):
    df = pd.read_csv(path, keep_default_na=False)
    print(f'Loaded: {path.name} ({len(df):,} rows)')
    return df


def flag(s, allow_blank=False):
    v = s.astype(str).str.strip().str.lower()
    allowed = ['true','false','1','0'] + ([''] if allow_blank else [])
    require(v.isin(allowed).all(), f'Invalid boolean values in {s.name}')
    return v.isin(['true','1'])


def num(s):
    return pd.to_numeric(s, errors='raise')


def sha(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for chunk in iter(lambda: f.read(1024*1024), b''):
            h.update(chunk)
    return h.hexdigest()


def save(fig, name, note):
    fig.text(0.03, 0.025, textwrap.fill(note, 108), fontsize=8, color='#484848', va='bottom')
    fig.tight_layout(rect=(0.02, 0.12, 0.99, 0.98))
    fig.savefig(FIG / (name + '.png'), dpi=320, bbox_inches='tight', facecolor='white')
    fig.savefig(FIG / (name + '.pdf'), bbox_inches='tight', facecolor='white')
    plt.close(fig)
    print('Saved:', name + '.png / .pdf')


def main():
    print('='*76)
    print('STEP 30 — SCIENTIFIC SYNTHESIS AND REPRODUCIBLE FIGURES')
    print('No statistical reruns; no new replications; read-only source files')
    print('='*76)
    print('\n=== STEP 1: LOAD EXISTING RESULTS ===')
    p29 = RESULTS / 'Step29'
    paths = {
        'genes': p29 / 'Step29_All_640_Replicated_Gene_Priorities.csv',
        'pathways': p29 / 'Step29_Concordant_Exact_Name_Pathways.csv',
        'themes': p29 / 'Step29_Five_Theme_Evidence_Matrix.csv',
        'ecm': p29 / 'Step29_ECM_Independent_Keyword_Terms.csv',
        'ecm_original': p29 / 'Step29_ECM_Original_Term_Comparison.csv',
        'excluded': p29 / 'Step29_39_Exploratory_Genes_EXCLUDED.csv',
        'report29': p29 / 'Step29_Report.json',
        'all_terms': RESULTS / 'Step27' / 'Step27_All_156_Discovery_Pathway_Comparisons.csv',
        'ora': RESULTS / 'Step26A' / 'Step26A_Enrichment_Summary.csv',
    }
    for p in paths.values():
        require(p.is_file(), f'Missing input: {p}')
    data = {k: load(p) for k,p in paths.items() if k != 'report29'}
    report = json.loads(paths['report29'].read_text(encoding='utf-8-sig'))
    g, p, t, e, eo, x, a, ora = (data[k] for k in ('genes','pathways','themes','ecm','ecm_original','excluded','all_terms','ora'))
    print('\n=== STEP 2: VERIFY COUNTS AND CLASSIFICATIONS ===')
    require(len(g)==640 and g.Gene_Symbol.is_unique, '640 unique genes required')
    require(flag(g.Replicated_Both_Models).all(), 'Replicated flags inconsistent')
    historical = flag(g.Historical_Name_Mapping_Provisional)
    strong = flag(g.Strong_Replicated_Both_Models)
    require((int(historical.sum()), int(strong.sum())) == (49,349), 'Historical/strong counts changed')
    require((~historical).sum()==591, 'Exact count changed')
    tiers = [ 'A_EXACT_SYMBOL_STRONG', 'B_EXACT_SYMBOL_FDR_ONLY', 'C_HISTORICAL_SYMBOL_STRONG__PROVISIONAL', 'D_HISTORICAL_SYMBOL_FDR_ONLY__PROVISIONAL']
    expected_masks = [~historical & strong, ~historical & ~strong, historical & strong, historical & ~strong]
    tier_counts = []
    for tier, mask in zip(tiers, expected_masks):
        require((g.Priority_Tier.eq(tier)==mask).all(), f'Tier mismatch: {tier}')
        tier_counts.append(int(mask.sum()))
    require(len(a)==156 and len(t)==5 and t.Theme.is_unique, 'Pathway/theme counts changed')
    status_order = ['EXACT_NAME_SAME_DIRECTION_SIGNIFICANT','EXACT_NAME_OPPOSITE_DIRECTION_SIGNIFICANT_ONLY','EXACT_NAME_TESTED_NOT_SIGNIFICANT','EXACT_NAME_ONLY_IN_OPPOSITE_DIRECTION','NO_EXACT_NAME_MATCH_IN_TESTED_LIBRARY']
    require(a.Comparison_Status.isin(status_order).all(), 'Unknown pathway status')
    status_counts = [int(a.Comparison_Status.eq(k).sum()) for k in status_order]
    require(len(p)==status_counts[0]==report['Same_direction_BH_significant_exact_name_pathways'], 'Concordant pathway count mismatch')
    require(p.Comparison_Status.eq(status_order[0]).all(), 'Concordant pathway table inconsistent')
    require(len(x)==39 and not flag(x.Included_In_Prioritized_640).any(), 'Unresolved genes must stay excluded')
    exploratory = int(flag(x.FDR_Replicated_Both_Models_Exploratory, allow_blank=True).sum())
    require(exploratory==report['Exploratory_statistical_agreements_excluded'], 'Exploratory count mismatch')
    require(len(ora)==6 and not ora.duplicated(['Library','Direction']).any(), 'Expected 6 unique ORA summary rows')
    require(set(ora.Direction)=={'UP','DOWN'}, 'Unknown ORA direction')
    require(e.Direction.isin(['UP','DOWN']).all(), 'Unknown ECM direction')
    for c in ['Discovery_logFC','Primary_logFC','Adjusted_logFC','Conservative_Min_Abs_log2FC_3_Models','Adjusted_FDR']:
        g[c]=num(g[c]); require(np.isfinite(g[c]).all(), f'Nonfinite {c}')
    require((g.Adjusted_FDR.between(0,1)).all(), 'Invalid adjusted FDR')
    require((np.sign(g.Discovery_logFC)==np.sign(g.Adjusted_logFC)).all() and (np.sign(g.Discovery_logFC)==np.sign(g.Primary_logFC)).all(), 'Effect sign mismatch')
    require(np.allclose(g.Conservative_Min_Abs_log2FC_3_Models, g[['Discovery_logFC','Primary_logFC','Adjusted_logFC']].abs().min(axis=1)), 'Effect ranking mismatch')
    up_ecm=int(e.Direction.eq('UP').sum()); down_ecm=int(e.Direction.eq('DOWN').sum())
    require(up_ecm==report['ECM_validation_significant_keyword_terms_up'] and down_ecm==report['ECM_validation_significant_keyword_terms_down'], 'ECM report mismatch')
    for c in ['Tested_Terms','BH_FDR_Significant_Terms']:
        ora[c]=num(ora[c]); require((ora[c]>=0).all(), 'Negative ORA counts')
    require((ora.BH_FDR_Significant_Terms<=ora.Tested_Terms).all(), 'ORA counts inconsistent')
    print(f'PASS: 640 genes, 591 exact, 49 provisional historical, 349 strong; tiers {tier_counts}')
    print(f'PASS: 156 discovery terms; {len(p)} concordant; {exploratory} exploratory genes excluded')
    print('\n=== STEP 3: EXPORT DESCRIPTIVE TABLES ===')
    FIG.mkdir(parents=True, exist_ok=True); TAB.mkdir(parents=True, exist_ok=True)
    tier_labels=['Exact / strong','Exact / FDR only','Historical / strong (provisional)','Historical / FDR only (provisional)']
    status_labels=['Same-direction significant','Opposite-direction significant only','Tested, not significant','Only opposite direction tested','No exact-name match']
    tiers_table=pd.DataFrame({'Evidence_Tier':tier_labels,'Genes':tier_counts})
    term_table=pd.DataFrame({'Comparison_Status':status_order,'Description':status_labels,'Discovery_Term_Rows':status_counts})
    top=g.loc[~historical & strong].sort_values('Descriptive_Rank').head(10)
    tables={'Table1_Gene_Evidence_Tiers':tiers_table,'Table2_Top10_Exact_Strong_Genes':top,'Table3_Independent_ORA':ora,'Table4_Pathway_Name_Comparison':term_table,'Table5_Five_Theme_Evidence':t,'Table6_ECM_Keyword_Evidence':e,'Table7_ECM_Original_Terms':eo}
    for n,df in tables.items(): df.to_csv(TAB/(n+'.csv'), index=False)
    print(f'Saved {len(tables)} tables')
    print('\n=== STEP 4: GENERATE SIX FIGURES ===')
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False})
    blue='#315d85'; orange='#b46d36'; gray='#969696'
    captions={}
    def export(fig,n,caption):
        captions[n]=caption; save(fig,n,caption)
    fig,ax=plt.subplots(figsize=(8,4.7)); y=np.arange(4); ax.barh(y,tier_counts,color=[blue,blue,orange,orange]); ax.set_yticks(y,tier_labels); ax.invert_yaxis(); ax.set_xlim(0,max(tier_counts)*1.23); ax.set_xlabel('Replicated genes'); ax.set_title('Gene replication evidence tiers',loc='left',weight='bold')
    for i,v in enumerate(tier_counts): ax.text(v+max(tier_counts)*.018,i,str(v),va='center')
    export(fig,'Figure1_Gene_Evidence_Tiers','640 same-direction, FDR-significant replications in both models. Historical-symbol matches are annotation-supported, not sequence-verified.')
    fig,ax=plt.subplots(figsize=(8,5.8)); y=np.arange(len(top)); ax.axvline(0,color=gray,lw=.8)
    for c,label,color,marker,offset in [('Discovery_logFC','Discovery',blue,'o',-.2),('Primary_logFC','Validation primary',gray,'s',0),('Adjusted_logFC','Validation adjusted',orange,'^',.2)]: ax.scatter(top[c],y+offset,label=label,color=color,marker=marker,s=42)
    ax.set_yticks(y,top.Gene_Symbol); ax.invert_yaxis(); ax.set_xlabel('Tumor vs normal log2 fold change'); ax.set_title('Ten exact-symbol strong gene priorities',loc='left',weight='bold'); ax.legend(loc='lower center',bbox_to_anchor=(.5,-.22),ncol=3,frameon=False)
    export(fig,'Figure2_Top10_Gene_Effects','Descriptive ranking by the minimum absolute effect across three estimates. The two validation models share patients; these are not clinically validated biomarkers.')
    fig,ax=plt.subplots(figsize=(8,4.7)); libs=ora.Library.unique(); w=.34; y=np.arange(len(libs));
    for d,off,c in [('UP',-w/2,orange),('DOWN',w/2,blue)]:
        values=ora.loc[ora.Direction.eq(d)].set_index('Library').reindex(libs).BH_FDR_Significant_Terms.to_numpy(); bars=ax.barh(y+off,values,w,label=d,color=c); ax.bar_label(bars,padding=3)
    ax.set_yticks(y,[v.replace('_',' ') for v in libs]); ax.invert_yaxis(); ax.set_xlim(0,max(1,ora.BH_FDR_Significant_Terms.max())*1.22); ax.legend(frameon=False); ax.set_xlabel('Significant term tests'); ax.set_title('Independent GSE32863 over-representation analysis',loc='left',weight='bold')
    export(fig,'Figure3_Independent_ORA','BH FDR within each library and direction; at least three overlapping genes. Terms may overlap and are not distinct mechanisms. UP/DOWN describes the selected gene lists.')
    fig,ax=plt.subplots(figsize=(8,4.7)); y=np.arange(5); bars=ax.barh(y,status_counts,color=[blue,orange,gray,gray,gray]); ax.bar_label(bars,padding=3); ax.set_yticks(y,status_labels); ax.invert_yaxis(); ax.set_xlim(0,max(status_counts)*1.23); ax.set_xlabel('Original discovery term rows'); ax.set_title('Cross-cohort pathway name comparison',loc='left',weight='bold')
    export(fig,'Figure4_Pathway_Comparability','Exact within-library names do not establish identical gene-set membership across releases. Unmatched terms are not biological failures.')
    fig,ax=plt.subplots(figsize=(9,5.2)); y=np.arange(5); w=.33
    for col,off,c,label in [('Validation_Significant_Keyword_Classified_Terms_Expected_Direction',-w/2,blue,'Expected direction'),('Validation_Significant_Keyword_Classified_Terms_Opposite_Direction',w/2,orange,'Opposite direction')]:
        vals=num(t[col]); bars=ax.barh(y+off,vals,w,color=c,label=label); ax.bar_label(bars,padding=3)
    ax.set_yticks(y,[f'{a} ({b})' for a,b in zip(t.Theme,t.Discovery_Expected_Direction)]); ax.invert_yaxis(); ax.set_xlabel('Significant keyword-classified validation terms'); ax.set_title('Directional evidence across five biological themes',loc='left',weight='bold'); ax.legend(frameon=False,loc='lower center',bbox_to_anchor=(.5,-.2),ncol=2); ax.margins(x=.18)
    export(fig,'Figure5_Five_Theme_Directional_Evidence','Keyword categories are descriptive, not formal theme-level statistical tests. Counts may overlap between related pathways. ECM requires cautious interpretation.')
    fig,ax=plt.subplots(figsize=(9,max(3.2,1.9+.68*len(e)))); ax.set_title('ECM: independently enriched keyword-matched terms',loc='left',weight='bold')
    if len(e):
        e=e.copy(); e['BH_FDR']=num(e.BH_FDR); require(e.BH_FDR.between(0,1).all(),'Invalid ECM FDR'); e=e.sort_values(['Direction','BH_FDR']); y=np.arange(len(e)); values=-np.log10(np.maximum(e.BH_FDR.to_numpy(),np.finfo(float).tiny)); ax.barh(y,values,color=[orange if d=='UP' else blue for d in e.Direction]); ax.set_yticks(y,[textwrap.fill(f'{d}: {p}',44) for d,p in zip(e.Direction,e.Pathway)]); ax.invert_yaxis(); ax.axvline(-np.log10(.05),ls='--',color=gray,lw=1); ax.set_xlabel('-log10(BH FDR)'); ax.margins(x=.12)
    else:
        ax.text(.5,.5,'No significant keyword-classified ECM terms',ha='center',va='center',transform=ax.transAxes); ax.set_axis_off()
    export(fig,'Figure6_ECM_Mixed_Directional_Evidence','Enrichment direction refers to the DE gene list, not measured pathway activity. These terms were identified by keywords; no new ECM-specific significance test was performed.')
    print('\n=== STEP 5: SCIENTIFIC SYNTHESIS AND PROVENANCE ===')
    total_ora=int(ora.BH_FDR_Significant_Terms.sum()); tests=int(ora.Tested_Terms.sum()); matched=156-status_counts[-1]
    lines=['# Phase 3 scientific synthesis','',f'Generated: {datetime.now(timezone.utc).isoformat()}','', '## Main findings','',f'- 640 provisional gene replications among 778 discovery genes: 591 exact-symbol and 49 historical-symbol matches; 349 strong in both validation models.',f'- {tier_counts[0]} exact-symbol strong priorities. Rankings are descriptive, not clinically validated biomarkers.',f'- Independent GSE32863 ORA: {total_ora:,} significant term tests out of {tests:,}, corrected separately by library and direction.',f'- {len(p)} of {matched} discovery term rows with an exact name match are significant in the discovery direction; 156 original term rows overall.',f'- ECM: {up_ecm} UP and {down_ecm} DOWN independently significant keyword-classified term rows. Interpret the individual processes rather than infer uniform activity.',f'- {exploratory} exploratory statistical agreements among 39 unresolved mappings remain excluded.','', '## Biological themes','']
    for _,r in t.iterrows(): lines.append(f'- {r.Theme} ({r.Discovery_Expected_Direction}): {r.Validation_Significant_Keyword_Classified_Terms_Expected_Direction} expected-direction and {r.Validation_Significant_Keyword_Classified_Terms_Opposite_Direction} opposite-direction significant keyword-classified validation terms.')
    lines += ['', '## Limitations and publication review','', '- Gene selection was discovery-based; validation is cohort-level, not a prospective diagnostic or prognostic assessment.', '- Primary and adjusted validation models share the same patients.', '- Historical-symbol mappings are annotation-supported but sequence specificity is unverified. The 39 unresolved cases remain excluded.', '- Pathway editions and membership can differ; exact names are not proof of gene-set identity. Keyword-based theme summaries are descriptive.', '- ORA of direction-specific DE lists does not directly measure activation or suppression; rank-based sensitivity analysis has not been performed.', '- Actual figures require manual visual review. This synthesis is not a new statistical analysis.', '', '## Figures and captions','']
    for n,c in captions.items(): lines.extend([f'### {n}',c,''])
    (OUT/'Step30_Scientific_Synthesis.md').write_text('\n'.join(lines)+'\n',encoding='utf-8')
    (OUT/'Step30_Figure_Captions.txt').write_text('\n\n'.join(n+'\n'+c for n,c in captions.items()),encoding='utf-8')
    manifest=pd.DataFrame([{'Input':k,'Path':str(v.relative_to(ROOT)),'Bytes':v.stat().st_size,'SHA256':sha(v)} for k,v in paths.items()]); manifest.to_csv(OUT/'Step30_Input_SHA256_Manifest.csv',index=False)
    summary={'Step':30,'Gene_replications_provisional':640,'Exact_symbol':591,'Historical_provisional':49,'Strong_provisional':349,'Tier_counts':dict(zip(tiers,tier_counts)),'Independent_ORA_tests':tests,'Independent_ORA_significant':total_ora,'Discovery_term_rows':156,'Exact_name_matched':matched,'Same_direction_significant_exact_name':len(p),'ECM_keyword_up':up_ecm,'ECM_keyword_down':down_ecm,'Unresolved_excluded':39,'Exploratory_excluded':exploratory,'New_replications_accepted':0,'New_tests_performed':False,'Visual_review':'PENDING','Figures':list(captions),'Tables':list(tables),'Versions':{'Python':platform.python_version(),'pandas':pd.__version__,'numpy':np.__version__,'matplotlib':matplotlib.__version__}}
    (OUT/'Step30_Report.json').write_text(json.dumps(summary,indent=2),encoding='utf-8')
    print('\n'+'='*76+'\nFINAL STEP 30 REPORT\n'+'='*76)
    print(f'Gene replications: 640 (591 exact, 49 provisional historical); strong 349; Tier A {tier_counts[0]}')
    print(f'Independent ORA: {total_ora} significant / {tests} tests')
    print(f'Pathway name concordance: {len(p)} / {matched} matched; 156 original terms')
    print(f'ECM keyword evidence: UP {up_ecm}, DOWN {down_ecm}')
    print(f'Unresolved excluded: 39; exploratory agreement excluded: {exploratory}')
    print('New replications: 0 | New tests: 0 | Visual review: PENDING')
    print(f'Outputs: 6 PNG + 6 PDF, {len(tables)} CSV tables, synthesis, captions, manifest, JSON')
    print('Output directory:', OUT)
    print('STEP 30 COMPLETED — NEXT: STEP 31 FINAL REPORT AND ARCHIVE')

if __name__=='__main__':
    main()
