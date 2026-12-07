"""Phase 3 — Step 29: reproducible DESCRIPTIVE prioritization.

Uses existing Phase 2 gene replication results and Phase 3 pathway/annotation
reviews. Does not perform new differential expression, enrichment, sequence
analysis or automatic acceptance of historical/uncertain probe mappings.

Placement: practice-project/phase 3/Scripts/
Run from anywhere: python path/to/Step29_Reproducible_Gene_Pathway_Prioritization.py
Outputs: practice-project/phase 3/Results/Step29/
"""

from __future__ import annotations

from datetime import datetime, timezone
from pathlib import Path
import hashlib
import json
import math

import numpy as np
import pandas as pd

PHASE3 = Path(__file__).resolve().parents[1]
PROJECT = PHASE3.parent
STEP20 = PROJECT / 'phase 2' / 'step-19' / 'Step20'
STEP27 = PHASE3 / 'Results' / 'Step27'
STEP28 = PHASE3 / 'Results' / 'Step28'
OUT = PHASE3 / 'Results' / 'Step29'

INPUTS = {
    'integrated_778': STEP20 / 'Step20B4_Integrated_778_ANNOTATION_SUPPORTED.csv',
    'discovery_pathways_156': STEP27 / 'Step27_All_156_Discovery_Pathway_Comparisons.csv',
    'theme_evidence_5': STEP27 / 'Step27_Five_Theme_Independent_Evidence.csv',
    'validation_classified_terms': STEP27 / 'Step27_Significant_Validation_Terms_In_Themes.csv',
    'unresolved_candidates_39': STEP28 / 'Step28_All_39_Candidate_Triage.csv',
}

EXPECTED_THEMES = {
    'Cell cycle and mitosis': 'UP',
    'ECM and collagen remodeling': 'UP',
    'Immune and inflammatory signaling': 'DOWN',
    'Vascular and hemostatic functions': 'DOWN',
    'GPCR and chemokine signaling': 'DOWN',
}


def require_columns(frame: pd.DataFrame, names: list[str], label: str) -> None:
    missing = sorted(set(names) - set(frame.columns))
    if missing:
        raise ValueError(f'{label}: required columns missing: {missing}')


def truth(series: pd.Series, name: str, allow_blank: bool = False) -> pd.Series:
    values = series.astype(str).str.strip().str.lower()
    allowed = {'true', 'false', '1', '0'}
    if allow_blank:
        allowed.update({'', 'none', 'nan'})
    if not values.isin(allowed).all():
        samples = series[~values.isin(allowed)].head(8).to_list()
        raise ValueError(f'{name}: unexpected boolean entries {samples}')
    return values.isin({'true', '1'})


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open('rb') as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b''):
            digest.update(chunk)
    return digest.hexdigest()


def read(name: str) -> pd.DataFrame:
    path = INPUTS[name]
    if not path.is_file():
        raise FileNotFoundError(f'Missing required file: {path}')
    result = pd.read_csv(path, keep_default_na=False, low_memory=False)
    print(f'Loaded: {path.name} ({len(result):,} rows)')
    return result


def float_field(frame: pd.DataFrame, name: str, label: str, positive: bool = False) -> None:
    frame[name] = pd.to_numeric(frame[name], errors='raise')
    values = frame[name].to_numpy(dtype=float)
    if not np.isfinite(values).all():
        raise ValueError(f'{label}.{name}: nonfinite or missing values')
    if positive and (values < 0).any():
        raise ValueError(f'{label}.{name}: unexpected negative values')


def verify_replicated_integrated(frame: pd.DataFrame) -> pd.DataFrame:
    require_columns(frame, [
        'Gene_Symbol', 'Discovery_logFC', 'Validation_Gene_Symbol', 'Match_Type',
        'Primary_logFC', 'Primary_FDR', 'Adjusted_logFC', 'Adjusted_FDR',
        'Replicated_Both_Models', 'Strong_Replicated_Both_Models',
    ], 'Integrated 778')
    if len(frame) != 778 or not frame['Gene_Symbol'].is_unique:
        raise ValueError('Discovery gene table must contain exactly 778 unique symbols')
    exact = frame['Match_Type'].eq('EXACT_SYMBOL')
    historical = frame['Match_Type'].str.startswith('HGNC_PREVIOUS_SYMBOL')
    absent = frame['Match_Type'].eq('UNMATCHED')
    if not (exact | historical | absent).all():
        raise ValueError('Unexpected match-type label in discovery table')
    if (int(exact.sum()), int(historical.sum()), int(absent.sum())) != (643, 51, 84):
        raise ValueError('Unexpected original match-type accounting')
    observed = truth(frame['Replicated_Both_Models'], 'Replicated_Both_Models')
    strong = truth(frame['Strong_Replicated_Both_Models'], 'Strong_Replicated_Both_Models')
    replicated = frame.loc[observed].copy()
    if len(replicated) != 640 or int(strong.sum()) != 349:
        raise ValueError('Expected 640 replicated and 349 strong gene rows')
    if not replicated['Validation_Gene_Symbol'].is_unique:
        raise ValueError('A replicated validation gene is reused by multiple discovery genes')
    if not ((exact & observed).sum() == 591 and (historical & observed).sum() == 49):
        raise ValueError('Expected 591 exact and 49 historical-symbol provisional replications')
    for col in ['Discovery_logFC', 'Primary_logFC', 'Adjusted_logFC', 'Primary_FDR', 'Adjusted_FDR']:
        float_field(replicated, col, 'Replicated genes')
    for col in ['Primary_FDR', 'Adjusted_FDR']:
        if not replicated[col].between(0, 1).all():
            raise ValueError(f'{col} falls outside [0,1]')
    signs = ((np.sign(replicated['Discovery_logFC']) == np.sign(replicated['Primary_logFC']))
             & (np.sign(replicated['Discovery_logFC']) == np.sign(replicated['Adjusted_logFC'])))
    stat = signs & replicated['Primary_FDR'].lt(.05) & replicated['Adjusted_FDR'].lt(.05)
    if not stat.all():
        raise ValueError('Some reported gene replications fail direction and both-model FDR criteria')
    computed_strong = replicated['Primary_logFC'].abs().ge(1) & replicated['Adjusted_logFC'].abs().ge(1)
    if not (computed_strong.to_numpy() == truth(replicated['Strong_Replicated_Both_Models'], 'strong').to_numpy()).all():
        raise ValueError('Strong gene flags disagree with minimum effect-size criteria')
    return replicated


def rank_genes(genes: pd.DataFrame) -> pd.DataFrame:
    g = genes.copy()
    g['Historical_Name_Mapping_Provisional'] = g['Match_Type'].str.startswith('HGNC_PREVIOUS_SYMBOL')
    g['Strong_In_Both_Validation_Models'] = truth(g['Strong_Replicated_Both_Models'], 'strong')
    g['Conservative_Min_Abs_log2FC_3_Models'] = g[
        ['Discovery_logFC', 'Primary_logFC', 'Adjusted_logFC']
    ].abs().min(axis=1)
    g['Worst_Validation_FDR'] = g[['Primary_FDR', 'Adjusted_FDR']].max(axis=1)
    g['Validation_Abs_FC_Agreement_Ratio'] = (
        g[['Primary_logFC', 'Adjusted_logFC']].abs().min(axis=1)
        / g[['Primary_logFC', 'Adjusted_logFC']].abs().max(axis=1).replace(0, np.nan)
    )
    # Transparent categories, NOT a predictive score or claim of causality.
    g['Priority_Tier'] = np.select([
        (~g['Historical_Name_Mapping_Provisional']) & g['Strong_In_Both_Validation_Models'],
        (~g['Historical_Name_Mapping_Provisional']) & (~g['Strong_In_Both_Validation_Models']),
        g['Historical_Name_Mapping_Provisional'] & g['Strong_In_Both_Validation_Models'],
        g['Historical_Name_Mapping_Provisional'] & (~g['Strong_In_Both_Validation_Models']),
    ], [
        'A_EXACT_SYMBOL_STRONG',
        'B_EXACT_SYMBOL_FDR_ONLY',
        'C_HISTORICAL_SYMBOL_STRONG__PROVISIONAL',
        'D_HISTORICAL_SYMBOL_FDR_ONLY__PROVISIONAL',
    ], default='ERROR')
    tier_order = {s: i for i, s in enumerate([
        'A_EXACT_SYMBOL_STRONG', 'B_EXACT_SYMBOL_FDR_ONLY',
        'C_HISTORICAL_SYMBOL_STRONG__PROVISIONAL',
        'D_HISTORICAL_SYMBOL_FDR_ONLY__PROVISIONAL'
    ], 1)}
    g['_tier_order'] = g['Priority_Tier'].map(tier_order)
    g = g.sort_values([
        '_tier_order', 'Conservative_Min_Abs_log2FC_3_Models',
        'Worst_Validation_FDR', 'Gene_Symbol'
    ], ascending=[True, False, True, True], kind='stable')
    g = g.drop(columns=['_tier_order'])
    g.insert(0, 'Descriptive_Rank', range(1, len(g) + 1))
    g['Evidence_Qualification'] = np.where(
        g['Historical_Name_Mapping_Provisional'],
        'HGNC/annotation-supported mapping; probe sequence NOT independently checked',
        'Exact historical gene-symbol match; platform assay specificity not independently checked',
    )
    return g


def verify_and_rank_pathways(frame: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    require_columns(frame, [
        'Discovery_Database', 'Discovery_Direction', 'Discovery_Term', 'Discovery_Theme',
        'Discovery_median_FDR', 'Validation_Library', 'Same_Direction_Tested',
        'Same_Direction_BH_FDR', 'Same_Direction_Overlap_k',
        'Same_Direction_Significant', 'Opposite_Direction_Significant', 'Comparison_Status'
    ], '156 discovery pathway comparisons')
    if len(frame) != 156:
        raise ValueError(f'Expected 156 original pathway term rows, got {len(frame)}')
    frame['Same_Direction_Significant'] = truth(frame['Same_Direction_Significant'], 'same-direction pathway significance')
    frame['Opposite_Direction_Significant'] = truth(frame['Opposite_Direction_Significant'], 'opposite-direction pathway significance')
    if (frame['Same_Direction_Significant'] & frame['Comparison_Status'].eq('EXACT_NAME_TESTED_NOT_SIGNIFICANT')).any():
        raise ValueError('Contradictory significant/non-significant pathway flags')
    comparison = frame[frame['Same_Direction_Significant']].copy()
    if comparison.empty:
        raise ValueError('No same-direction significant exact-name pathways found')
    for col in ('Same_Direction_BH_FDR', 'Same_Direction_Overlap_k', 'Discovery_median_FDR'):
        float_field(comparison, col, 'Significant pathways', positive=True)
    if not comparison['Same_Direction_BH_FDR'].lt(.05).all():
        raise ValueError('Some same-direction pathway matches are not BH significant')
    comparison = comparison.sort_values([
        'Same_Direction_BH_FDR', 'Discovery_median_FDR',
        'Same_Direction_Overlap_k', 'Discovery_Term'
    ], ascending=[True, True, False, True], kind='stable')
    comparison.insert(0, 'Descriptive_Rank', range(1, len(comparison) + 1))
    comparison['Comparability_Caveat'] = (
        'Term-name match within library only; ontology release and gene-set membership may differ'
    )
    # Do NOT re-label opposite-significant or dual-significant terms as one-sided definitive replication.
    return frame, comparison


def theme_summary(themes: pd.DataFrame, pathway: pd.DataFrame) -> pd.DataFrame:
    require_columns(themes, [
        'Theme', 'Discovery_Expected_Direction', 'Discovery_Consensus_Terms',
        'Discovery_Support_Genes_Measured', 'Discovery_Support_Genes_Replicated',
        'Validation_Significant_Keyword_Classified_Terms_Expected_Direction',
        'Validation_Significant_Keyword_Classified_Terms_Opposite_Direction',
    ], 'Independent five-theme evidence')
    if len(themes) != 5 or set(themes['Theme']) != set(EXPECTED_THEMES):
        raise ValueError('Theme evidence is not the expected five original themes')
    if not (themes.apply(lambda r: r['Discovery_Expected_Direction'] == EXPECTED_THEMES[r['Theme']], axis=1)).all():
        raise ValueError('Discovery expected theme direction changed')
    records = []
    for t in themes.to_dict('records'):
        subset = pathway[pathway['Discovery_Theme'] == t['Theme']]
        if subset.empty:
            raise ValueError(f'No original pathway terms found for theme {t["Theme"]}')
        rec = dict(t)
        rec['Exact_Name_Original_Terms_In_Theme'] = len(subset)
        rec['Exact_Name_Same_Direction_Significant_Terms'] = int(subset['Same_Direction_Significant'].sum())
        rec['Exact_Name_Opposite_Direction_Significant_Terms'] = int(subset['Opposite_Direction_Significant'].sum())
        expected = int(t['Validation_Significant_Keyword_Classified_Terms_Expected_Direction'])
        reverse = int(t['Validation_Significant_Keyword_Classified_Terms_Opposite_Direction'])
        if t['Theme'] == 'ECM and collagen remodeling':
            rec['Evidence_Interpretation'] = (
                'CAUTION: ECM keyword-based independent ORA is mixed/discordant; inspect pathway identities, '
                'release differences, and member genes before biological conclusions'
            )
        elif expected > 0:
            rec['Evidence_Interpretation'] = (
                'DESCRIPTIVE keyword support for discovery direction; NOT theme-level FDR or activity inference'
            )
        else:
            rec['Evidence_Interpretation'] = 'No expected-direction keyword support identified; further review needed'
        rec['Keyword_Expected_To_Opposite_Count'] = f'{expected}:{reverse}'
        records.append(rec)
    return pd.DataFrame(records)


def ecm_review(original_terms: pd.DataFrame, classified_terms: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    require_columns(classified_terms, ['Library', 'Direction', 'Pathway', 'BH_FDR', 'Theme'], 'Classified independent pathways')
    ecm_discovery = original_terms[original_terms['Discovery_Theme'] == 'ECM and collagen remodeling'].copy()
    ecm_validation = classified_terms[classified_terms['Theme'] == 'ECM and collagen remodeling'].copy()
    # Step27 saved only significant ORA terms in this file.
    for col in ['BH_FDR']:
        if not ecm_validation.empty:
            float_field(ecm_validation, col, 'ECM keyword-classified validation terms')
    if not ecm_validation.empty:
        ecm_validation = ecm_validation.sort_values(['Direction', 'BH_FDR', 'Pathway'])
        ecm_validation['Scientific_Interpretation'] = (
            'Keyword-classified independent ORA only; enrichment of a DEG subset does not establish pathway activation or suppression'
        )
    return ecm_discovery, ecm_validation


def verify_exploratory(frame: pd.DataFrame, replicated_symbols: set[str]) -> pd.DataFrame:
    require_columns(frame, ['Discovery_Symbol', 'Triage_Category',
                            'FDR_Replicated_Both_Models_Exploratory'], '39 pending genes')
    if len(frame) != 39 or not frame['Discovery_Symbol'].is_unique:
        raise ValueError('Step28 must contain exactly 39 unique pending genes')
    if not set(frame['Discovery_Symbol']).isdisjoint(replicated_symbols):
        raise ValueError('A pending gene is already counted among 640 replicated genes')
    flags = truth(frame['FDR_Replicated_Both_Models_Exploratory'], 'exploratory flags', allow_blank=True)
    if int(flags.sum()) != 34:
        raise ValueError(f'Expected 34 exploratory statistical agreements; found {int(flags.sum())}')
    frame['Included_In_Prioritized_640'] = False
    frame['Review_Status'] = 'EXCLUDED_PENDING_SEQUENCE_LEVEL_AND_MANUAL_ADJUDICATION'
    return frame


def main() -> None:
    print('=' * 78)
    print('STEP 29 — EVIDENCE-GRADED GENE / PATHWAY PRIORITIZATION AND ECM REVIEW')
    print('=' * 78)
    print('No statistical reruns, automatic remapping, or new gene replications')

    print('\n=== STEP 1: LOAD EXISTING PHASE 2 / PHASE 3 DATA ===')
    input_data = {name: read(name) for name in INPUTS}

    print('\n=== STEP 2: VERIFY & RANK 640 REPLICATED GENES ===')
    replicated = verify_replicated_integrated(input_data['integrated_778'])
    genes = rank_genes(replicated)
    print('Gene candidates:', len(genes))
    for name, count in genes['Priority_Tier'].value_counts().items():
        print(f'  {name}: {count}')
    print('Top 10 exact-symbol priorities (descriptive; not clinical biomarkers):')
    print(genes.loc[genes['Priority_Tier'].eq('A_EXACT_SYMBOL_STRONG'),
                    ['Gene_Symbol','Conservative_Min_Abs_log2FC_3_Models','Adjusted_FDR']]
          .head(10).to_string(index=False))

    print('\n=== STEP 3: PRIORITIZE DIRECT PATHWAY NAME AGREEMENT ===')
    all_pathways, replicated_pathways = verify_and_rank_pathways(input_data['discovery_pathways_156'])
    print('Same-direction significant exact-name pathway comparisons:', len(replicated_pathways))
    print('Note: gene-set editions differ; pathway counts are not independent biological mechanisms')

    print('\n=== STEP 4: REVIEW FIVE THEMES, EMPHASIZING ECM ===')
    themes = theme_summary(input_data['theme_evidence_5'], all_pathways)
    ecm_original, ecm_validation = ecm_review(all_pathways, input_data['validation_classified_terms'])
    print(themes[['Theme','Exact_Name_Same_Direction_Significant_Terms',
                  'Validation_Significant_Keyword_Classified_Terms_Expected_Direction',
                  'Validation_Significant_Keyword_Classified_Terms_Opposite_Direction']]
          .to_string(index=False))
    print('ECM discovery term rows:', len(ecm_original))
    print('ECM significant keyword-matched validation term rows:', len(ecm_validation))
    print('ECM exact-name term statuses:')
    print(ecm_original['Comparison_Status'].value_counts().to_string())
    if not ecm_validation.empty:
        print('ECM independently enriched terms by keyword (descriptive):')
        print(ecm_validation[['Library','Direction','Pathway','BH_FDR']].head(15).to_string(index=False))

    print('\n=== STEP 5: SEGREGATE 39 UNRESOLVED / 34 EXPLORATORY GENES ===')
    pending = verify_exploratory(input_data['unresolved_candidates_39'], set(genes['Gene_Symbol']))
    print('Excluded pending genes:', len(pending))
    print('Exploratory statistical agreements, NOT added:', 34)

    print('\n=== STEP 6: SAVE TRACEABLE OUTPUTS ===')
    OUT.mkdir(parents=True, exist_ok=True)
    outputs = {
        'Step29_All_640_Replicated_Gene_Priorities.csv': genes,
        'Step29_Top40_Genes.csv': genes.head(40),
        'Step29_Concordant_Exact_Name_Pathways.csv': replicated_pathways,
        'Step29_Five_Theme_Evidence_Matrix.csv': themes,
        'Step29_ECM_Original_Term_Comparison.csv': ecm_original,
        'Step29_ECM_Independent_Keyword_Terms.csv': ecm_validation,
        'Step29_39_Exploratory_Genes_EXCLUDED.csv': pending,
    }
    for name, frame in outputs.items():
        dest = OUT / name
        frame.to_csv(dest, index=False)
        print(f'Saved: {name} ({len(frame):,} rows)')
    source_manifest = pd.DataFrame([{
        'Input': name, 'File': str(path), 'Bytes': path.stat().st_size, 'SHA256': sha256(path)
    } for name, path in INPUTS.items()])
    source_manifest.to_csv(OUT/'Step29_Input_SHA256_Manifest.csv', index=False)

    report = {
        'Step': 29,
        'Generated_UTC': datetime.now(timezone.utc).isoformat(),
        'Discovery_robust_genes': 778,
        'Replicated_exact_symbol': 591,
        'Replicated_historical_symbol_provisional': 49,
        'Replicated_total_provisional_unchanged': 640,
        'Strong_replicated_total': 349,
        'Ranked_gene_tiers': {str(k): int(v) for k,v in genes['Priority_Tier'].value_counts().items()},
        'Discovery_pathway_terms': 156,
        'Same_direction_BH_significant_exact_name_pathways': len(replicated_pathways),
        'Five_theme_rows': len(themes),
        'ECM_discovery_terms': len(ecm_original),
        'ECM_validation_significant_keyword_terms_up': int(ecm_validation['Direction'].eq('UP').sum()) if len(ecm_validation) else 0,
        'ECM_validation_significant_keyword_terms_down': int(ecm_validation['Direction'].eq('DOWN').sum()) if len(ecm_validation) else 0,
        'Pending_manual_review_genes_excluded': 39,
        'Exploratory_statistical_agreements_excluded': 34,
        'No_new_statistics_performed': True,
        'No_new_genes_accepted': True,
        'No_clinical_biomarker_claim': True,
        'Limitations': [
            'Ranked genes are discovery-selected and prioritized descriptively, not prospectively validated biomarkers',
            '49 historical-symbol gene matches remain sequence-unverified',
            '34 exploratory gene agreements among 39 unresolved cases remain excluded',
            'Exact same-name pathway comparison does not imply identical pathway gene members across releases',
            'Keyword-based theme comparison is NOT a formal theme-level statistical test',
            'ECM pathway-direction discrepancy requires manual examination of specific genes and pathway terms',
            'ORA over-representation of an UP/DOWN gene list does not prove biological activation or suppression',
        ],
        'Inputs_SHA256': {str(r.Input): str(r.SHA256) for r in source_manifest.itertuples(index=False)},
    }
    (OUT / 'Step29_Report.json').write_text(json.dumps(report, indent=2, ensure_ascii=False), encoding='utf-8')
    notes = """STEP 29 — SCIENTIFIC INTERPRETATION AND PRIORITIZATION

Gene priorities are DESCRIPTIVE. Tiers A/B are exact historical-symbol matches;
C/D are HGNC/probe-annotation-supported historical names without sequence-level validation.
Strong means validation FDR < 0.05 in both models and |log2FC| >= 1 in both.
Within tiers, ranks use the smallest absolute log2FC across discovery + both validation
models (descending), then the worse validation FDR (ascending). These are not
probabilities, validated biomarker scores, or causal importance estimates.

Pathways are ranked by independent validation BH-FDR (ascending), then discovery FDR,
and validation gene overlap, restricted to same-direction significant within-library
exact-name comparisons. Pathway database releases differ; term membership is not verified.

ECM is deliberately inspected separately because Step27 keyword groupings had mixed
expected/opposite-direction enrichment. The separate ECM tables distinguish original
pathway comparisons from independently enriched keyword-matched terms. Keyword
counts are NOT a theme-level FDR test.

All 39 pending mappings, including the 34 exploratory statistical agreements, remain
outside the 640-gene analysis until sequence specificity and gene identity are reviewed.
"""
    (OUT / 'Step29_README.txt').write_text(notes, encoding='utf-8')
    print('Saved: Step29_Report.json, Step29_README.txt, Step29_Input_SHA256_Manifest.csv')

    print('\n'+'=' * 78)
    print('FINAL STEP 29 REPORT')
    print('=' * 78)
    print('Original robust discovery genes: 778')
    print('Prioritized gene replications: 640 (exact 591; historical provisional 49)')
    print('Strong provisional replications: 349')
    print('Same-direction significant exact-name pathway comparisons:', len(replicated_pathways))
    print('Original ECM pathway terms investigated:', len(ecm_original))
    print('ECM significant keyword-classified validation terms — UP:', int(ecm_validation['Direction'].eq('UP').sum()) if len(ecm_validation) else 0,
          'DOWN:', int(ecm_validation['Direction'].eq('DOWN').sum()) if len(ecm_validation) else 0)
    print('Unresolved candidates excluded: 39 (exploratory statistical agreement: 34)')
    print('New replications accepted: 0')
    print('Output files: 7 CSV tables + manifest CSV + JSON + README')
    print('Results directory:', OUT)
    print('STEP 29 COMPLETED — NEXT: SCIENTIFIC SYNTHESIS AND FIGURES (STEP 30)')


if __name__ == '__main__':
    main()
