"""Step92B: matched-budget signed differential networks, old development data only.
This is a prototype, not a significance test, final algorithm lock or performance evaluation.
"""
import argparse, csv, datetime, hashlib, io, json, zipfile
from pathlib import Path, PureWindowsPath
import numpy as np
import networkx as nx
import Step92A_Develop_Reproducibility_Edge_Scores_v2 as prev

PHASE = Path(__file__).resolve().parent.parent
ARCHIVE_SHA = 'c97af43678c3a0062b246720b47a80da69caf3d6e7f8054bd11d3686e4ed3b6d'
REPORT_SHA = '7a424c454a569bf849dcf058c41c12fc1fd76b1a5e15ee14598ec4582c44dff0'
SCRIPT_A_SHA = '6443f484584ee96f9e5b13d42ec8cc516a8ac59206941091835ca40ae4e80ed3'
SEED = 9202026
RESOLUTION = 1.0
SIGN_BUDGET = 4995  # 1% of all 499500 possible undirected edges per direction
require, sha, digest = prev.require, prev.sha, prev.digest


def verify_archive(path):
    require(sha(path)==ARCHIVE_SHA,'Step92A archive hash differs from reviewed upload')
    with zipfile.ZipFile(path) as z:
        require(len(z.namelist())==len(set(z.namelist())), 'Duplicate archive names')
        require(set(z.namelist())=={'Step92A_Report.json','Step92A_Prototype_Design.md'},'Unexpected archive members')
        rb=z.read('Step92A_Report.json'); require(digest(rb)==REPORT_SHA,'Step92A report hash mismatch')
        r=json.loads(rb)
        require(set(r['output_hashes'])=={'Step92A_Prototype_Design.md'},'Unexpected output manifest')
        for n,h in r['output_hashes'].items(): require(digest(z.read(n))==h,'Manifest mismatch '+n)
    require(r['status']=='COMPLETE_DEVELOPMENT_EDGE_PROTOTYPE_REVIEW_REQUIRED','Unexpected Step92A status')
    require(r['source_archive_sha256']==prev.ARCHIVE_SHA and r['old_pair_metadata_archive_sha256']==prev.METADATA_SHA,'Source lineage mismatch')
    require(r['old_pair_metadata_member_sha256']==prev.METADATA_MEMBER_SHA,'Metadata member lineage mismatch')
    require(r['GSE32863_unmatched_patients']=={'3023':['T'],'3035':['N']},'Unmatched pair lineage mismatch')
    require(r['script_sha256']==SCRIPT_A_SHA==sha(Path(prev.__file__)),'Step92A source code differs from verified version')
    require(r['genes']==1000 and r['candidate_edges']==499500 and r['lambda_prototype']==1.,'Unexpected Step92A configuration')
    for c,n in prev.COHORTS.items():
        require(r['cohorts'][c]=={'pairs':n,'edges':499500,'valid_jackknife_edges':499500},'Development cohort count mismatch')
    for k in ('primary_cohort_used_for_tuning','holdout_accessed','algorithm_frozen','communities_computed','performance_claim_authorized'):
        require(r[k] is False,'Unexpected upstream status: '+k)
    return r


def verify_sources(r, archive, metadata):
    require(sha(archive)==prev.ARCHIVE_SHA,'Original source archive hash mismatch')
    complete, unmatched=prev.old_pair_metadata(metadata)
    expected={prev.PREFIX+'Selected_1000_Genes.csv'}|{prev.PREFIX+c+'_'+s+'.csv' for c in prev.COHORTS for s in ('Patient_Map','Normal_1000','Tumor_1000')}
    require(set(r['source_member_hashes'])==expected,'Unexpected source members')
    with zipfile.ZipFile(archive) as z:
        for n,h in r['source_member_hashes'].items(): require(digest(z.read(n))==h,'Old source member hash mismatch '+n)
        gs=sorted(row['Gene_Symbol'] for row in prev.rows(z.read(prev.PREFIX+'Selected_1000_Genes.csv')))
        pm=prev.rows(z.read(prev.PREFIX+'GSE32863_Patient_Map.csv'))
        prev.verify_old_pairs(pm,complete)
    require(len(gs)==len(set(gs))==1000,'Original gene order invalid')
    return gs


def load_scores(path, r, genes):
    require(sha(path)==r['local_scores_sha256'],'Local score matrix hash mismatch')
    keys={'genes','i','j','delta1','se1','delta2','se2','sign','se_valid','weakest','robust'}
    with np.load(path,allow_pickle=False) as z:
        require(set(z.files)==keys,'Unexpected NPZ members'); a={k:z[k] for k in keys}
    require(a['genes'].tolist()==genes,'Gene order mismatch')
    i,j=np.triu_indices(len(genes),1)
    require(np.array_equal(a['i'],i) and np.array_equal(a['j'],j),'Edge order mismatch')
    for k in keys-{'genes'}: require(a[k].shape==i.shape,'Invalid score shape '+k)
    for k in ('delta1','delta2'): require(np.isfinite(a[k]).all() and (np.abs(a[k])<=2+1e-12).all(),'Invalid delta '+k)
    for k in ('se1','se2'): require(np.isfinite(a[k]).all() and (a[k]>=0).all(),'Invalid SE '+k)
    sign,valid,weakest,robust=prev.score(a['delta1'],a['delta2'],a['se1'],a['se2'],1.)
    require(np.array_equal(a['sign'],sign) and np.array_equal(a['se_valid'],valid),'Score status mismatch')
    require(np.array_equal(a['weakest'],weakest) and np.array_equal(a['robust'],robust),'Recomputed score mismatch')
    counts={'same_nonzero_direction_edges':int((sign!=0).sum()),'valid_jackknife_both_edges':int(valid.sum()),'unpenalized_positive_weight_edges':int((weakest>0).sum()),'prototype_positive_weight_edges':int((robust>0).sum()),'prototype_positive_direction_edges':int(((robust>0)&(sign==1)).sum()),'prototype_negative_direction_edges':int(((robust>0)&(sign==-1)).sum())}
    for k,v in counts.items(): require(r[k]==v,'Score inventory mismatch '+k)
    return a


def method_scores(a):
    d1,d2=a['delta1'],a['delta2']; mean=(d1+d2)/2
    return {'DISCOVERY_ONLY':(np.sign(d1),np.abs(d1)), 'REPLICATION_ONLY':(np.sign(d2),np.abs(d2)), 'MEAN_SIGNED_EFFECT':(np.sign(mean),np.abs(mean)), 'WEAKEST_CONCORDANT':(a['sign'],a['weakest']), 'REPRODUCIBILITY_PENALIZED':(a['sign'],a['robust'])}


def select(sign,weight,direction,budget):
    require(direction in (-1,1) and budget>=0,'Invalid direction or budget')
    require(sign.shape==weight.shape and np.isfinite(weight).all() and (weight>=0).all(),'Invalid graph scores')
    eligible=np.flatnonzero((sign==direction)&(weight>0))
    # Descending weight; canonical upper-triangle position breaks exact ties.
    order=eligible[np.lexsort((eligible,-weight[eligible]))]
    return order[:budget],len(eligible)


def partition(n,i,j,weight,chosen):
    g=nx.Graph();g.add_nodes_from(range(n))
    g.add_weighted_edges_from((int(i[k]),int(j[k]),float(weight[k])) for k in chosen)
    require(g.number_of_edges()==len(chosen),'Duplicate or missing graph edges')
    if len(chosen):
        communities=nx.community.louvain_communities(g,weight='weight',resolution=RESOLUTION,seed=SEED)
        q=float(nx.community.modularity(g,communities,weight='weight',resolution=RESOLUTION))
    else: communities=[{v} for v in range(n)];q=None
    communities=sorted((sorted(c) for c in communities),key=lambda c:(-len(c),c[0]))
    require(sorted(v for c in communities for v in c)==list(range(n)),'Invalid partition')
    require(all(len(c)==1 for c in communities if any(g.degree(v)==0 for v in c)),'Isolate not singleton')
    labels=np.empty(n,dtype=int)
    for k,c in enumerate(communities,1): labels[c]=k
    return labels,{'Nodes':n,'Selected_Edges':len(chosen),'Isolated_Nodes':len(list(nx.isolates(g))),'Communities_All':len(communities),'Communities_Size_GE2':sum(len(c)>=2 for c in communities),'Largest_Community':max(map(len,communities)),'Connected_Components':nx.number_connected_components(g),'Weighted_Modularity':q}


def build(a,genes,budget):
    i,j=a['i'],a['j']; summaries=[]; assignments=[]; edges=[]
    for name,(sg,w) in method_scores(a).items():
        for direction in (1,-1):
            chosen,available=select(sg,w,direction,budget)
            labels,s=partition(len(genes),i,j,w,chosen)
            summaries.append(dict(Method=name,Direction=direction,Target_Edges=budget,Available_Edges=available,Shortfall=budget-len(chosen),**s))
            for k,g in enumerate(genes): assignments.append(dict(Method=name,Direction=direction,Gene=g,Community=int(labels[k])))
            for rank,k in enumerate(chosen,1): edges.append(dict(Method=name,Direction=direction,Rank=rank,Gene_A=genes[i[k]],Gene_B=genes[j[k]],Weight=float(w[k]),Delta_GSE19804=float(a['delta1'][k]),Delta_GSE32863=float(a['delta2'][k])))
    return summaries,assignments,edges


def write_csv(path, rows):
    require(bool(rows),'Empty output '+str(path))
    with path.open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)


def selftest():
    sg=np.array([1,1,-1,1,-1,0]);w=np.array([.5,.5,.9,0.,.1,0.])
    a,n=select(sg,w,1,1);require(a.tolist()==[0] and n==2,'Tie-breaking test failed')
    a,n=select(sg,w,-1,5);require(a.tolist()==[2,4] and n==2,'Shortfall test failed')
    i,j=np.triu_indices(4,1);labels,s=partition(4,i,j,w,np.array([0]));require(labels[0]==labels[1] and s['Isolated_Nodes']==2 and s['Communities_All']==3,'Isolate handling test failed')
    _,s=partition(4,i,j,w,np.array([],dtype=int));require(s['Weighted_Modularity'] is None and s['Communities_All']==4,'Empty graph test failed')
    rng=np.random.default_rng(SEED);n=24;i,j=np.triu_indices(n,1);d1=rng.normal(size=len(i))*.3;d2=d1+rng.normal(size=len(i))*.1;se1=np.full(len(i),.05);se2=se1.copy();sign,valid,weakest,robust=prev.score(d1,d2,se1,se2)
    a=dict(i=i,j=j,delta1=d1,delta2=d2,sign=sign,weakest=weakest,robust=robust);genes=[f'G{k:03}' for k in range(n)]
    b=build(a,genes,15);require(b==build(a,genes,15),'Determinism test failed');require(len(b[0])==10 and len(b[1])==240 and len(b[2])==150,'Graph budget test failed')
    require(all(s['Shortfall']==0 for s in b[0]),'Synthetic graph budget shortfall')
    print('PASS: deterministic ranking, sign separation, budget, shortfall, isolate/empty graph, reproducible partition and all baseline tests',flush=True)


def main():
    ap=argparse.ArgumentParser();ap.add_argument('--self-test',action='store_true');ap.add_argument('--attest-development-only',action='store_true');args=ap.parse_args();selftest()
    if args.self_test:return
    require(args.attest_development_only,'Confirm old development cohorts only; do not use new cohorts')
    base=PHASE/'Results/Step92';pack=base/'Step92B_Community_Review_Package.zip';require(not pack.exists(),'Review package already exists; preserve old output')
    source=base/'Step92A_Development_Review_Package.zip';r=verify_archive(source)
    old=PHASE.parent/'phase 4/Results/Step46/Phase4_GSE19804_GSE32863_Reproducibility_Archive.zip';meta=PHASE.parent/'phase 11/Results/Step84_Final_Review_Package.zip'
    genes=verify_sources(r,old,meta)
    pp=PureWindowsPath(r['local_scores_path']);require(not pp.is_absolute() and not pp.drive and '..' not in pp.parts,'Unsafe local path')
    local=PHASE.joinpath(*pp.parts);a=load_scores(local,r,genes)
    print('PASS: reviewed Step92A archive, old cohort source hashes, gene and edge identities, local scores hash, recomputed weights and counts',flush=True)
    summaries,assignments,edges=build(a,genes,SIGN_BUDGET)
    for s in summaries: print('GRAPH',s,flush=True)
    out=base/('Step92B_Run_'+datetime.datetime.now(datetime.timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ'));out.mkdir(parents=True,exist_ok=False)
    write_csv(out/'Step92B_Graph_Summary.csv',summaries);write_csv(out/'Step92B_Community_Assignments.csv',assignments);write_csv(out/'Step92B_Selected_Edges.csv',edges)
    design='''# Step92B prototype community construction\n\nUse the fixed 1,000-gene development universe only. Construct separate undirected graphs for increased and decreased correlations. Edge weights are nonnegative magnitudes of differential correlations, not expression correlations. Five scores: discovery-only, replication-only, absolute mean signed effect, unpenalized weakest concordant effect, and weakest concordant effect minus cohort-specific jackknife SE (lambda=1). Use 4,995 edges per sign (1% of all possible edges per sign, 2% total), ranked by decreasing score with ties broken by canonical edge index. Never add zero-weight edges to fill a shortfall. All graphs include all genes; isolates are singleton communities. Use the same weighted NetworkX Louvain engine, resolution 1, seed 9202026, for all graphs. Record actual density, isolates, partition and weighted modularity. Modularity across differently weighted graphs is descriptive, not evidence of superior recovery. Positive and negative layers are separate partitions, not a single disjoint signed partition.\n\nStep93 must evaluate truth-known paired simulations with heterogeneous cohort effects, null and non-null edges, heavy tails, sample-size imbalance and known module structure. Compare matched edge budgets and common clustering engine; report shortfalls explicitly, use edge precision/recall, ranking precision-recall, module recovery (with unassigned/isolated genes accounted for), and computation time. Add a two-cohort uncertainty-weighted baseline and investigate established differential network comparators before any performance claim. Step94 will select/freeze parameters on development data and simulations, evaluate on fresh independent simulation seeds, and only then open the GSE140343 holdout. No GSE40419 outcomes as numerical tuning inputs; prior exposure means development is not blinded. No statistical significance, superiority or novelty claim from this construction.\n'''
    (out/'Step92B_Construction_Design.md').write_text(design,encoding='utf-8')
    report=dict(status='COMPLETE_DEVELOPMENT_COMMUNITY_PROTOTYPE_REVIEW_REQUIRED',genes=len(genes),candidate_edges=len(a['i']),methods=5,sign_layers=2,graphs=len(summaries),target_edges_per_sign=SIGN_BUDGET,lambda_prototype=1.0,clustering='NetworkX weighted Louvain',resolution=RESOLUTION,seed=SEED,networkx_version=nx.__version__,numpy_version=np.__version__,graph_summary=summaries,selected_edge_records=len(edges),assignment_records=len(assignments),step92a_archive_sha256=sha(source),step92a_report_sha256=REPORT_SHA,source_archive_sha256=prev.ARCHIVE_SHA,local_scores_sha256=sha(local),script_sha256=sha(Path(__file__)),primary_cohort_used_for_tuning=False,holdout_accessed=False,algorithm_frozen=False,performance_claim_authorized=False,output_hashes={p.name:sha(p) for p in sorted(out.iterdir())})
    (out/'Step92B_Report.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    with zipfile.ZipFile(pack,'x',zipfile.ZIP_DEFLATED) as z:
        for p in sorted(out.iterdir()):z.write(p,p.name)
    print(json.dumps(report,indent=2,allow_nan=False));print('UPLOAD:',pack);print('NEXT: simulation and benchmarking, no holdout access')

if __name__=='__main__':main()
