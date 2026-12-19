"""Audit linear two-port PSMILES against the official PolyBench v2 raw property tables."""
import argparse,csv,io,json,math,re,zipfile,hashlib
from pathlib import Path
from functools import lru_cache
from collections import Counter,defaultdict
from rdkit import Chem,rdBase

@lru_cache(50000)
def parse(s):
    p=Chem.SmilesParserParams();p.parseName=False
    m=Chem.MolFromSmiles(s,p) if s else None
    if m:
        for a in m.GetAtoms():
            a.SetAtomMapNum(0)
            if a.GetAtomicNum()==0:a.SetIsotope(0)
    return m

def ports(m):
    ps=tuple(a.GetIdx() for a in m.GetAtoms() if a.GetAtomicNum()==0)
    return ps if len(ps)==2 and len(Chem.GetMolFrags(m))==1 and all(m.GetAtomWithIdx(i).GetDegree()==1 for i in ps) else ()

def el(m):
    ct=Counter(a.GetAtomicNum() for a in m.GetAtoms() if a.GetAtomicNum())
    g=math.gcd(*ct.values())
    return tuple(sorted((k,v//g) for k,v in ct.items())) if g else ()

@lru_cache(50000)
def key(s,n=0):
    m=parse(s)
    if m is None:return None,None
    if n:
        ps=ports(m)
        if not ps:return None,None
        p=Chem.MolzipParams();p.label=Chem.MolzipLabel.Isotope
        chain=None
        try:
            for j in range(n):
                c=Chem.Mol(m)
                c.GetAtomWithIdx(ps[0]).SetIsotope(j+1)
                c.GetAtomWithIdx(ps[1]).SetIsotope((j+1)%n+1)
                chain=c if chain is None else Chem.CombineMols(chain,c)
            m=Chem.molzip(chain,p);Chem.SanitizeMol(m)
            if any(a.GetAtomicNum()==0 for a in m.GetAtoms()):return None,None
        except (RuntimeError,ValueError):return None,None
    return Chem.MolToSmiles(m,isomericSmiles=True),Chem.MolToSmiles(m,isomericSmiles=False)

def readbench(path):
    if path.is_dir():
        for f in sorted(path.rglob('*.csv'), key=lambda f:f.name):yield f.name,f.read_bytes()
    else:
        with zipfile.ZipFile(path) as z:
            for n in sorted(z.namelist(),key=lambda n:n.rsplit('/',1)[-1]):
                if '/raw/' in n and n.lower().endswith('.csv'):yield n.rsplit('/',1)[-1],z.read(n)

def audit(rows,bench):
    index=defaultdict(list);hits=defaultdict(set);counter=Counter();files={};digest=hashlib.sha256()
    unresolved=defaultdict(set)
    for r in rows:
        s=r['psmiles'].strip();m=parse(s)
        if m is None or not ports(m):raise ValueError('Invalid candidate: '+r['sample_id'])
        index[el(m)].append((r['sample_id'],s,m.GetNumHeavyAtoms()))
    for name,b in readbench(bench):
        rr=csv.DictReader(io.StringIO(b.decode('utf-8-sig'),newline=''))
        cols=[f for f in (rr.fieldnames or []) if re.sub('[^a-z0-9]','',f.lower()) in {'smiles','csmiles','psmiles','wpsmiles','polymersmiles','canonicalsmiles','repeatunitsmiles'}]
        if not cols:continue
        digest.update(b);counts=Counter()
        for i,r in enumerate(rr,2):
            counts['rows']+=1
            for c in cols:
                s=(r.get(c) or '').strip()
                if not s:continue
                counts['strings']+=1;m=parse(s)
                if m is None:counts['unparsed']+=1;continue
                ps=ports(m);n=m.GetNumHeavyAtoms()
                if not ps:counts['not_linear_2port']+=1
                for sid,t,k in index.get(el(m),()):
                    rt,rc=key(s);ct,cc=key(t);mode=None
                    if rt==ct:mode='canonical_exact'
                    elif rc==cc:mode='same_connectivity_stereo_review'
                    if mode!='canonical_exact' and ps:
                        common=2*math.lcm(n,k);ka,kb=common//n,common//k
                        if max(ka,kb)<=12:
                            counts['periodic_comparisons']+=1;at,ac=key(s,ka);bt,bc=key(t,kb)
                            if at is None or bt is None:counts['periodic_graph_failures']+=1;unresolved[sid].add(name)
                            if at and at==bt:mode='periodic_exact'
                            elif ac and ac==bc:mode='same_connectivity_stereo_review'
                        else:counts['candidate_repeat_ratio_over_limit']+=1
                    if mode:hits[sid].add((name,i,mode,s))
        files[name]=dict(counts);counter.update(counts)
    if len(files)!=39 or counter['rows']!=42169:
        raise ValueError(f'Expected 39 PolyBench v2 raw tables and 42,169 rows, found {len(files)} / {counter["rows"]}')
    category=Counter();details={}
    for r in rows:
        sid=r['sample_id'];hh=sorted(hits[sid])
        exact={n for n,_,m,_ in hh if m.endswith('exact')}
        review={n for n,_,m,_ in hh if m.endswith('review')}
        flag=('overlap_exact_structure' if exact else 'same_connectivity_stereo_review' if review else
              'periodic_graph_review' if unresolved[sid] else 'no_match_in_screened_polybench')
        r['polybench_overlap_status']=flag;r['polybench_exact_tasks']=' | '.join(sorted(exact))
        r['polybench_stereo_review_tasks']=' | '.join(sorted(review-exact))
        r['polybench_periodic_graph_review_tasks']=' | '.join(sorted(unresolved[sid]))
        category[flag]+=1
        if hh:details[sid]=[dict(task=x[0],csv_line=x[1],match=x[2]) for x in hh]
    return dict(dataset='PolyBench v2',doi='10.6084/m9.figshare.30917717.v2',rdkit_version=rdBase.rdkitVersion,
                rules='Canonical isomeric graph; same-size cyclic periodic oligomer graph (up to 12 repeats); stereochemistry-insensitive-only hits excluded for review. Non-two-port inputs checked only for direct graph identity.',
                counts=dict(category),benchmark=files,benchmark_totals=dict(counter),
                sorted_raw_csv_sha256=digest.hexdigest(),matches=details)
def write(path,rows,fields):
    with open(path,'w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=fields,lineterminator='\n');w.writeheader();w.writerows(rows)
if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('candidates',type=Path)
    ap.add_argument('benchmark',type=Path);ap.add_argument('--out-prefix',default='polyimide_polybench_audit')
    a=ap.parse_args()
    with a.candidates.open(encoding='utf-8-sig',newline='') as f:rows=list(csv.DictReader(f))
    assert rows and len(rows)==len({r['sample_id'] for r in rows})
    rep=audit(rows,a.benchmark);fields=list(rows[0])
    write(a.out_prefix+'_annotated.csv',rows,fields)
    write(a.out_prefix+'_no_match.csv',[r for r in rows if r['polybench_overlap_status']=='no_match_in_screened_polybench'],fields)
    Path(a.out_prefix+'_summary.json').write_text(json.dumps(rep,indent=2,ensure_ascii=False)+'\n',encoding='utf-8')
    print(rep['counts'])

