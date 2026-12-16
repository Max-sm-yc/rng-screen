"""Offline screening for seeded sequences. See README.md for scope."""
import argparse
import csv
import hashlib
import io
import json
import re
from collections import defaultdict
from pathlib import Path
from zipfile import ZipFile

import numpy as np
from openpyxl import load_workbook
from openpyxl.utils import get_column_letter
from scipy.spatial import cKDTree
from scipy.special import ndtri
from scipy.optimize import linprog

def r_uniform(seed, count):
    """R's default seeded MT19937 with one 32-bit uniform output per draw."""
    mask = 2**32 - 1
    for _ in range(51):
        seed = (69069 * seed + 1) & mask
    state = []
    for _ in range(624):
        seed = (69069 * seed + 1) & mask
        state.append(seed)
    rng = np.random.RandomState()
    rng.set_state(("MT19937", np.array(state, dtype=np.uint32), 624, 0, 0))
    return rng.randint(0, 2**32, size=count, dtype=np.uint32) / 2**32


def r_normal(seed, count):
    """R's default inversion transform for normal draws."""
    pairs = r_uniform(seed, count * 2).reshape(-1, 2)
    return ndtri((np.floor(pairs[:, 0] * 2**27) + pairs[:, 1]) / 2**27)


DEFAULT = sorted(set(range(101)) | {111,123,321,420,555,666,777,888,999,
    1000,1234,1337,2020,2021,2022,2023,2024,2025,2026,2027,5489,12345})
LIMIT = 128 * 1024**2
FORMATS = {'.xlsx','.csv','.tsv'}
DISCLOSED = re.compile(r'\b(?:simulated|simulation|synthetic|bootstrap|permutation|monte carlo|dummy data)\b', re.I)


def streams(seed,n):
    yield 'RandomState.uniform', np.random.RandomState(seed).random_sample(n)
    yield 'RandomState.normal', np.random.RandomState(seed).standard_normal(n)
    yield 'PCG64.uniform', np.random.default_rng(seed).random(n)
    yield 'PCG64.normal', np.random.default_rng(seed).standard_normal(n)
    yield 'R.uniform', r_uniform(seed,n)
    yield 'R.normal', r_normal(seed,n)


def unit(a):
    a = a - a.mean(axis=-1,keepdims=True)
    return a / np.maximum(np.linalg.norm(a,axis=-1,keepdims=True),1e-100)


def fit(x,y,q):
    # Fit on discovery cells only. Repeated extremes may be censoring.
    low,high = float(y.min()),float(y.max())
    if (y==low).sum()<2: low = None
    if (y==high).sum()<2: high = None
    mask = (y!=low) & (y!=high)
    if mask.sum()<7:
        low=high=None
        mask=np.ones(len(y),bool)
    X = np.column_stack([np.ones(mask.sum()),x[mask]])
    Y = y[mask]
    beta = np.linalg.lstsq(X,Y,rcond=None)[0]
    def predict(z,b):
        v = b[0]+b[1]*z
        if low is not None: v=np.maximum(low,v)
        if high is not None: v=np.minimum(high,v)
        return v
    if q:
        # Minimize worst residual in units of rounding steps.
        A=np.vstack([X,-X])
        result=linprog([0,0,1],A_ub=np.c_[A,-np.ones(len(A))],
                       b_ub=np.r_[Y,-Y]/q,bounds=(None,None),method='highs')
        if result.success: beta=result.x[:2]*q
        best=np.max(abs(predict(x,beta)-y))
        for d in range(10):
            b=beta.round(d)
            if np.max(abs(predict(x,b)-y))<=max(.500001*q,best*1.02):
                beta=b
                break
    return beta, low,high,lambda z:predict(z,beta)


def candidate(y,x,train,short):
    a=y[:train]
    q=next((10.**-d for d in range(9)
            if np.max(abs(a-a.round(d)))<1e-11),0.)
    if np.std(a)<max(6*q,1e-10): return
    beta,lo,hi,predict=fit(x[:train],a,q)
    tol=max(q*.82,1e-11,abs(beta[1])*1e-10)
    if abs(beta[1])<6*tol: return
    p=predict(x)
    # Infer late clipping only from a separate calibration tail.
    # The fixed validation block is never used to choose the bounds.
    if not short and len(y)>=72:
        tail=y[train+24:]
        raw=p[train+24:]
        lower,upper=float(tail.min()),float(tail.max())
        if lo is None and np.sum((tail==lower)&(raw<lower-tol))>=3:
            lo=lower
            p=np.maximum(p,lo)
        if hi is None and np.sum((tail==upper)&(raw>upper+tol))>=3:
            hi=upper
            p=np.minimum(p,hi)
    err=abs(y-p)
    ok=err<=tol
    check=len(y) if short else train+24
    if not ok[:check].all(): return
    stop=int(np.argmax(~ok)) if not ok.all() else len(ok)
    if len(np.unique(y[train:check])) < (4 if short else 12): return
    # Require informative holdout predictions away from fitted clip bounds.
    inner=(p!=lo)&(p!=hi)
    if inner[train:check].sum() < (4 if short else 16): return
    rounded=p.round(int(round(-np.log10(q)))) if q else p
    exact=abs(rounded-y)<=max(1e-11,abs(beta[1])*1e-10)
    if exact[train:check].mean()<.65 or exact[:check].mean()<.75: return
    return dict(n=stop,fit_n=train,check_n=check-train,
        check_exact=int(exact[train:check].sum()),exact=int(exact[:stop].sum()),
        max_error=float(err[:stop].max()),tolerance=float(tol),
        intercept=float(beta[0]),scale=float(beta[1]),lower=lo,upper=hi,step=q)


class Bank:
    def __init__(self,seeds=DEFAULT,offset=1024):
        self.offset=offset
        self.keys=[]
        self.data=[]
        for seed in seeds:
            for name,z in streams(seed,offset+32):
                self.keys.append((name,seed))
                self.data.append(z)
        self.data=np.asarray(self.data)
        self.trees={}

    def tree(self,k):
        if k not in self.trees:
            windows=np.lib.stride_tricks.sliding_window_view(self.data,k,axis=1)
            self.trees[k]=cKDTree(unit(windows[:,:self.offset+1].reshape(-1,k)))
        return self.trees[k]

    def scan(self,y):
        short=len(y)<48
        if len(y)<12: return
        k=8 if short else 12
        train=min(14,len(y)-4) if short else 24
        starts=[0] if short else sorted({0,1,len(y)-48,*range(0,len(y)-47,32)})
        starts=np.asarray([s for s in starts if s+train+24<=len(y) or short])
        anchors=np.lib.stride_tricks.sliding_window_view(y,k)[starts]
        good=(np.ptp(anchors,axis=1)>1e-10)
        starts=starts[good]
        if not len(starts): return
        u=unit(anchors[good])
        # Nearest signed shape, independent of location and scale.
        dist,idx=self.tree(k).query(np.vstack([u,-u]),distance_upper_bound=.115)
        covered=0
        for j,s in enumerate(starts):
            if s<covered: continue
            for i in (j,j+len(starts)):
                if not np.isfinite(dist[i]): continue
                row,off=divmod(int(idx[i]),self.offset+1)
                name,seed=self.keys[row]
                x=self.data[row,off:]
                if len(x)<min(48,len(y)-s): continue
                if not short and len(y)-s>len(x):
                    # Reject poor shapes before regenerating a long stream.
                    if abs(np.corrcoef(y[s:s+train],x[:train])[0,1])<.90: continue
                    x=next(v for key,v in streams(seed,off+len(y)-s) if key==name)[off:]
                hit=candidate(y[s:s+len(x)],x[:len(y)-s],train,short)
                if hit:
                    covered=int(s)+hit['n']
                    yield dict(hit,start=int(s),engine=name,seed=seed,offset=off,short=short)
                    break
        if not short:
            yield from grid_matches(y,starts)


def grid_matches(y,starts):
    # Legacy default stream plus unknown per-cell half-unit baseline.
    z=np.random.RandomState(5489).random(4097+len(y))
    order=np.argsort(z[:4097]%.5)
    sorted_z=z[order]%.5
    covered=0
    for s in starts:
        if s<covered: continue
        target=y[s]%.5
        left,right=np.searchsorted(sorted_z,[target-1e-11,target+1e-11])
        offsets=order[left:right]
        for off in offsets:
            e=abs((z[off:off+len(y)-s]-y[s:]+.25)%.5-.25)
            failures=np.flatnonzero(e>1e-11)
            n=int(failures[0]) if len(failures) else len(e)
            if n>=48 and len(np.unique(y[s+24:s+48]))>=12:
                covered=int(s)+n
                yield dict(start=int(s),n=n,engine='RandomState.uniform',seed=5489,
                    offset=int(off),grid=.5,fit_n=24,check_n=24,check_exact=24,
                    exact=n,max_error=float(e[:n].max()),tolerance=1e-11,short=False)
                break


def checked(raw):
    archive=ZipFile(io.BytesIO(raw))
    if len(archive.infolist())>10000 or sum(f.file_size for f in archive.infolist())>LIMIT:
        raise ValueError('archive exceeds expansion limit')
    return archive


def tables(name,raw):
    ext=Path(name).suffix.lower()
    if ext=='.xlsx':
        checked(raw).close()
        book=load_workbook(io.BytesIO(raw),read_only=True,data_only=True)
        try:
            for sheet in book:
                sheet.reset_dimensions()
                yield sheet.title,sheet.iter_rows(values_only=True)
        finally: book.close()
    else:
        yield 'data',csv.reader(io.StringIO(raw.decode('utf-8-sig')),delimiter=',' if ext=='.csv' else '\t')


def runs(rows):
    active={}
    labels={}
    for r,row in enumerate(rows,1):
        if r>1100000 or len(row)>16384: raise ValueError('table too large')
        live=set()
        for c,v in enumerate(row,1):
            try:
                if isinstance(v,bool): continue
                f=float(v)
                if not np.isfinite(f) or abs(f)>1e30: continue
            except (TypeError,ValueError):
                if isinstance(v,str) and v.strip(): labels[c]=bool(DISCLOSED.search(v.replace('_',' ')))
                continue
            live.add(c)
            if c not in active: active[c]=(r,[],labels.get(c,False))
            active[c][1].append(f)
        for c in sorted(active.keys()-live):
            yield c,*active.pop(c)
    for c in sorted(active): yield c,*active[c]


def corroborated(group):
    used=set()
    cols=set()
    for h in sorted(group,key=lambda h:-h['n']):
        i=h['offset']
        span=set(range(i,i+h['n']))
        if h['column'] not in cols and not used.intersection(span):
            cols.add(h['column'])
            used.update(span)
    return len(cols)>=3 and len(used)>=36


def screen(name,raw,bank):
    hits=[]
    audit=dict(file=name,sha256=hashlib.sha256(raw).hexdigest(),runs=0,
               too_short=0,context_suppressed=0,unconfirmed_short=0,sheets=0)
    for sheet,rows in tables(name,raw):
        audit['sheets']+=1
        groups=defaultdict(list)
        for c,r,values,label in runs(rows):
            if len(values)<12:
                audit['too_short']+=1
                continue
            audit['runs']+=1
            for h in bank.scan(np.asarray(values)):
                col=get_column_letter(c)
                first=r+h.pop('start')
                h.update(sheet=sheet,column=col,cells=f"{col}{first}:{col}{first+h['n']-1}")
                if label or DISCLOSED.search(re.sub('_',' ',name+' '+sheet)):
                    audit['context_suppressed']+=1
                elif h['short']: groups[h['engine'],h['seed']].append(h)
                else: hits.append(h)
        for group in groups.values():
            if corroborated(group): hits.extend(group)
            else: audit['unconfirmed_short']+=len(group)
    audit['hits']=len(hits)
    return audit,hits


def batch(source,out,bank):
    out.mkdir(parents=True,exist_ok=True)
    review=[]
    log=[]
    seen=set()
    def process(name,data):
        digest=hashlib.sha256(data).hexdigest()
        key=(digest,bool(DISCLOSED.search(name.replace('_',' '))))
        if key in seen:
            log.append(dict(file=name,duplicate=digest))
            return
        audit,hits=screen(name,data,bank)
        log.append(audit)
        if hits:
            review.append(dict(file=name,sha256=digest,matched_cells=sum(h['n'] for h in hits),
                               evidence=hits))
        seen.add(key)
    paths=sorted(p for p in source.rglob('*') if p.is_file()) if source.is_dir() else [source]
    for p in paths:
        name=str(p.relative_to(source.parent if source.is_file() else source))
        ext=p.suffix.lower()
        if p.parent.resolve()==out.resolve() and p.name in ('review.json','audit.json'): continue
        try:
            if p.is_symlink() or ext not in FORMATS|{'.zip'}:
                log.append(dict(file=name,skipped='unsupported or symlink'))
                continue
            if p.stat().st_size>LIMIT: raise ValueError('file exceeds size limit')
            raw=p.read_bytes()
            if ext=='.zip':
                with checked(raw) as archive:
                    for f in archive.infolist():
                        if f.is_dir(): continue
                        member=name+'!'+f.filename
                        if Path(f.filename).suffix.lower() not in FORMATS:
                            log.append(dict(file=member,skipped='unsupported member'))
                            continue
                        try: process(member,archive.read(f))
                        except Exception as exc: log.append(dict(file=member,error=type(exc).__name__))
            else: process(name,raw)
        except Exception as exc: log.append(dict(file=name,error=type(exc).__name__))
    review.sort(key=lambda r:-r['matched_cells'])
    for filename,obj in [('review',review),('audit',dict(seeds=sorted({s for _,s in bank.keys}),
                          max_offset=bank.offset,numpy=np.__version__,files=log))]:
        path=out/(filename+'.json')
        tmp=path.with_suffix('.tmp')
        tmp.write_text(json.dumps(obj,indent=2,allow_nan=False)+'\n',encoding='utf8')
        tmp.replace(path)
    return review,log


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input',type=Path)
    parser.add_argument('--out',type=Path,default=Path('results'))
    parser.add_argument('--seeds',help='comma-separated replacement seed list')
    parser.add_argument('--offset',type=int,default=1024)
    args=parser.parse_args()
    if not args.input.exists() or args.offset<16: parser.error('need input and offset >=16')
    seeds=sorted(set(map(int,args.seeds.split(',')))) if args.seeds else DEFAULT
    review,log=batch(args.input,args.out,Bank(seeds,args.offset))
    errors=sum('error' in item for item in log)
    print(f'{len(review)} files for review, {errors} errors. See {args.out}/audit.json')
    raise SystemExit(1 if errors else 0)
