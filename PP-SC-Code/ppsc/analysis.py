"""Generic reference implementation of the manuscript analysis algorithms.

No instrument items, scoring keys, norms, fitted study parameters, participant
data or original study outputs are included. See METHOD_MAPPING.md.
"""
from functools import lru_cache
import json
import math
from pathlib import Path
import subprocess
import numpy as np
import pandas as pd
from numpy.polynomial.hermite import hermgauss

ALPHAS = [.005, .010, .015, .020, .025, .030, .040, .050]
BOOT_SEED = 42
BOOT_REPS = 1000
CAL_NODES = 31
GRID_STEP, CHECK_STEP = .10, .05
OUT = None

@lru_cache(maxsize=None)
def gh(nodes):
    u, w = hermgauss(nodes)
    return np.sqrt(2) * u, np.log(w / np.sqrt(np.pi))


@lru_cache(maxsize=None)
def prediction_grid(sigma, step):
    # Symmetric trapezoidal quadrature. A common step factor cancels in posterior normalization.
    half = math.ceil(max(8., 8*sigma)/step)
    d = step*np.arange(-half,half+1)
    prior = -.5*(d/sigma)**2
    prior[[0,-1]] -= np.log(2)
    return d,prior


def expit(x):
    return np.exp(-np.logaddexp(0, -x))


def logit_clipped(p):
    p = np.clip(p, .01, .99)
    return np.log(p) - np.log1p(-p)


def lse(x, axis=-1):
    m = x.max(axis=axis, keepdims=True)
    return (m + np.log(np.exp(x - m).sum(axis=axis, keepdims=True))).squeeze(axis)


def tail_arrays(p):
    """Exact upper tails for every suffix and integer target, for each row of p."""
    g, m = p.shape
    tail = np.zeros((g, m + 1, m + 2))
    tail[:, :, 0] = 1
    for i in range(m - 1, -1, -1):
        q = p[:, i, None]
        tail[:, i, 1:] = (1 - q) * tail[:, i + 1, 1:] + q * tail[:, i + 1, :-1]
    return tail


def auc(y, s):
    # npos is integer-valued. Histogram U-statistic is exact, including ties.
    p = np.bincount(s[y], minlength=int(np.max(s))+1)
    n = np.bincount(s[~y], minlength=int(np.max(s))+1)
    return (p @ (np.cumsum(n) - .5 * n)) / (p.sum() * n.sum())


def pair_auc(y, s, ref):
    """Bootstrap each rule and the paired AUC difference to complete scoring."""
    rng = np.random.default_rng(BOOT_SEED)
    estimates, differences = [], []
    for ids in rng.integers(0, len(y), size=(BOOT_REPS, len(y))):
        yy = y[ids]
        if yy.any() and not yy.all():
            a, b = auc(yy, s[ids]), auc(yy, ref[ids])
            estimates.append(a)
            differences.append(a - b)
    return [float(x) for v in (estimates, differences) for x in np.quantile(v, [.025, .975])]


def binary_metrics(v, y):
    tp, fn, fp, tn = (int(x.sum()) for x in (v & y, ~v & y, v & ~y, ~v & ~y))
    n = len(y)
    pe = ((tp + fn) * (tp + fp) + (tn + fp) * (tn + fn)) / n**2
    pc = lambda a, b: 100 * a / b if b else float('nan')
    return dict(TP=tp, FN=fn, FP=fp, TN=tn, N=n, n_pos=tp+fn,
                Sen=pc(tp,tp+fn), Spe=pc(tn,tn+fp), PPV=pc(tp,tp+fp),
                NPV=pc(tn,tn+fn), Accuracy=pc(tp+tn,n), kappa=((tp+tn)/n-pe)/(1-pe) if pe != 1 else float('nan'))


def cramers_v(table):
    t = np.array(table)
    t = t[:,t.sum(axis=0)>0]
    e = np.outer(t.sum(axis=1),t.sum(axis=0))/t.sum()
    return float(np.sqrt((((t-e)**2/e).sum())/(t.sum()*min(np.array(t.shape)-1))))


class Study:
    def __init__(self, scales, calibration, pool_size, *, criterion_a=None,
                 criterion_b=None, features=None, feature_decimals=None):
        """Accept already-keyed, authorized inputs; never read scoring keys.

        scales: list of dicts with indices (pool column positions), responses
        (persons x scale items, 0/1/NaN), threshold (one per person or scalar),
        and an optional name. The first two scales are deterministic controls;
        all remaining scales contribute to the person-level classification.
        Rows must already be eligible and split by the data custodian.
        """
        self.cal = np.asarray(calibration)
        if self.cal.ndim != 1 or self.cal.dtype != bool or not self.cal.any() or self.cal.all():
            raise ValueError('calibration must be a boolean mask with nonempty calibration and validation sets')
        self.val = ~self.cal
        if len(scales) < 3 or not isinstance(pool_size, (int, np.integer)) or pool_size < 1:
            raise ValueError('Supply two control scales, at least one target scale, and a positive pool size')
        n = len(self.cal)
        self.scale_names = [str(s.get('name', f'scale_{i+1}')) for i,s in enumerate(scales)]
        self.names = self.scale_names[2:]
        self.observed = np.ones((n,pool_size), dtype=bool)
        seen = np.zeros(pool_size, dtype=bool)
        self.input_counts, thresholds, scores = [], [], []
        for spec in scales:
            idx = np.asarray(spec['indices'])
            raw = np.asarray(spec['responses'], dtype=float)
            if idx.ndim != 1 or idx.dtype.kind not in 'iu' or len(idx) == 0:
                raise ValueError('indices must be a nonempty integer vector')
            if len(np.unique(idx)) != len(idx) or idx.min() < 0 or idx.max() >= pool_size:
                raise ValueError('indices must be unique positions within the pool')
            if raw.shape != (n,len(idx)) or not np.isin(raw[np.isfinite(raw)], [0,1]).all() or np.isinf(raw).any():
                raise ValueError('responses must be a persons x items matrix of 0, 1 or NaN')
            obs = np.isfinite(raw)
            if not np.array_equal(self.observed[:,idx[seen[idx]]], obs[:,seen[idx]]):
                raise ValueError('Shared items must have consistent missingness across scales')
            self.observed[:,idx] = obs
            seen[idx] = True
            x = raw == 1  # Missing responses score zero during replay.
            threshold = np.broadcast_to(np.asarray(spec['threshold'],float), (n,)).copy()
            if not np.isfinite(threshold).all() or (threshold <= 0).any() or (threshold > len(idx)).any():
                raise ValueError('thresholds must be finite, positive and no greater than scale length')
            thresholds.append(threshold)
            scores.append(x.sum(axis=1))
            self.input_counts.append((idx.copy(),x,obs))
        if not seen.all():
            raise ValueError('pool_size must equal the union of all scale items, including controls')
        # Shape/missingness carrier; this is not a raw-response reconstruction.
        self.raw = np.where(self.observed, 0., np.nan)
        self.original_threshold = np.column_stack(thresholds)
        self.target = np.ceil(self.original_threshold).astype(int)
        self.full_scores = np.column_stack(scores)
        self.truth = self.full_scores[:,2:] >= self.target[:,2:]
        self.truth_any, self.truth_cnt = self.truth.any(axis=1), self.truth.sum(axis=1)
        self.blank = ~self.observed.any(axis=1)
        self.configs = {order:self.make_config(order,np.arange(pool_size)) for order in ('asc','desc')}
        def criterion(value):
            if value is None:
                return None
            value = np.asarray(value)
            if value.shape != (n,) or value.dtype != bool or value.all() or not value.any():
                raise ValueError('External criteria must be nonconstant boolean vectors aligned with the response rows')
            return value.copy()
        self.criterion_a = criterion(criterion_a)
        self.criterion_b = criterion(criterion_b)
        self.features = None if features is None else np.asarray(features,float)
        if self.features is not None and (self.features.ndim != 2 or self.features.shape[0] != n or not np.isfinite(self.features).all()):
            raise ValueError('features must be a finite persons x features matrix')
        self.feature_decimals = feature_decimals
        self.runs, self.records, self.record_keys, self.metric_rows = {}, [], [], []


    def make_config(self, order, item_ids):
        configs = []
        for i, (idx, x, obs) in enumerate(self.input_counts):
            n = obs[self.cal].sum(axis=0)
            p = np.divide(x[self.cal].sum(axis=0),n,out=np.zeros(len(idx)),where=n!=0)
            perm = np.lexsort((item_ids[idx], p if order=='asc' else -p))
            hi = self.cal & (self.full_scores[:,i] >= self.target[:,i])
            lo = self.cal & ~hi
            if min(hi.sum(),lo.sum()) >= 10:
                p1,p0 = (np.clip(x[z].mean(axis=0)[perm],.02,.98) for z in (hi,lo))
            else:
                p1=p0=None
            configs.append((idx[perm],x[:,perm],p[perm],p1,p0))
        return configs

    def fit_sigma(self, rows):
        """Common dispersion from summed scale-specific log marginal likelihoods."""
        counts = []
        for _,x,obs in self.input_counts[2:]:
            xx = x[rows]
            n = obs[rows].sum(axis=0)
            p = np.divide(xx.sum(axis=0),n,out=np.zeros(len(n)),where=n!=0)
            hist = np.bincount(xx.sum(axis=1),minlength=len(n)+1)
            k = np.flatnonzero(hist)
            counts.append((logit_clipped(p),k,hist[k]))
        nodes, prior = gh(CAL_NODES)

        def objective(sigma):
            d = sigma*nodes
            return sum(float(w @ lse(k[:,None]*d - np.logaddexp(0,lp[:,None]+d).sum(axis=0)+prior))
                       for lp,k,w in counts)

        lo,hi = .2,2.
        g = (math.sqrt(5)-1)/2
        a,b = hi-g*(hi-lo),lo+g*(hi-lo)
        fa,fb = objective(a),objective(b)
        for _ in range(34):
            if fa < fb:
                lo,a,fa = a,b,fb
                b = lo+g*(hi-lo)
                fb = objective(b)
            else:
                hi,b,fb = b,a,fa
                a = hi-g*(hi-lo)
                fa = objective(a)
        return (lo+hi)/2

    def estimate(self):
        cal_ids = np.flatnonzero(self.cal)
        self.sigma = self.fit_sigma(cal_ids)
        rng = np.random.default_rng(20261109)
        boot = np.array([self.fit_sigma(rng.choice(cal_ids,size=len(cal_ids),replace=True))
                         for _ in range(BOOT_REPS)])
        self.sigma_ci = np.quantile(boot,[.025,.975]).tolist()
        pd.DataFrame({'sigma':boot}).to_csv(OUT/'sigma_bootstrap.csv',index=False)
        print(f'sigma {self.sigma:.8f}, subject bootstrap {self.sigma_ci}',flush=True)

    @lru_cache(maxsize=256)
    def pp_tables(self, order, scale, sigma, step):
        """Posterior predictions indexed by threshold, prefix length and prefix score."""
        p = self.configs[order][scale][2]
        m = len(p)
        k = np.arange(m+1)
        d, prior = prediction_grid(sigma,step)
        logits = logit_clipped(p)[None,:]+d[:,None]
        norm = np.logaddexp(0,logits).cumsum(axis=1).T
        lp = k[None,:,None]*d - norm[:,None,:] + prior
        w = np.exp(lp-lse(lp)[:,:,None])
        tails = tail_arrays(expit(logits))
        return {t:np.einsum('nkg,gnk->nk',w,tails[:,1:,np.clip(t-k,0,m+1)])
                for t in np.unique(self.target[:,scale])}

    def evaluate(self, mode, order, a=0., sigma=0., alpha0=.05, step=GRID_STEP):
        if mode not in ('countdown','sc','pp','sprt') or order not in ('asc','desc'):
            raise ValueError('Unknown termination rule or item order')
        if mode in ('sc','pp') and not 0 <= a < 1:
            raise ValueError('SC nominal level must be in [0,1)')
        if mode == 'sprt' and not (0 < a < 1 and 0 < alpha0 < 1 and a + alpha0 < 1):
            raise ValueError('SPRT error levels must be positive and sum to less than one')
        if mode == 'pp' and (not np.isfinite(sigma) or sigma <= 0 or step <= 0):
            raise ValueError('PP-SC requires positive sigma and grid step')
        mask = np.zeros(self.raw.shape,bool)
        verdict = np.zeros(self.truth.shape,bool)
        rows = np.arange(len(mask))
        for i,(idx,x,p,p1,p0) in enumerate(self.configs[order]):
            m = len(idx)
            steps = np.arange(1,m+1)
            count = x.cumsum(axis=1)
            gap = self.target[:,i,None]-count
            positive = gap<=0
            negative = gap > m-steps
            if i>=2 and mode in ('sc','pp'):
                r = np.clip(gap,0,m+1)
                if mode=='sc':
                    pr = tail_arrays(p[None,:])[0,steps[None,:],r]
                else:
                    pr = np.empty_like(count,dtype=float)
                    for t,table in self.pp_tables(order,i,sigma,step).items():
                        rows_t = self.target[:,i]==t
                        pr[rows_t] = table[steps[None,:]-1,count[rows_t]]
                negative |= (gap>0) & (gap<=m-steps) & (pr<=a)
            if i>=2 and mode=='sprt' and p1 is not None:
                llr = np.where(x,np.log(p1/p0),np.log((1-p1)/(1-p0))).cumsum(axis=1)
                allowed = (steps<m)&~positive&~negative
                positive |= allowed & (llr>=np.log((1-a)/alpha0))
                negative |= allowed & (llr<=np.log(a/(1-alpha0)))
            assert (positive|negative)[:,-1].all()
            stop = np.argmax(positive|negative,axis=1)
            passed = positive[rows,stop]
            mask[:,idx] |= (steps<=stop[:,None]+1)
            if mode!='sprt' or i<2:
                mask[:,idx] |= passed[:,None]
            if i>=2:
                verdict[:,i-2] = passed
        if mode=='countdown':
            assert np.array_equal(verdict,self.truth)
        if mode in ('sc','pp'):
            assert not (verdict & ~self.truth).any()
        return verdict, mask

    def run(self, mode, order, a=0., sigma=0., alpha0=.05):
        key = (mode,order,a,sigma,alpha0)
        if key not in self.runs:
            v, m = self.evaluate(*key)
            self.runs[key] = (v,m)
            self.record_keys.append(key)
            self.records.append((v,m))
            metrics = binary_metrics(v[self.val].any(axis=1),self.truth_any[self.val])
            self.metric_rows.append(dict(mode=mode,order=order,alpha_or_beta=a,
                                         sigma=sigma,alpha0=alpha0,L=m[self.val].sum(axis=1).mean(),
                                         scale_FN=int((self.truth[self.val]&~v[self.val]).sum()),**metrics))
        return self.runs[key]

    def posterior_offsets(self):
        """Post-hoc full-response summaries. Preserve original S5 omission handling."""
        d, prior = prediction_grid(self.sigma,GRID_STEP)
        out = np.full_like(self.truth,dtype=float,fill_value=np.nan)
        for j,(idx,x,p,_,_) in enumerate(self.configs['asc'][2:]):
            obs = np.isfinite(self.raw[:,idx])
            q = logit_clipped(p)[:,None]+d
            lp = x @ q - obs @ np.logaddexp(0,q) + prior
            weights = np.exp(lp-lse(lp)[:,None])
            out[:,j] = np.where(obs.any(axis=1),weights@d,np.nan)
        return out


def welch_p(rows, rscript):
    if rscript is None:
        from scipy.stats import ttest_ind_from_stats
        return [float(ttest_ind_from_stats(a.mean(), a.std(ddof=1), len(a),
                                          b.mean(), b.std(ddof=1), len(b),
                                          equal_var=False).pvalue) for a,b in rows]
    # Each line supplies group mean, variance and size; no participant data is passed to R.
    src = 'w <- function(a,b,c,d,n,m) { x<-b/n; y<-d/m; t<-(a-c)/sqrt(x+y); df<-(x+y)^2/(x^2/(n-1)+y^2/(m-1)); cat(2*pt(-abs(t), df), "\\n") }\n'
    src += '\n'.join(f'w({a.mean():.17g},{a.var(ddof=1):.17g},{b.mean():.17g},{b.var(ddof=1):.17g},{len(a)},{len(b)})' for a,b in rows)
    proc = subprocess.run([str(rscript),'--vanilla','-'],input=src,text=True,capture_output=True,check=True)
    p = np.fromstring(proc.stdout,sep=' ')
    assert len(p)==len(rows)
    return p.tolist()


def supplement_s6(study, rscript):
    """Group comparisons using optional, custodian-supplied numeric features."""
    factors = study.features
    a, b = study.criterion_a, ~study.criterion_a
    rows, tests = [], []
    for j,v in enumerate([*factors.T,study.truth_cnt]):
        x,y = v[a],v[b]
        tests.append((x,y))
        pooled = np.sqrt(((len(x)-1)*x.var(ddof=1)+(len(y)-1)*y.var(ddof=1))/(len(v)-2))
        decimals = (study.feature_decimals[j] if study.feature_decimals is not None else 2) if j<factors.shape[1] else 2
        summary = lambda z:f'{z.mean():.{decimals}f} ({z.std(ddof=1):.{decimals}f})'
        rows.append([summary(x),summary(y),f'{(x.mean()-y.mean())/pooled:.2f}'])
    v = study.truth_cnt
    vrange = lambda z:f'{np.median(z):.1f} ({z.min()}–{z.max()})'
    pct = lambda z:f'{z.sum()} ({z.mean()*100:.1f})'
    rows += [[vrange(v[a]),vrange(v[b]),'—'],[pct(v[a]>0),pct(v[b]>0),'—']]
    for k in range(study.truth.shape[1]+1):
        rows.append([pct(v[a]==k),pct(v[b]==k),'—'])
    p = welch_p(tests,rscript)
    nbin = [np.bincount(v[z],minlength=study.truth.shape[1]+1) for z in (a,b)]
    binary = lambda y:[[int(y[z].sum()),int((~y[z]).sum())] for z in (a,b)]
    return rows,dict(v_dist=cramers_v(nbin),v_target_count=cramers_v(binary(v>0)),
                     v_criterion_b=cramers_v(binary(study.criterion_b)),welch_p=p)



def analyze(study, output_dir, *, bootstrap_reps=1000, rscript=None, check_quadrature=True):
    """Run the manuscript analysis plan on supplied inputs; export aggregates only.

    This reference script sets a run-specific output directory and bootstrap count;
    do not execute concurrent runs in the same Python process.
    """
    global OUT, BOOT_REPS
    OUT = Path(output_dir)
    BOOT_REPS = int(bootstrap_reps)
    if BOOT_REPS < 2:
        raise ValueError('At least two bootstrap resamples are required')
    OUT.mkdir(parents=True, exist_ok=True)
    assert np.allclose(tail_arrays(np.array([[.04,.04]]))[0,0,1:3],[.0784,.0016])
    st = study
    st.estimate()
    s = st.sigma
    fmt_s = f'{s:.3f}'
    val = st.val
    yt = st.truth[val]
    anyt = yt.any(axis=1)
    for order in ('asc','desc'):
        st.run('countdown',order)
        for a in ALPHAS:
            st.run('sc',order,a)
            for sigma in (.3,.5,.7,s,1.,1.5,2.):
                st.run('pp',order,a,sigma)
        for beta in (.01,.05):
            for alpha0 in (.01,.05,.10,.20):
                st.run('sprt',order,beta,alpha0=alpha0)
        print('Finished grid:',order,flush=True)
    for a in (.002,.001,.0005):
        st.run('sc','asc',a)

    tables = {}
    pct = lambda x:f'{x:.2f}'
    items = lambda x:f'{x:.1f}'
    grid = [('countdown',0.,0.),('sc',.01,0.),('pp',.01,s),('sprt',.01,0.),('sprt',.05,0.)]
    def vm(mode,order,a=0.,sig=0.,a0=.05):
        vv,mm = st.run(mode,order,a,sig,a0)
        return vv[val],mm[val],binary_metrics(vv[val].any(1),anyt)

    t2 = []
    for order in ('asc','desc'):
        for mode,a,sig in grid:
            _,m,q = vm(mode,order,a,sig)
            t2.append([items(m.sum(axis=1).mean()),q['TP'],q['FN'],q['FP'],pct(q['Sen']),pct(q['Spe']),pct(q['Accuracy']),f"{q['kappa']:.3f}"])
    tables['T2'] = t2

    t3,t4,t5 = [],[],[]
    for mode,a,sig in grid[:4]:
        v,m,q = vm(mode,'asc',a,sig)
        p = m.mean(axis=0)
        length = m.sum(axis=1).mean()
        ui,oi20,oi25 = (int(z.sum()) for z in (p<.02,p>.2,p>.25))
        e = length/len(p)
        chi = len(m)*np.sum((p-e)**2/e)
        tor = np.sum(p*p)/length
        t3.append([items(length),ui,pct(ui/st.raw.shape[1]*100),oi20,pct(oi20/st.raw.shape[1]*100),oi25,pct(oi25/st.raw.shape[1]*100),f'{chi:.1f}',f'{tor:.3f}'])
        all_misses = yt & ~v
        failed = anyt & ~v.any(axis=1)
        subset = all_misses & failed[:,None]
        gaps = (st.full_scores[val,2:]-st.original_threshold[val,2:])[subset]
        counts = subset.sum(axis=0)
        top = ' '.join(f'{st.names[i]}:{counts[i]}' for i in np.argsort(-counts,kind='stable') if counts[i])
        t4.append([q['FN'],len(gaps),pct(np.median(gaps)) if len(gaps) else '—',pct(gaps.max()) if len(gaps) else '—',
                   f'{100*(gaps<=2).mean():.1f}' if len(gaps) else '—',f'{100*(gaps>=5).mean():.1f}' if len(gaps) else '—',
                   pct(100*q['FN']/anyt.sum()),top or '—'])
        scale_misses = int(all_misses.sum())
        t5.append([q['FN'],pct(100*q['FN']/anyt.sum()),scale_misses,pct(100*scale_misses/yt.sum())])
    tables.update(T3=t3,T4=t4,T5=t5)

    external = []
    rows = [('full',0.,0.),('countdown',0.,0.)]+[('sc',a,0.) for a in (.005,.01,.02,.05)]+[
        ('pp',.01,s),('pp',.05,s),('pp',.01,.7),('sprt',.01,0.),('sprt',.05,0.)]
    for tab,y in [('T6',st.criterion_a),('T7',st.criterion_b)]:
        if y is None:
            continue
        tables[tab] = []
        for mode,a,sig in rows:
            if mode=='full':
                vv,mm = st.truth,np.ones_like(st.raw,bool)
            else:
                vv,mm = st.run(mode,'asc',a,sig)
            for scope,subset in [('full',np.ones(len(y),bool)),('val',val)]:
                yy,c,ref = y[subset],vv[subset].sum(axis=1),st.truth_cnt[subset]
                L = mm[subset].sum(axis=1).mean()
                q = binary_metrics(c>0,yy)
                point = float(auc(yy,c))
                lo,hi,dl,dh = pair_auc(yy,c,ref)
                external.append(dict(table=tab,scope=scope,mode=mode,alpha_or_beta=a,sigma=sig,L=L,AUC=point,
                                     AUC_lo=lo,AUC_hi=hi,paired_delta=point-auc(yy,ref),delta_lo=dl,delta_hi=dh,**q))
                if scope=='full':
                    tables[tab].append([items(L)]+[f'{q[k]:.1f}' for k in ('Sen','Spe','PPV','NPV')]+[
                        f"{q['kappa']:.3f}",f'{point:.3f} [{lo:.3f}, {hi:.3f}]'])
        print('Finished external criteria:',tab,flush=True)
    pd.DataFrame(external).to_csv(OUT/'external_metrics.csv',index=False)

    def grid_values(mode,order,a,sig=0.):
        _,m,q = vm(mode,order,a,sig)
        L = m.sum(axis=1).mean()
        return [items(L),pct(100*(1-L/st.raw.shape[1])),q['TP'],q['FN'],pct(q['Sen'])]

    tables['S1'] = [grid_values('sc',o,a) for o in ('asc','desc') for a in ALPHAS]
    tables['S2'] = [grid_values('pp',o,a,sig) for o in ('asc','desc') for sig in (.3,.5,.7,s,1.,1.5,2.) for a in ALPHAS]
    vv = [vm(mode,o,a,sig)[0] for mode,o,a,sig in [('countdown','asc',0.,0.),('sc','asc',.01,0.),('pp','asc',.01,s),('sc','desc',.01,0.),('pp','desc',.01,s)]]
    misses = [(yt & ~v).sum(axis=0) for v in vv]
    tables['S3'] = [[cell for fn in misses for cell in (int(fn[j]),pct(100*(1-fn[j]/yt[:,j].sum())))] for j in range(len(st.names))]
    tables['S3'].append([cell for fn in misses for cell in (int(fn.sum()),pct(100*(1-fn.sum()/yt.sum())))])
    tables['S4A'] = [[z[0],z[3]] for a in (.01,.005,.002,.001,.0005) for z in [grid_values('sc','asc',a)]]
    tables['S4B'] = [[items(m.sum(axis=1).mean()),pct(q['Sen']),pct(q['Spe']),q['FP']]
                     for a0 in (.01,.05,.10,.20) for b in (.01,.05) for _,m,q in [vm('sprt','asc',b,0.,a0)]]
    tables['S4C'] = [[pct(q['Spe']),pct(q['PPV']),pct(q['NPV']),q['FP']]
                     for mode,a,sig in grid[:4] for _,_,q in [vm(mode,'asc',a,sig)]]

    ds = st.posterior_offsets()[val]
    sc_asc = vv[1]
    s5a,s5b = [],[]
    for j,x in enumerate([ds[:,j] for j in range(ds.shape[1])]+[ds.ravel()]):
        x = x[np.isfinite(x)]
        lo,hi = np.quantile(x,[.05,.95])
        s5a.append([len(x),f'{x.mean():+.2f}',pct(x.std(ddof=1)),f'{lo:+.2f}',f'{hi:+.2f}'])
        if j<ds.shape[1]:
            a,b = ds[yt[:,j]&~sc_asc[:,j],j],ds[yt[:,j]&sc_asc[:,j],j]
            a,b = a[np.isfinite(a)],b[np.isfinite(b)]
            if len(a) and len(b):
                aa = (np.greater(a[:,None],b).sum()+.5*np.equal(a[:,None],b).sum())/(len(a)*len(b))
            else:
                aa = np.nan
            z = (a.mean()-x.mean())/(x.std(ddof=1)/np.sqrt(len(a))) if len(a)>=2 else np.nan
            s5b.append([int(yt[:,j].sum()),int((yt[:,j]&~sc_asc[:,j]).sum()),
                        f'{a.mean():+.2f}' if len(a) else '—',f'{b.mean():+.2f}' if len(b) else '—',
                        pct(aa) if np.isfinite(aa) else '—',f'{z:+.2f}' if np.isfinite(z) else '—'])
    tables.update(S5A=s5a,S5B=s5b)
    s6_meta = {}
    if st.features is not None and st.criterion_a is not None and st.criterion_b is not None:
        tables['S6'], s6_meta = supplement_s6(st,rscript)

    quad_checks = []
    for order in (('asc','desc') if check_quadrature else ()):
        for sig in (.3,.5,.7,s,1.,1.5,2.):
            for a in ALPHAS:
                v,m0 = st.run('pp',order,a,sig)
                v2,m2 = st.evaluate('pp',order,a,sig,step=CHECK_STEP)
                quad_checks.append(dict(order=order,alpha=a,sigma=sig,
                                        classification_differences=int((v!=v2).sum()),
                                        participants_with_different_items=int((m0!=m2).any(axis=1).sum())))
    assert all(not q['classification_differences'] and not q['participants_with_different_items'] for q in quad_checks),quad_checks
    meta = dict(n=len(st.cal),n_cal=int(st.cal.sum()),n_val=int(val.sum()),ref_pos=int(anyt.sum()),
                scale_ref_pos=int(yt.sum()),n_criterion_a=int(st.criterion_a.sum()) if st.criterion_a is not None else None,
                n_criterion_b=int(st.criterion_b.sum()) if st.criterion_b is not None else None,
                empty_kept=int(st.blank.sum()),sigma=s,sigma_label=fmt_s,sigma_ci=st.sigma_ci,
                sigma_bootstrap=BOOT_REPS,cal_nodes=CAL_NODES,stop_step=GRID_STEP,check_step=CHECK_STEP,quad_checks=quad_checks,**s6_meta)
    (OUT/'table_cells.json').write_text(json.dumps(dict(meta=meta,tables=tables),ensure_ascii=False,indent=2),encoding='utf8')
    pd.DataFrame(st.metric_rows).to_csv(OUT/'validation_metrics.csv',index=False,encoding='utf-8-sig')
    print('Quadrature checks passed:' if quad_checks else 'Quadrature checks not requested:',len(quad_checks),flush=True)
    return dict(meta=meta,tables=tables)
