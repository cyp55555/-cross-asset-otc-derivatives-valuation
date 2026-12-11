"""Market-anchored OTC valuation. All prices are model estimates, not quotes."""
import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.special import ndtr

ROOT = Path(__file__).resolve().parent
M = json.loads((ROOT / 'market_inputs.json').read_text())
TENORS = np.arange(.5, 10.01, .5)
PAR = np.interp(TENORS, M['treasury_tenors'], M['treasury_par_yields_pct']) / 100
N = 1_000_000

def bootstrap(shift=0.):
    ds = [1.]
    for c in PAR / 2:
        ds.append((1-c*sum(ds[1:]))/(1+c))
    ds = np.array(ds)
    assert np.all(ds > 0) and np.all(np.diff(ds) < 0)
    return lambda t: np.exp(np.interp(t, np.r_[0,TENORS], np.log(ds))-shift*np.asarray(t))

D = bootstrap()

def black(s,k,t,r,q,v,put=False):
    d1=(np.log(s/k)+(r-q+v*v/2)*t)/(v*np.sqrt(t)); d2=d1-v*np.sqrt(t)
    call=s*np.exp(-q*t)*ndtr(d1)-k*np.exp(-r*t)*ndtr(d2)
    return call-s*np.exp(-q*t)+k*np.exp(-r*t) if put else call

def paired(x):
    return float(x.mean()),float(x.std(ddof=1)/np.sqrt(len(x)))

def mc(s,k,t,r,q,v,z):
    drift=(r-q-v*v/2)*t; diffusion=v*np.sqrt(t)*z
    return paired(np.exp(-r*t)*(np.maximum(s*np.exp(drift+diffusion)-k,0)+np.maximum(s*np.exp(drift-diffusion)-k,0))/2)

def swap(d=D,start=0,k=.035):
    ts=start+np.arange(.5,5.01,.5); a=.5*d(ts).sum(); f=(d(start)-d(start+5))/a
    flows=N*np.sum(d(ts)*.5*((d(ts-.5)/d(ts)-1)/.5-k))
    return N*a*(f-k),float(flows),f,a

def credit(d=D,n=20,spread=M['credit_oas_bp']/10000,recovery=.4,coupon=.01):
    dt=5/n; t=np.arange(1,n+1)*dt; h=spread/(1-recovery); q=np.exp(-h*t); prev=np.exp(-h*(t-dt))
    prot=N*(1-recovery)*np.sum(d(t)*(prev-q)); prem=N*coupon*dt*np.sum(d(t)*q)
    # CLN: same default model; 4.5% annual coupon paid quarterly while surviving.
    cln=N*(d(5)*q[-1]+.045*dt*np.sum(d(t)*q)+recovery*np.sum(d(t)*(prev-q)))
    return float(prot-prem),float(cln)

def autocall(z,d=D,rho=M['correlation'],vol=(M['vix_pct']/100,M['vxn_pct']/100),spot=(1.,1.),barrier=.65,coupon=.08):
    L=np.linalg.cholesky([[1,rho],[rho,1]]); w=z@L.T; v=np.array(vol); q=np.array([.015,.007]); dates=np.arange(1,4); increments=-np.diff(np.log(d(np.arange(4))))
    def path(sign):
        x=np.array(spot)*np.exp(np.cumsum(increments[None,:,None]-q-v*v/2+sign*w*v,axis=1)); worst=x.min(axis=2); active=np.ones(len(z),bool); pv=np.zeros(len(z)); event=np.full(len(z),3)
        for j,t in enumerate(dates):
            hit=active&(worst[:,j]>=1.); pv[hit]=100*(1+coupon*t)*d(t); event[hit]=j; active[hit]=False
        loss=active&(worst[:,-1]<barrier); pv[active]=100*d(3);pv[loss]=100*worst[loss,-1]*d(3);event[loss]=4
        return pv,event
    a,e=path(1);b,f=path(-1); value,se=paired((a+b)/2)
    return value,se,np.bincount(np.r_[e,f],minlength=5)/(2*len(z))

def run():
    r=-np.log(D(1)); z=np.random.default_rng(42).standard_normal(150000); zz=np.random.default_rng(42).standard_normal((100000,3,2)); zz2=np.random.default_rng(81).standard_normal((100000,3,2)); rows=[]; checks=[]
    def add(name,p,b,se,unit,kind):
        rows.append(dict(instrument=name,pv=p,comparator=b,standard_error=se,unit=unit,check=kind))
        if se>0: checks.append((name,abs(b-p)<=3.5*se))
        elif kind=='cash-flow identity': checks.append((name,abs(b-p)<1e-8))
    s=M['sp500'];v=M['vix_pct']/100; p=black(s,s,1,r,.015,v); b,se=mc(s,s,1,r,.015,v,z); add('SPX equity call',p,b,se,'USD / index unit','analytic vs MC')
    checks.append(('put-call parity',abs(p-black(s,s,1,r,.015,v,True)-s*np.exp(-.015)+s*D(1))<1e-8))
    x=M['eurusd'];v=M['fx_realized_vol'];p=black(x,x,1,r,.02,v);b,se=mc(x,x,1,r,.02,v,z);add('EURUSD call',p,b,se,'USD / EUR','analytic vs MC')
    p,b,f,a=swap();add('5Y payer IRS',p,b,0,'USD / 1m','cash-flow identity')
    _,_,f,a=swap(start=1);p=N*a*black(f,.035,1,0,0,.2);b,se=mc(f,.035,1,0,0,.2,z);add('1Y x 5Y payer swaption',p,N*a*b,N*a*se,'USD / 1m','analytic vs MC')
    p,cln=credit();b,cln2=credit(n=240);add('5Y CDS protection buyer',p,b,0,'USD / 1m','grid diagnostic');add('5Y credit-linked note',cln,cln2,0,'USD / 1m','grid diagnostic')
    # One terminal payment; receive reinvested equity total return and pay fixed financing.
    trs=N*(1-D(1)*np.exp(.04));add('1Y equity TRS (fixed financing)',trs,float('nan'),0,'USD / 1m','closed form; no separate benchmark')
    # Semiannual capped/floored floating coupons plus par redemption.
    cap,floor=.05,.02;ts=np.arange(.5,3.01,.5);pv=N*D(3)
    for t in ts:
        start=t-.5;f=(D(start)/D(t)-1)/.5
        caplet=black(f,cap,start,0,0,.2) if start else max(f-cap,0)
        floorlet=black(f,floor,start,0,0,.2,True) if start else max(floor-f,0)
        pv+=N*.5*D(t)*(f-caplet+floorlet)
    add('3Y capped/floored floating note',float(pv),float('nan'),0,'USD / 1m','Black-76 decomposition; no separate benchmark')
    p,se,events=autocall(zz);b,se2,_=autocall(zz2);add('3Y worst-of autocall',p,b,np.hypot(se,se2),'USD / 100 par','independent seed; same model')
    checks.append(('autocall events sum to one',abs(events.sum()-1)<1e-12))
    checks.append(('par curve reprices synthetic par bonds',np.max(np.abs(PAR/2*np.cumsum(D(TENORS))+D(TENORS)-1))<1e-12))
    assert all(ok for _,ok in checks),checks
    frame=pd.DataFrame(rows);frame['difference']=frame.comparator-frame.pv;frame.to_csv(ROOT/'market_results.csv',index=False)
    risk=[]
    for key,kwargs in [('SPX spot +1%',dict(spot=(1.01,1))),('NDX spot +1%',dict(spot=(1,1.01))),('SPX vol +1 pp',dict(vol=(M['vix_pct']/100+.01,M['vxn_pct']/100))),('NDX vol +1 pp',dict(vol=(M['vix_pct']/100,M['vxn_pct']/100+.01))),('Correlation +1 pp',dict(rho=M['correlation']+.01)),('Curve +1 bp',dict(d=bootstrap(.0001)))]:
        bumped=autocall(zz,**kwargs)[0];risk.append({'shock':key,'pv':bumped,'change':bumped-p})
    pd.DataFrame(risk).to_csv(ROOT/'autocall_risk.csv',index=False)
    out=dict(autocall_pv=p,autocall_se=se,autocall_ci=[p-1.96*se,p+1.96*se],events=events.tolist(),checks={key:bool(ok) for key,ok in checks})
    (ROOT/'market_controls.json').write_text(json.dumps(out,indent=2)+'\n')
    print(frame.to_string(index=False));print(json.dumps(out,indent=2));print(pd.DataFrame(risk).to_string(index=False))

if __name__=='__main__': run()
