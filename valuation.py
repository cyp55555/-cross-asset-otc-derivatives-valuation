"""Reproducible illustrative OTC valuation study; no live quotes or production models."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import norm
from scipy.integrate import quad
from dataclasses import dataclass, replace
import html

OUT=Path(__file__).resolve().parent
@dataclass(frozen=True)
class Market:
    rate_shift: float=0.
    spot: float=100.
    vol: float=.22
    fx_spot: float=1.10
    fx_vol: float=.12
    foreign_rate: float=.025
    spread: float=.012
    recovery: float=.40
    correlation: float=.45
    vol_shift: float=0.
    def df(self,t):
        t=np.asarray(t); z=np.interp(t,[0,1,2,3,5,10],[.030,.031,.033,.034,.036,.038])+self.rate_shift
        return np.exp(-z*t)

def bs(s,k,t,r,q,v):
    d1=(np.log(s/k)+(r-q+.5*v*v)*t)/(v*np.sqrt(t)); d2=d1-v*np.sqrt(t)
    return s*np.exp(-q*t)*norm.cdf(d1)-k*np.exp(-r*t)*norm.cdf(d2)

def mc_call(s,k,t,r,q,v,z):
    a=s*np.exp((r-q-.5*v*v)*t+v*np.sqrt(t)*z)
    b=s*np.exp((r-q-.5*v*v)*t-v*np.sqrt(t)*z)
    p=np.exp(-r*t)*(np.maximum(a-k,0)+np.maximum(b-k,0))/2
    return p.mean(),p.std(ddof=1)/np.sqrt(len(p))

def swap(m):
    t=np.arange(.5,5.01,.5); prev=np.r_[0,t[:-1]]; d=m.df(t); ann=.5*d.sum(); fixed=.035
    forwards=(m.df(prev)/d-1)/.5
    return 1e6*(1-m.df(5)-fixed*ann),1e6*np.sum(d*.5*(forwards-fixed))

def swaption(m,z):
    t=np.arange(1.5,6.01,.5); ann=.5*m.df(t).sum(); f=(m.df(1)-m.df(6))/ann;k=.035;v=.20+m.vol_shift
    d1=(np.log(f/k)+.5*v*v)/v; d2=d1-v
    ref=1e6*ann*(f*norm.cdf(d1)-k*norm.cdf(d2))
    p=1e6*ann*(np.maximum(f*np.exp(-.5*v*v+v*z)-k,0)+np.maximum(f*np.exp(-.5*v*v-v*z)-k,0))/2
    return ref,p.mean(),p.std(ddof=1)/np.sqrt(len(p))

def cds(m,n=20):
    # Quarterly discretisation, flat hazard approximation, no accrual on default.
    t=np.arange(1,n+1)*5/n; dt=5/n; prev=np.r_[0,t[:-1]]; h=m.spread/(1-m.recovery)
    surv=np.exp(-h*t); prevs=np.exp(-h*prev)
    return 1e6*((1-m.recovery)*np.sum(m.df(t)*(prevs-surv))-.01*dt*np.sum(m.df(t)*surv))

def autocall(m,z,barrier=.65):
    # Two-asset worst-of note, annual observations, accumulated coupon only if called.
    # 100 par, 8% p.a. accumulated coupon paid at autocall or maturity if both >= 100%.
    # At maturity 100 if worst >=65%; otherwise 100 * worst performance.
    n=len(z); r=-np.log(m.df(np.arange(1,4)))/np.arange(1,4); increments=-np.diff(np.log(np.r_[1,m.df(np.arange(1,4))]))
    def evaluate(sign):
        w=sign*z.copy(); w[:,:,1]=m.correlation*w[:,:,0]+np.sqrt(1-m.correlation**2)*w[:,:,1]
        v=np.array([m.vol,.27])+m.vol_shift
        perf=np.exp(np.cumsum(increments[None,:,None]-.015-.5*v*v+v*w,axis=1)); perf[:,:,0]*=m.spot/100
        worst=perf.min(axis=2); active=np.ones(n,dtype=bool); pv=np.zeros(n); calls=[]
        for j in range(3):
            hit=active&(worst[:,j]>=1); calls.append(hit.mean());pv[hit]=100*(1+.08*(j+1))*m.df(j+1);active[hit]=False
        loss=active&(worst[:,-1]<barrier); pv[active]=100*m.df(3);pv[loss]=100*worst[loss,-1]*m.df(3)
        return pv,np.array(calls),loss.mean()
    a,c,l=evaluate(1); b,d,k=evaluate(-1); p=(a+b)/2
    return p.mean(),p.std(ddof=1)/np.sqrt(n),(c+d)/2,(l+k)/2

def main():
    m=Market(); rng=np.random.default_rng(42);z=rng.standard_normal(150000);zz=rng.standard_normal((100000,3,2));zz2=np.random.default_rng(81).standard_normal((100000,3,2))
    def prices(m):
        r=-np.log(m.df(1)); v=m.vol+m.vol_shift
        eq=bs(m.spot,100,1,r,.015,v);eqmc,eqse=mc_call(m.spot,100,1,r,.015,v,z)
        fx=bs(m.fx_spot,1.10,1,r,m.foreign_rate,m.fx_vol+m.vol_shift);fxmc,fxse=mc_call(m.fx_spot,1.10,1,r,m.foreign_rate,m.fx_vol+m.vol_shift,z)
        s,sref=swap(m); sw,swmc,swse=swaption(m,z);a,ase,c,l=autocall(m,zz); ar,arse,_,_=autocall(m,zz2)
        return [('Equity call',eq,eqmc,eqse,'Black-Scholes vs Monte Carlo','per share'),('FX call',fx,fxmc,fxse,'Garman-Kohlhagen vs Monte Carlo','per FX unit'),('5Y payer IRS',s,sref,0,'Discount-leg vs forward-leg PV','currency / 1m'),('1Y x 5Y payer swaption',sw,swmc,swse,'Black-76 vs Monte Carlo','currency / 1m'),('5Y CDS protection buyer',cds(m),cds(m,240),0,'Quarterly vs finer grid (not independent)','currency / 1m'),('3Y worst-of autocall',a,ar,np.sqrt(ase**2+arse**2),'Independent random seed; same model','per 100 par')],c,l
    rows,c,l=prices(m); df=pd.DataFrame(rows,columns=['Product','Primary PV','Comparator PV','MC standard error','Comparison','Unit']);df['Difference']=df['Comparator PV']-df['Primary PV'];df['MC z-score']=np.where(df['MC standard error']>0,df['Difference']/df['MC standard error'].replace(0,np.nan),np.nan);df.to_csv(OUT/'valuation_results.csv',index=False)
    checks=[]
    for i in [0,1,3,5]:
        row=df.iloc[i];checks.append((row.Product,abs(row['MC z-score'])<3.5))
    checks.append(('IRS equivalent formulae',abs(df.iloc[2].Difference)<1e-8));assert all(ok for _,ok in checks),checks
    scenarios={'Rates +1 bp':replace(m,rate_shift=.0001),'Equity spot +1%':replace(m,spot=101),'Volatility +1 pp':replace(m,vol_shift=.01),'Credit spread +10 bp':replace(m,spread=.013),'Correlation +10 pp':replace(m,correlation=.55),'FX spot +1%':replace(m,fx_spot=1.111)}
    sens=pd.DataFrame({'Product':df.Product,'Unit':df.Unit})
    for name,market in scenarios.items():sens[name]=[x[1] for x in prices(market)[0]]-df['Primary PV']
    sens.to_csv(OUT/'sensitivities.csv',index=False)
    curve=pd.DataFrame({'Tenor (years)':[1,2,3,5,10],'Zero rate (%)':[3.1,3.3,3.4,3.6,3.8],'Discount factor':m.df([1,2,3,5,10])});curve.to_csv(OUT/'market_curve.csv',index=False)
    def table(frame):return frame.to_html(index=False,float_format=lambda x:f'{x:,.5f}',na_rep='—',border=0,escape=True)
    bars=''.join(f'<div class="barrow"><span>{label}</span><div class="track"><div class="fill" style="width:{p*100:.2f}%"></div></div><b>{p:.1%}</b></div>' for label,p in zip(['Call year 1','Call year 2','Call year 3','Maturity capital loss'],[*c,l]))
    page=f'''<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>OTC Derivatives Valuation | Quantitative Research</title><style>body{{font:15px system-ui;color:#17283c;background:#f3f6fa;margin:0}}main{{max-width:1150px;margin:auto;padding:35px 20px}}h1{{font-size:32px;margin:8px 0}}h2{{font-size:21px}}.eyebrow{{letter-spacing:2px;color:#52718b;font-size:12px}}section{{background:white;border:1px solid #dce5ed;border-radius:12px;padding:22px;margin:20px 0;overflow:auto}}.stats{{display:grid;grid-template-columns:repeat(auto-fit,minmax(170px,1fr));gap:15px}}.stats div{{background:#16334f;color:white;padding:18px;border-radius:10px}}.stats strong{{font-size:26px;display:block}}table{{border-collapse:collapse;width:100%;font-size:13px}}td,th{{text-align:left;padding:10px;border-bottom:1px solid #e1e8ef}}th{{background:#e8eff5}}.barrow{{display:grid;grid-template-columns:170px 1fr 65px;align-items:center;gap:12px;margin:12px 0}}.track{{background:#e8eff5;height:14px;border-radius:5px}}.fill{{height:14px;background:#168082;border-radius:5px}}small,.muted{{color:#526579}}p{{line-height:1.55}}</style><main><div class="eyebrow">QUANTITATIVE RESEARCH / INDEPENDENT VALUATION STUDY</div><h1>Cross-Asset OTC Derivatives &amp; Structured Products Valuation</h1><p class="muted">Reproducible Python pricing, numerical cross-checks and market sensitivities. Illustrative market inputs, not live market quotes.</p><div class="stats"><div><strong>6</strong>Instrument types</div><div><strong>{sum(ok for _,ok in checks)}/{len(checks)}</strong>Numerical checks passed</div><div><strong>200,000</strong>Autocall paths per run</div><div><strong>6</strong>Market shocks</div></div><section><h2>Valuation and benchmark comparison</h2>{table(df)}<p>MC z-score = difference divided by estimated standard error (combined for autocall). A finer-grid CDS result measures discretisation sensitivity, not market validation. Units vary by instrument.</p></section><section><h2>Market sensitivity: change in present value</h2>{table(sens)}<p>Common random numbers are reused for scenario pricing. Each column represents the stated finite shock, not a standardized Greek.</p></section><section><h2>Worst-of autocall: risk-neutral event frequencies</h2>{bars}<p>Three annual observations, 100% call threshold, 65% European capital barrier, 8% annual accumulated coupon if called. Remaining paths redeem at par without coupon. Event frequencies are model-implied, not forecasts.</p></section><section><h2>Illustrative zero curve and assumptions</h2>{table(curve)}<p>Continuously compounded single discount curve; equity dividend yield 1.5%; equity volatility 22%, second asset 27%; FX spot 1.10, FX volatility 12%, foreign rate 2.5%; flat credit spread 120 bp, recovery 40%; equity correlation 45%; swaption lognormal volatility 20%.</p></section><section><h2>Model limitations</h2><p>Constant volatilities and correlation, deterministic rates, simplified CDS without accrued premium on default, no OIS/forward curve separation, no calibrated volatility surface or credit curve, no bid/ask or transaction-level price verification. Autocall uses a specified illustrative payoff and correlated GBM. Benchmark agreement tests implementation, not production model adequacy. No external market data used.</p></section></main></html>'''
    (OUT/'python_report.html').write_text(page,encoding='utf-8');print(df.to_string(index=False));print(checks)
if __name__=='__main__':main()
