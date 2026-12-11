# OTC Derivatives & Structured Products Pricing

**Cyprien Yek-Hong NGO — Université Paris-Saclay / ENSIIE**

## [Open the research dashboard →](https://cyp55555.github.io/-cross-asset-otc-derivatives-valuation/)

**Guided reading:** [01 Market data & sources](https://cyp55555.github.io/-cross-asset-otc-derivatives-valuation/market_data.html) · [02 Mathematical pricing course](https://cyp55555.github.io/-cross-asset-otc-derivatives-valuation/pricing_course.html) · [03 Interactive pricer](https://cyp55555.github.io/-cross-asset-otc-derivatives-valuation/market_lab.html) · [04 Results & controls](https://cyp55555.github.io/-cross-asset-otc-derivatives-valuation/results.html)

[Interactive pricing laboratory](https://cyp55555.github.io/-cross-asset-otc-derivatives-valuation/market_lab.html) · [Python implementation](market_study.py) · [Market snapshot](market_inputs.json) · [Pricing results](market_results.csv)

Independent cross-asset pricing study anchored to a fixed public market snapshot (31 December 2025). The objective is to transform contract cash flows and observable inputs into model valuations, benchmark numerical methods, quantify risk and explain hypothetical valuation discrepancies.

### At a glance

| Result | Value |
|---|---:|
| Instruments priced in Python | 9 |
| Autocall PV / USD 100 par | 96.9899 |
| 95% Monte Carlo confidence interval | [96.9289, 97.0510] |
| Autocall paths per run | 200,000 |
| Numerical controls | 8/8 passed |

### Instruments

- SPX equity call and EURUSD call — Black–Scholes and Garman–Kohlhagen; analytical vs Monte Carlo.
- Payer IRS and payer swaption — bootstrapped Treasury proxy curve, discounted cash flows, Black-76 under the annuity measure.
- CDS and credit-linked note — reduced-form default intensity, survival-weighted cash flows, grid diagnostics.
- Equity TRS — simplified single-payment, fixed-financing contract.
- Capped/floored floating-rate note — Black-76 caplet/floorlet decomposition.
- Worst-of autocall — correlated risk-neutral GBM, Cholesky, pathwise early redemption and barrier, antithetic Monte Carlo, per-asset spot/volatility and correlation bumps.

### Market data and limitations

Public observations: S&P 500, Nasdaq-100, VIX/VXN, EURUSD, US Treasury par yields and ICE BofA US Corporate index OAS. Source links and exact dates are in [market_inputs.json](market_inputs.json). Historical correlation and realized volatility use 22 aligned daily log returns, 28 November–31 December 2025. The snapshot is historical, not live.

Important: VIX/VXN are 30-day implied volatility indices used as flat-vol proxies, not three-year option quotes. Treasury yields are not SOFR/OIS swap quotes. Bond-index OAS is not a CDS quote. Dividends, EUR rate, swaption/caplet volatility, recovery and contracts are assumptions. No actual issuer marks, full implied-vol surfaces or reference-name CDS curves are used. These are illustrative model estimates anchored to observed inputs, not accounting fair values. No claim of independent production validation.

### Run locally

```bash
pip install -r requirements.txt
python market_study.py
```

This regenerates `market_results.csv`, `autocall_risk.csv` and `market_controls.json` using fixed seeds. The browser laboratory uses a separate JavaScript engine with six interactive products and fewer paths; its equity option is normalized to 100. The original illustrative study is archived in `valuation.py` and `python_report.html`.

### Numerical verification

Three analytical/MC checks, two-seed autocall comparison (same model), IRS cash-flow identity, put-call parity, autocall event mass and repricing of synthetic par bonds. CDS/CLN grid comparison is a diagnostic, not a pass/fail test. TRS and capped/floored note have no independent comparator. See `market_controls.json`.

Presentation inspired by the concise case-study format of [William Cheymol's finance portfolio](https://williamcheymol.github.io/pages/finance.html). This repository's pricing models, implementation and research layout are distinct; no third-party source code is copied.
