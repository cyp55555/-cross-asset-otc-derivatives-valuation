# Cross-Asset OTC Derivatives & Structured Products Valuation

A reproducible Python research project focused on independent valuation, numerical benchmarking and market-input sensitivity. All market inputs are illustrative assumptions; no vendor or live market data is included.

## Run

```bash
python -m pip install -r requirements.txt
python valuation.py
```

Open `index.html` in a browser. The script regenerates the dashboard, valuation results, sensitivity matrix and zero curve as CSV files. Fixed random seeds make the experiment reproducible. The script fails if any of the five numerical checks fails.

## Instruments and methods

| Instrument | Primary method | Cross-check |
|---|---|---|
| Equity call, 1Y | Black–Scholes with dividends | Antithetic Monte Carlo |
| FX call, 1Y | Garman–Kohlhagen | Antithetic Monte Carlo |
| Payer IRS, 5Y, 1m notional | Single-curve discounting | Forward cash-flow valuation |
| Payer swaption, 1Y × 5Y, 1m notional | Black-76 | Antithetic lognormal forward simulation |
| Protection buyer CDS, 5Y, 1m notional | Simplified flat-hazard cash flows | Quarterly versus finer-grid discretisation |
| Worst-of autocall, 3Y, par 100 | Correlated two-asset risk-neutral GBM | Independent Monte Carlo seed (same model) |

## Validation and controls

Analytical/Monte Carlo comparisons report PV differences, standard errors based on antithetic pair averages, and z-scores. For the autocall, the combined standard error covers both independent runs. The IRS comparison checks algebraically equivalent cash-flow formulations. The CDS comparison is a grid sensitivity rather than a separate market valuation. Tests use a 3.5-standard-error tolerance on stochastic estimates and a 1e-8 absolute tolerance on the IRS. These are implementation checks, not production model validation.

Market shocks: parallel zero-rate +1 bp, first equity spot +1%, all modeled volatilities +1 percentage point (including swaption and FX), credit spread +10 bp, correlation +10 percentage points, FX spot +1%. Common random numbers isolate scenario impacts. Reported changes are finite shocks, not normalized Greeks. Units are explicitly identified; values across rows should not be aggregated.

## Autocall payoff

Two equities start at reference levels of 100. At each annual observation, the note is called if both equities are at or above their initial reference levels, returning 100 plus 8 times the observation year. If never called, maturity redemption is 100 when the worst performer is at or above 65% of its reference level, otherwise 100 times the worst performance ratio. No coupon is paid on a non-called path. Rates follow a deterministic illustrative discount curve; dividends are 1.5% for both equities. Correlation is 45%. The primary run uses 100,000 independent Gaussian path vectors plus antithetic counterparts (200,000 paths); a second seed provides a reproducibility check. The event probabilities are risk-neutral model quantities, not real-world forecasts.

## Scope and next steps

No observed quotes, actual term sheets, calibrated volatility surface or credit curve, OIS/forward curve separation, bid/ask, CVA/FVA, accrual on CDS default, or stochastic volatility. The credit hazard approximation is spread/(1-recovery). A production extension would ingest timestamped market data and instrument terms; bootstrap curves and calibrate volatility models; add multi-curve discounting, independent model implementations, and a documented valuation discrepancy workflow. No claim of production readiness or vendor-price validation is made.
