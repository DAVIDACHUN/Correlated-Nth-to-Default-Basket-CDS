# Counterparty Risk: Exposure Simulation, Netting, and CVA/DVA

A counterparty credit risk engine for a netting set of FX forwards and an
equity option: simulate exposure under correlated GBM, derive EE/PFE/EPE
with and without netting, and price unilateral and bilateral CVA off a
CDS-implied hazard curve.

## What's here (`cva_pfe.py`)

- **Correlated underlying simulation**: joint GBM paths for an FX rate and
  an equity index (`simulate_joint_gbm`), used to mark every trade in the
  netting set at each future time step.
- **Trades**: `FXForward` (forward MtM via covered-interest-parity forward
  rate) and `EquityCallOption` (vectorized Black-Scholes), aggregated into
  a `NettingSet`.
- **Exposure profile**: `compute_exposure_profile` returns netted Expected
  Exposure (EE), Potential Future Exposure at a chosen quantile (PFE), and
  Expected Positive Exposure (EPE, the time-weighted average of EE) —
  alongside the **gross** (no-netting) comparator, which is always $\ge$
  the netted figure since $\max(\sum_i v_i, 0) \le \sum_i \max(v_i, 0)$.
- **Hazard curve bootstrap**: the same piecewise-constant-hazard /
  CDS-par-spread bootstrap method as the sibling basket-CDS project
  (reimplemented standalone here, since this is meant to stand as its own
  repo), used for both the counterparty's and the bank's own survival
  curve.
- **CVA / DVA**:
$$
CVA = (1-R)\sum_i EE(t_i)\,[S(t_{i-1})-S(t_i)]\,DF(t_i), \qquad
DVA = (1-R_{own})\sum_i ENE(t_i)\,[S_{own}(t_{i-1})-S_{own}(t_i)]\,DF(t_i),
$$
  with bilateral CVA $= CVA - DVA$.

## Quick start

```bash
pip install -r requirements.txt
python3 -m pytest tests/ -q
python3 example_run.py
```

## What the example shows

A netting set with a 5y long FX forward, a 3y short FX forward (a partial
hedge), and a 5y long equity call, simulated on a quarterly grid out to 5
years with 50,000 paths:

- **netting benefit**: netted EPE is ~40% lower than the gross EPE, and
  CVA computed on the fully netted set is ~37% lower than the sum of
  computing CVA trade-by-trade with no netting at all;
- **the exposure profile visibly jumps at t=3.0**, the maturity of the
  short hedge forward — once it rolls off, the offsetting trade is gone
  and netted EE jumps back up toward the gross level. This is a realistic
  and important counterparty-risk artifact: a netting set's exposure
  reduction is only as good as its *current* composition, and exposure
  profiles need to be recomputed every time a hedge or offsetting trade
  matures or is unwound;
- **CVA exceeds DVA** because the counterparty's CDS-implied hazard curve
  is set wider than the bank's own curve in this example — bilateral CVA
  sits between the two, as it should.

## Notes on scope

No wrong-way risk modeling (the correlation `rho` here is between the FX
and equity underlyings, not between exposure and the counterparty's own
default intensity — a real WWR-aware model would correlate those
directly). Collateral/CSA mechanics (thresholds, minimum transfer amounts,
margin period of risk) are also out of scope; this models an uncollateralized
netting set, which is the right starting point before layering on collateral.
