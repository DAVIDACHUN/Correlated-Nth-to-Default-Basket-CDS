# Portfolio Credit Risk: PD / LGD / EAD, Single-Factor Copula, and the ASRF Capital Formula

A portfolio credit-risk engine that prices the same loan book two ways —
Monte Carlo simulation and the Basel ASRF closed form — specifically to
surface where the closed form's "infinitely granular pool" assumption
breaks down.

## What's here (`portfolio_credit_risk.py`)

- **Expected loss**: $EL = \sum_i PD_i \cdot LGD_i \cdot EAD_i$.
- **Single-factor copula Monte Carlo**: each obligor defaults when a latent
  variable $X_i = \sqrt{\rho}\,M + \sqrt{1-\rho}\,\varepsilon_i$ crosses a
  PD-implied threshold, where $M$ is a systematic factor shared by every
  obligor. Gaussian and Student-*t* variants (the latter adds tail
  dependence via a common chi-square mixing variable).
- **Basel ASRF / Vasicek closed form**:
$$
\mathrm{WCDR}(\alpha) = \Phi\!\left(\frac{\Phi^{-1}(PD) + \sqrt{\rho}\,\Phi^{-1}(\alpha)}{\sqrt{1-\rho}}\right),
\qquad UL = LGD \cdot \mathrm{WCDR}(\alpha) - EL.
$$
  This is the actual basis of Basel IRB capital, and it is exactly
  additive across obligors *only* because it assumes the pool is
  infinitely large and granular — diversifiable idiosyncratic risk
  vanishes, leaving only the single systematic factor.
- **Herfindahl index** as a quick concentration diagnostic.

## Quick start

```bash
pip install -r requirements.txt
python3 -m pytest tests/ -q
python3 example_run.py
```

## What the example shows

A 50-obligor loan book where one name (`BigCo_Term_Loan`) is ~22% of total
exposure. Run at the Basel IRB confidence level (99.9%):

- the ASRF closed form gives one capital number;
- the Monte Carlo simulation, on the *same* PD/LGD/EAD/rho inputs, gives a
  materially **higher** capital number;
- the gap is the **name-concentration effect**: the ASRF formula has no
  way to know that a single obligor is a quarter of the book, because its
  derivation assumes that risk away. Real IRB frameworks patch this with a
  separate granularity adjustment add-on — this example shows *why* that
  patch exists, by comparing against the thing it's correcting for.

A second table sweeps the systematic correlation $\rho$ from 5% to 50% to
show how sensitive both EL-fixed tail capital is to the assumed
asset correlation — usually the single most argued-over parameter in any
real portfolio credit model.

## Notes on scope

One systematic factor, one $\rho$ shared by every obligor (no
sector/industry factor structure), and an unconditional PD per obligor
(no rating transition dynamics or PD term structure). These are exactly
the simplifications the Basel ASRF formula itself makes — keeping the
Monte Carlo engine's assumptions aligned with the closed form is what
makes the comparison clean.
