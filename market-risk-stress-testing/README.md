# Market Risk: Scenario Stress Testing Framework

A scenario-based stress testing engine for a mixed book of linear
risk-factor exposures and nonlinear (option) positions, built as the
complement to VaR/ES: VaR answers "how bad is a bad day," stress testing
answers "what happens in *this specific* bad day."

## What's here (`stress_testing.py`)

- **Linear/sensitivity book**: P&L under a scenario is `sensitivity · shock`
  summed across risk factors (equity spot, rates, credit spread) — fast,
  but breaks down for convex instruments under large shocks.
- **Full-revaluation options**: vanilla calls/puts are fully repriced
  pre- and post-shock via Black-Scholes, so vega and gamma effects show up
  correctly instead of being linearized away.
- **Scenario library**: a handful of illustrative historical-style
  scenarios (GFC-like, COVID-crash-like, 2022 rate-shock-like) and
  hypothetical single-factor shocks (parallel equity move, pure vol spike,
  parallel rate shock). Magnitudes are indicative, not fitted to any
  specific historical print.
- **VaR/ES comparison**: expresses each scenario's loss as a multiple of a
  previously computed VaR/ES figure (see the sibling `market-risk-var-es`
  project), which is the standard way risk committees frame "is our VaR
  capital enough to cover a real shock."

## Quick start

```bash
pip install -r requirements.txt
python3 -m pytest tests/ -q
python3 example_run.py
```

## What the example shows

A book with $8mm long-equity exposure, short duration, short credit, and a
50,000-lot downside put hedge. Running the scenario library shows:
- the GFC-like scenario is the worst case and actually **exceeds** the
  book's illustrative 99% VaR (1.42x) — exactly the kind of finding that
  motivates running stress tests alongside VaR rather than relying on VaR
  alone, since VaR by construction says nothing about what happens beyond
  its confidence level;
- the options hedge meaningfully offsets the linear book's loss in the
  selloff scenarios (visible in the P&L breakdown for the worst scenario),
  demonstrating why full revaluation matters: a linear Greeks-only
  approximation of the put would understate that offset under a 40% spot
  shock;
- the pure vol-spike scenario is a **gain** for this book because of the
  long-vega put overlay — a reminder that "stress" doesn't always mean
  "loss" once convex hedges are in the mix.

## Notes on scope

Single-curve, single-vol-surface simplification (one spot/vol/rate driving
all sensitivities); a real implementation would map shocks to many curve
tenors and vol surface points and apply full revaluation across the whole
book rather than a single linear sensitivity vector. Treat this as a
methodology reference, not a production stress-testing system.
