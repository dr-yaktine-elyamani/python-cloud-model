# Warm-cloud numerical evaluation

Date: 29 December 2026
Researcher: Dr Yaktine Elyamani

## Objective

Assess the numerical accuracy and timestep sensitivity
of the explicit two-moment warm-cloud parcel model
before developing alternative numerical solvers.

## Experimental design

- Simple kappa-Kohler and lognormal activation closures.
- Controlled activation under identical humidity forcing.
- Coupled warm-cloud simulations over 300 seconds.
- Baseline timesteps from 0.00625 to 300 seconds.
- Closure-specific numerical reference timestep: 0.00625 s.
- Trajectory RMSE and NRMSE diagnostics.
- Moderate and fast updraft sensitivity experiments.

## Main findings

- Both activation closures exhibit fine-timestep convergence.
- The largest tested accepted baseline timestep is 1 s
  under the adopted three-variable 5% NRMSE criterion.
- For the simple closure, the corresponding accepted
  timesteps are 0.5 s and 0.25 s in the moderate and
  fast regimes, respectively.
- Large explicit timesteps produce substantial errors
  and may generate nonphysical states.
- Water conservation alone does not establish accuracy.

## Regression test

At dt = 0.5 s and t_end = 300 s, the original and
diagnostic runners returned identical summary results.

The diagnostic runner recorded 601 states.

## Limitations

The 5% criterion is an experimental accuracy tolerance,
not a universal stability limit.

The finest numerical solution is not an exact solution.

These experiments establish numerical evidence,
not full independent physical validation.

Selected scripts, summary data and figures are archived.
Full automated reproduction of all analyses remains
to be consolidated.

## Next development stage

Evaluate conservative semi-implicit or implicit
condensation and latent-heating updates, or adaptive
substepping, against the existing explicit reference.

Assess accuracy, physical consistency and computational
cost before attempting host-model integration.

