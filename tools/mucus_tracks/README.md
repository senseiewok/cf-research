# tools/mucus_tracks

Simulation only. This folder simulates 2D particle tracks in three known diffusion modes (Brownian, hopping, and sub-diffusive), classifies them from simple track features, and computes a crossing fraction under a stated obstruction model. It uses no tracking data and makes no claim about airway mucus.

**Not medical advice.** Every number here is simulation output, evidence tier T0, not read by an outside reader. The obstruction-versus-solids relation is a model setting, not a measurement.

## What is here

- `done.md`: the pre-registration, written before the first run, with the prediction, what would refute it, the thresholds, and the honest limits. It also records one amendment to the shuffled-label control, made after seeing the original control fail, and says so.
- `mucus_tracks.py`: the simulator, the classifier (nearest centroid on three features), and the crossing-fraction function. Standard library only.
- `test_mucus_tracks.py`: unit tests, including a shuffled-label control, a planted label-swap defect, and checks that crossing fraction falls as solids rise.

## Run the tests

```powershell
python -m unittest discover -s tools/mucus_tracks -v
```

## Limits

Simulation accuracy does not show that a classifier predicts delivery in a person. Vitreous and tissue matrix are not airway mucus, and ex vivo mucus is processed. Stage 2 (comparing a vector with an inert particle) needs a track dataset that a person has admitted in `sources/catalog.yaml`; none has been.
