# tests

The scripts written for dataset v3.0.0 are tested on synthetic files in
the format of the real ones.

- `make_synthetic.py` writes a small synthetic copy of the pass 1 set:
  synthetic daily series passed through the functions of
  `krico_recruitment` that produced the real set. Not data.
- `verify_independent.py` computes every aggregate again from the cohort
  files, without the `krico_paper1` helpers and without the package: the
  place on the spawning-date axis, the subareas, the outcome under each
  variant one particle at a time, the counts and the quoted numbers.
- `test_revision.py` holds the unit tests of the helpers and an end-to-end
  test on two synthetic seasons.

```bash
export KRICO_POST=/path/to/krico-post-production
python -m pytest tests -q                              # about a minute

# The full check, on 3,848 synthetic cohorts (about 10 minutes):
python tests/make_synthetic.py /tmp/synthetic
# run each script with --data /tmp/synthetic --out /tmp/aggregates/<name>
python tests/verify_independent.py /tmp/synthetic /tmp/aggregates
```
