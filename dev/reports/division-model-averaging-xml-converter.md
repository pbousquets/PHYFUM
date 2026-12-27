# Division-model averaging XML converter

## Summary

`simulate/convert_to_division_model_averaging.py` converts one fixed-model
PHYFUM XML file into an equivalent model-averaging configuration. It uses
targeted text transformations so comments and the surrounding hand-authored
layout remain intact, then parses the result to ensure it is well-formed XML.

The converter replaces the fixed likelihood and its references, starts the
selector at Cloning with a flat model prior, and adds the prior and log entries.
It inserts `divisionModelAveraged` before the final extension of each `fileName`
and `operatorAnalysis` value. By default it removes power-posterior MLE estimation
and preserves harmonic mean analysis.

It uses the same [three division-model moves](crypt-division-model-averaging.md)
as the generator's `--sampleDivisionModel` flag. The `-w` or `--operator-weight`
option selects the **total active weight**, which defaults to 3. One third
goes to the selector and two thirds to the height move. The joint move
appears in a separate XML comment. If enabled, redistribute the weights to
keep the desired total. The converter references the input tree likelihood
by ID, so its parameter names can differ from the generator defaults.

Run `python3 simulate/convert_to_division_model_averaging.py --help` for all
options. For example, run

```text
python3 simulate/convert_to_division_model_averaging.py \
    -i fixed-model.xml \
    -o averaged-model.xml
```

Use bare `--MLE` or `--MLE 1` to retain an existing
`marginalLikelihoodEstimator`; `--MLE 0` and `--noMLE` remove it.

## Verification

From the repository root, run the Python tests with the generator dependencies
(click, pandas and yattag) installed.

```bash
python3 -m unittest discover -s simulate -p 'test_convert_to_division_model_averaging.py'
```

All 11 tests passed, covering conversion, selector initialization, the three
proposal blocks, the optional joint move, custom weights and likelihood IDs,
log naming, MLE options and the generator flag. A shortened copy of
`examples/release/flipflop/sim1AbsoluteFissionS6.xml` converted and ran
with `-beagle_off -seed 12345`. Both active moves appeared in the operator log.
