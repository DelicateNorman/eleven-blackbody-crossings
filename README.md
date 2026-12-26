# Eleven coincidences of two thermal spectra

[Research note](proof.pdf) · [TeX source](proof.tex) · [Figure](spectra.png) · [Scope](audit.md) · [Development record](log.md)

Do twelve exact monochromatic intensities at arbitrary distinct positive frequencies identify a mixture of at most five ideal blackbodies with unknown positive areas? The unrestricted question remains unresolved. The note proves special cases and gives an explicit failure of identification from eleven intensities.

## Reproduce

~~~sh
sh run.sh
python3 -B figure.py
latexmk -pdf -interaction=nonstopmode -halt-on-error proof.tex
~~~

The calculation uses Python 3.12.3 with python-flint 0.9.0, SymPy 1.14.0 and, for the figure, mpmath 1.3.0, Matplotlib 3.11.2, NumPy 2.5.5 and SciPy 1.18.1. The document uses TeX Live with newtx and Helvetica fonts. Compare with [output.txt](output.txt).

- [witness.py](witness.py) needs only the standard library. It verifies the [integer data](eleven.json) at twelve rational values of z=exp(x), forcing eleven distinct positive frequencies of agreement. It also tests 37 altered inputs.
- [orders.py](orders.py) constructs the local Wronskians, proves an all-orders Taylor tail estimate and bounds three exponential evaluations by rationals.
- [finite.py](finite.py) computes the two fixed-grid Wronskian polynomials and four rational confluent determinants.
- [independent.py](independent.py) isolates the explicit example's roots by exact algebra and checks 110 log-derivative determinants using Arb independently of the polynomial recurrence.
- [figure.py](figure.py) uses 55 decimal digits to evaluate signed differences for plotting. Its numerical roots are illustrations only.
- [actions.jsonl](actions.jsonl) contains timestamped technical excerpts. The note and final programs take precedence over drafts.

The near-temperature result is qualitative in the allowable ratio. Neither the dominant-coefficient test nor the two fixed grids settle unrestricted identification at twelve frequencies.
