# Scope and audit

## Physical background and prior work

Checked 26 December 2026. We read Chen's continuum area inversion argument (Phys. Rev. Lett. 64, 1193, Eqs. 20–29), Chluba and Sunyaev's study of two nearby blackbodies, Khatri, Sunyaev and Chluba on the spectral distortion and energy redistribution from mixing, and the 2026 discussion by Cyr et al. of blackbody mixing in acoustic damping. These motivate the model. An entire continuum of exact frequencies, expansion at low contrast and finite-channel identifiability are different inverse problems.

Search terms included inverse blackbody radiation, total positivity of the Planck kernel, blackbody superposition, temperature mixing and finite spectral inversion. The related Physics Commons issue 3415 concerns singular values of a continuum temperature sweep probing an unknown spectral emission factor. Here the unknown is a discrete temperature distribution and the observed variables are finite frequency samples. We did not locate a resolution of the all-temperature twelve-channel question. This search may miss related work under different terminology.

## Independent checks

- A direct scan of logarithmic derivative determinants suggested an order-ten change in sign. Taylor coefficients and a strict dominant-term tail inequality replaced this scan. All integer polynomial quotients are checked by multiplication.
- The arbitrary-column argument uses the local Wronskians first in temperature shift and then in frequency. Signs refer to increasing inverse temperature. The proof for clustered tuples divides by the full Vandermonde before taking a limit, so extremely unequal individual gaps are allowed.
- At order ten signs of the Taylor coefficients change at 469 and 541. The two roots are simple by a two-variation bound with multiplicity and opposite signs at arguments 5, 6 and 7. Rational bounds handle the exponential at these arguments.
- For the displayed pair, standard-library fractions give twelve strict alternating signs. Independently the reduced numerator has degree 66 and exactly eleven simple real roots above one. Absence of any twelfth coincidence for that grid also follows from a Wronskian polynomial of degree 945.
- An independent set of 110 Wronskian tests uses power series of the composed exponential, not the recurrence for its Hankel minors. These are only finite spot checks.

## Limits and interpretation

The positive coefficients are not normalized to a prescribed sum. A thermal spectrum here is an additive sum without unknown emissivity or absorption. The identification claim concerns exact data. The demonstration includes fractional differences below 10^−15. A practical instrument would struggle to resolve such differences. Nothing in the argument estimates robustness to noise.
