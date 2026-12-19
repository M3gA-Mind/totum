# ADR 101 — Derive laws from checked theorems

## Decision

A symbolic law can name a checked theorem in `from_=`. Each application records
the theorem, the specific statement it showed, and the instantiated comparison.
The law and theorem share their unknowns. The law's range must establish the
hypotheses needed for the application. A theorem with an open step cannot serve
as a premise.

An analytic atom in a law is a function of its recorded arguments. For example,
the squared positive Fourier projection is the sum of the squares of the real
and imaginary parts of `gamma_integral(1, y, 0, nu, abel=True)`. The proof reader
checks each argument when substituting into a law. It also checks the contour
side and Abel flag. Function domains must hold wherever the comparison is used.

## Why

A sourced law for the horizon mixing ratio would repeat a result already shown
by the checked Fourier calculation. Making the ratio part of the law's range
would assume that result. Linking the law to the theorem lets the same proof
file establish both the Fourier statement and the law it implies.

Using only a theorem name would leave the reader guessing which comparison to
apply and under which conditions. Treating analytic atoms as independent formal
variables would let a proof move a Gamma integral to another frequency. The
recorded applications check those choices and use the same proof reader as
theorem-to-theorem applications.
