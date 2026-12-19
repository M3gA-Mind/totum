# Guided-wave ranges

The [range catalog](../ranges.md) describes how Totum checks these ranges.

| Law | Program | Holds when |
| --- | --- | --- |
| `telegrapher_voltage` | `guided_waves` | Inductance per length is positive and resistance per length is nonnegative. |
| `telegrapher_current` | `guided_waves` | Capacitance per length is positive and conductance per length is nonnegative. |
| `propagation_speed` | `guided_waves` | The proposed result and both distributed storage coefficients are positive. |
| `characteristic_impedance` | `guided_waves` | The proposed result and both distributed storage coefficients are positive. |
| `reflection_coefficient` | `guided_waves` | The line impedance is positive and the load is a finite nonnegative resistance. |
| `standing_wave_ratio` | `guided_waves` | The proposed ratio is at least one and the real reflection has magnitude below one. |
| `quarter_wave_transformer` | `guided_waves` | Impedances, length, frequency, and speed are positive and 4 length frequency equals speed. |
| `conducting_wall` | `guided_waves` | The fields are at a plane wall with normal along x (0), y (1), or z (2). |
| `rectangular_cutoff` | `guided_waves` | Positive frequency and sides; TE needs a nonzero index and TM needs both nonzero. |
| `cavity_mode` | `guided_waves` | All sides and frequency are positive, with at least two positive integer mode indices. |
| `gaussian_beam` | `guided_waves` | Lengths have length units; waist, wavelength, width, and Rayleigh range are positive. The Gouy phase is dimensionless and the envelope is a dimensionless amplitude. |
| `short_line_lc` | `guided_waves` | Positive length, frequency, L, and C with electrical length at most 1/10 radian. |
