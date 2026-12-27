# Mechanical wave ranges

The [range catalog](../ranges.md) describes how Totum checks these ranges.

| Law | Program | Holds when |
| --- | --- | --- |
| `doppler` | `waves` | The source is slower than sound, and the listener does not run away faster than sound. |
| `mach_cone` | `waves` | The source moves faster than sound, which is above zero. |
| `shallow_water` | `waves` | The water is under a twentieth of a wavelength deep, and the waves are 25 cm or longer. |
| `deep_water` | `waves` | The water is deeper than half a wavelength, and the waves are 25 cm or longer. |
| `ritter_dam_break` | `shoaling_waves` | The water behind the dam is deeper than zero, and the time is after the break. |
| `stoker_dam_break` | `shoaling_waves` | The still water is deeper than zero and shallower than the reservoir, and the time is after the break. With no water ahead the dam is Ritter's, and with as much there is no dam. |
| `harmonic` | `waves` | The mode is a whole number from 1 up, and the lowest note is above zero. |
| `closed_pipe_harmonic` | `waves` | The mode is a whole number from 1 up, and the lowest note is above zero. |
