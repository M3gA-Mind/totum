"""Oscillators that pull on each other's phase, and the coupling at which they fall into step.

Each of N oscillators runs at its own natural frequency omega_i, and every pair pulls on the
other's phase with the sine of their difference: d theta_i / dt = omega_i + (K / N) sum over j of
sin(theta_j - theta_i) (Kuramoto). With many of them, and natural frequencies spread evenly about
their mean with one peak there, they stay out of step while the coupling K is weak. Past
K_c = 2 / (pi g(0)), where g(0) is the density of the frequencies at the peak, a share of them
locks together. For a Lorentzian spread of half-width gamma, K_c = 2 gamma, and the order
parameter, how much in step they are, is r = sqrt(1 - K_c / K).

This program has that onset and the Lorentzian order parameter, for infinitely many oscillators.
It does not follow oscillators in time, nor a finite number of them, nor say whether the state in
step is stable, which the source notes is not proved.
"""

# Other programs of the library that this one builds on.
_calculus = use("calculus")

_SOURCE = (
    "Acebron, Bonilla, Perez Vicente, Ritort and Spigler, The Kuramoto model: a simple paradigm"
    " for synchronization phenomena, Rev. Mod. Phys. 77, 137 (2005), doi:10.1103/RevModPhys.77.137"
)
_per_second = quantity("1 s^-1")


def _need(**values):
    """Refuse a value that is not above zero, saying which it was."""
    for name, x in values.items():
        if not x > 0 * x:
            raise ChemError(f"the {name} must be above zero: it is {x}")


def lorentzian_density(frequency, width):
    """The density of natural frequencies g(omega) = (gamma / pi) / (gamma^2 + omega^2) (eq. 13).

    `width` is the half-width gamma. The frequencies are measured from their mean.
    """
    _need(width=width)
    return width / pi / (width**2 + frequency**2)


def critical_coupling(peak_density):
    """K_c = 2 / (pi g(0)): the coupling at which some of the oscillators first lock (eq. 12)."""
    _need(peak_density=peak_density)
    return 2 / (pi * peak_density)


def _peaked(coupling, peak_density):
    """The density of the natural frequencies at their mean is above zero."""
    return peak_density > 0 * peak_density


@law(when=_peaked, source=_SOURCE + ", section II.A, eq. 12")
def kuramoto_onset(coupling, peak_density):
    """Many oscillators coupled through K / N begin to lock at K_c = 2 / (pi g(0)).

    It holds for infinitely many oscillators, each pulled by all others alike, with natural
    frequencies whose density g is the same on both sides of its mean and has its one peak there.
    Below K_c they stay out of step. The coupling and g(0) must be in inverse units of each other.
    """
    return agrees(coupling, critical_coupling(peak_density))


def lorentzian_order(coupling, width):
    """The order parameter r for a Lorentzian spread: sqrt(1 - 2 gamma / K), or 0 up to 2 gamma."""
    _need(coupling=coupling, width=width)
    if not coupling > 2 * width:
        return exact(0)
    return sqrt(1 - 2 * width / coupling)


def _above_lorentzian_onset(order, coupling, width):
    """The half-width is above zero and the coupling is above twice it."""
    return width > 0 * width and coupling > 2 * width


@law(when=_above_lorentzian_onset, source=_SOURCE + ", section II.A, eq. 13 and below")
def lorentzian_synchrony(order, coupling, width):
    """Above K_c = 2 gamma, oscillators with a Lorentzian spread of half-width gamma have
    r = sqrt(1 - K_c / K) (Kuramoto's exact result).

    It is the second solution of the self-consistency r = K r times the integral of
    cos^2 theta g(K r sin theta) from -pi/2 to pi/2 (eq. 11), for infinitely many oscillators.
    """
    return agrees(order, lorentzian_order(coupling, width))


@theorem
def a_lorentzian_spread_locks_at_twice_its_half_width():
    """g(0) = 1 / (pi gamma) gives K_c = 2 gamma, for any half-width."""
    width = 3 * _per_second
    peak = lorentzian_density(0 * _per_second, width)
    return (
        agrees(critical_coupling(peak), 2 * width)
        and kuramoto_onset(2 * width, peak)
        and not kuramoto_onset(width, peak)
        and kuramoto_onset.applies(2 * width, peak)
        and not kuramoto_onset.applies(2 * width, 0 * peak)
    )


@theorem
def the_lorentzian_order_solves_kuramotos_self_consistency():
    """At K = 8 gamma / 3, r = 1/2, and K times the integral of eq. 12 at that r is 1.

    The integral does not use the formula for r: it adds up cos^2 theta g(K r sin theta) piece by
    piece. Its exact value is (sqrt(1 + a^2) - 1) / a^2 = 3/8, with a = K r / gamma = 4/3.
    """
    width, coupling = _per_second, exact("8/3") * _per_second
    order = lorentzian_order(coupling, width)
    # In units of the half-width, so that the integral is of plain numbers.
    pull = exact("8/3") * order

    def locked(angle):
        """cos^2 theta g(K r sin theta), with g in units of 1 / gamma."""
        sine = _calculus.sine(angle)
        return (1 - sine**2) / pi / (1 + (pull * sine) ** 2)

    total = exact("8/3") * _calculus.integral(locked, -pi / 2, pi / 2)
    return (
        agrees(order, exact("1/2"))
        and agrees(total, 1)
        and lorentzian_synchrony(exact("1/2"), coupling, width)
        and not lorentzian_synchrony(exact("3/4"), coupling, width)
    )


@theorem
def oscillators_stay_out_of_step_below_the_onset_and_lock_fully_far_above_it():
    """r is 0 up to K = 2 gamma, and above 0.99 at K = 200 gamma."""
    width = _per_second
    return (
        lorentzian_order(2 * width, width) == 0
        and lorentzian_order(width, width) == 0
        and lorentzian_order(200 * width, width) > exact("0.99")
        and lorentzian_synchrony.applies(exact("1/2"), 3 * width, width)
        and not lorentzian_synchrony.applies(0, 2 * width, width)
        and not lorentzian_synchrony.applies(0, 2 * width, 0 * width)
    )
