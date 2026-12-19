"""Three photons that no plan can explain: surely if they are perfect, and in shares if real (2000).

A Bell test needs many pairs, and counts how often they agree. Greenberger, Horne, and Zeilinger
found that three particles make a sharper case. Ask each of three photons one of two questions, x or
y. Quantum mechanics says that the answers to xyy, yxy, and yyx surely multiply to -1. If photons
carried their answers along, those to xxx would then have to multiply to -1 as well, since each y
answer is used twice. Quantum mechanics says that they surely give +1.

Pan, Bouwmeester, Daniell, Weinfurter, and Zeilinger asked real photons (Nature 403, 515, 2000).
Theirs were not perfect, so the case has to be made with fractions after all.
"""

from itertools import product

# The laws this experiment rests on, each a program in the library.
source("pan-2000", "Pan and others, Nature 403, 515 (2000)", year=2000)

entanglement = use("entanglement")
errors = use("errors")
m = use("matrices")
mixed_states = use("mixed_states")

# The four questions: x or y for each photon. Quantum mechanics is sure of the
# product of each.
questions = ("xyy", "yxy", "yyx", "xxx")
expected = {"xyy": -1, "yxy": -1, "yyx": -1, "xxx": 1}

# The share of all triples that came out as quantum mechanics says, and that did not, for the first
# three questions together. The caption of figure 3 gives both with these errors. Two shares that
# add up to one should have the same error, and the paper does not say why these differ.
source = "pan-2000"
right, wrong = measured("0.85(4)", source), measured("0.15(2)", source)

# The share of triples that answered xxx as quantum mechanics says, from the
# same paper. This is the measurement that the theorems hold plans against.
right_in_xxx = measured("0.87(4)", source)

# Asking x or y is measuring along one of two directions, with the Pauli
# matrices X and Y.
letters = {"x": m.pauli[0], "y": m.pauli[1]}


def ask(question, rho):
    """The average of the product of three answers."""
    # One matrix for each photon, side by side, for the three answers
    # multiplied.
    first, second, third = (letters[letter] for letter in question)
    return mixed_states.average(m.together(m.together(first, second), third), rho)


# All three shake along one line, or all along the other.
perfect = entanglement.density(entanglement.cat(3))

# Pure noise: each of the 8 ways for three photons to answer is as likely.
nothing = m.identity(8) / 8


def real_state(visibility):
    """A state that is the perfect one in so many cases, and pure noise in all others."""
    return perfect * visibility + nothing * (1 - visibility)


def plans():
    """Every way to settle the answers beforehand: one for x and one for y, for each photon."""
    for answers in product((1, -1), repeat=6):
        yield [{"x": answers[2 * k], "y": answers[2 * k + 1]} for k in range(3)]


def says(plan, question):
    """The product of the answers that a plan gives."""
    total = 1
    for photon, letter in zip(plan, question, strict=True):
        total *= photon[letter]
    return total


@theorem
def one_triple_would_be_enough():
    """The perfect state is sure of all four products, and none of the 64 plans has all four."""
    # Quantum mechanics gives each product for sure. No plan does, as each y is
    # used twice.
    return {q: ask(q, perfect) for q in questions} == expected and not any(
        all(says(plan, q) == expected[q] for q in questions) for plan in plans()
    )


@theorem
def a_plan_pays_for_every_right_answer():
    """A plan that is right for xxx is wrong for one of the other three, or for all of them.

    So for any mixture of plans, the share that is right for xxx is at most the sum of the shares
    that are wrong for the others.
    """
    # Counted as whole numbers: right for xxx is 1, and the others count each
    # time they give +1.
    return all(
        (says(plan, "xxx") == 1) <= sum(says(plan, q) == 1 for q in questions[:3])
        for plan in plans()
    )


@theorem
def real_photons_had_no_plan():
    """Plans could be right for xxx in at most 45% of cases, and the photons were in 87%.

    This holds even if all errors are three times as printed, and all in favor of plans. The gap is
    8 spreads if 45% is good to 3%, as two of the authors wrote later, and 87% to 4%. They say "over
    8 standard deviations". If the 15% are only good to 4%, like the 85%, it is still 5.

    All of this assumes that the photons which were found are a fair sample, as most were lost.
    """
    # The measured share right for xxx, less the most that plans allow: three
    # times the share wrong. Then the spread of that gap: as two of the authors
    # have it, and with every share good to 4%.
    gap = exact("0.87") - 3 * exact("0.15")
    theirs = errors.together(exact("0.04"), exact("0.03"))
    careful = errors.together(*[exact("0.04")] * 4)
    return right_in_xxx - 3 * wrong > 0 and gap > 8 * theirs and gap > 5 * careful


@theorem
def the_first_three_predict_the_fourth():
    """Photons that are right in 85% of cases there should be right in 85% for xxx as well.

    One number is taken from the first three: a share of 85% stands for a visibility of 70%. If the
    noise has no pattern, xxx follows. They were right in 87%, with an error of 4%, so this is a
    weak test: it shows that the two differ by less than 15%, if the error is three times that.
    The 71% that the authors give is what all four shares make on average, so it is not used here.
    """
    share = exact("0.85")

    # A share right of (1 + v) / 2 is a visibility v = 2 share - 1: 70% here.
    rho = real_state(2 * share - 1)
    return (
        all(ask(q, rho) == expected[q] * exact("0.70") for q in questions)
        and (1 + ask("xxx", rho)) / 2 == share
        and abs(right_in_xxx - share) < exact("0.15")
        and 2 * (3 * share + exact("0.87")) / 4 - 1 == exact("0.71")
    )


@theorem
def half_of_the_noise_would_have_been_too_much():
    """The four averages add up to at most 2 for plans (Mermin), and to 4 times the visibility here.

    So below a visibility of one half the photons would have shown nothing.
    """

    def total(answer):
        """The first three averages less that of xxx, as a size."""
        return abs(answer("xyy") + answer("yxy") + answer("yyx") - answer("xxx"))

    # The best that any of the 64 plans does, and what quantum mechanics gives
    # through noise.
    best = max(total(lambda q, plan=plan: says(plan, q)) for plan in plans())
    return best == 2 and all(
        total(lambda q, v=v: ask(q, real_state(v))) == 4 * v for v in (1, 1 / 2, exact("0.71"))
    )


# Prints:
#
#     how often the three answers to xxx multiply to +1
#       any plan, at most         0.45  ##################
#       the other three questions 0.85  ##################################
#       measured                  0.87  ###################################
#       quantum, without noise    1.00  ########################################
#
@main
def ask_three_photons():
    """Print how often xxx gives +1: for plans, predicted, and measured."""
    print("how often the three answers to xxx multiply to +1")

    # Plans allow at most three times the share that the first three questions
    # got wrong.
    for name, share in (
        ("any plan, at most", 3 * wrong),
        ("the other three questions", right),
        ("measured", right_in_xxx),
        ("quantum, without noise", quantity("1")),
    ):
        print(f"  {name:26}{float(share.value):4.2f}  {'#' * round(float(share.value) * 40)}")
