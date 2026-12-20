"""Words for biology that are also steps of a proof: `show_gene_reaction`."""

import sys
from copy import deepcopy

from totum.algebra.markov import (
    finite_state_projection_certificate as finite_state_projection_certificate,
)
from totum.certificates import Refused, _check_gene_reaction
from totum.checking.evidence import (
    assume,
    keep_shown,
)
from totum.errors import ChemError
from totum.prover.motion import Shown


def show_gene_reaction(data: dict[str, object], *, enabled: bool) -> bool:
    """Certify translation and a Boolean gene rule under explicit cited assignments.

    The data include public coding sequences. Use the cells_gene_reactions library to
    prepare them. The certificate retains the input and checks no bibliographic claims.
    """
    copied = deepcopy(data)
    copied["enabled"] = enabled
    try:
        cited, _ = _check_gene_reaction(copied)
    except Refused as error:
        raise ChemError(str(error)) from None
    assume(cited, sys._getframe(1).f_code)
    keep_shown(Shown("gene_reaction", (), gene_reaction=copied))
    return True
