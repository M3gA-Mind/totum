"""Face counts in lattice-periodic dry foams."""


def _uniform_equal_pressure_foam(face_counts, equal_pressure, periodic_plateau):
    """The caller attests to equal pressure and a dry lattice-periodic Plateau foam in R³
    with ball cells and disk faces. The nonempty list or tuple of cells in one period
    has the same positive integer face count for every cell.
    """
    return (
        equal_pressure is True
        and periodic_plateau is True
        and type(face_counts) in (list, tuple)
        and bool(face_counts)
        and all(
            type(count) is int and count > 0 and count == face_counts[0] for count in face_counts
        )
    )


@law(
    when=_uniform_equal_pressure_foam,
    source="Kusner, The Number of Faces in a Minimal Foam (1992), pp. 683-686",
)
def minimum_faces_in_lattice_foam(face_counts, equal_pressure: bool, periodic_plateau: bool):
    """Each cell in the stated foam has at least fourteen faces.

    Kusner's lower bound on the average is above thirteen. Since the supplied counts
    are identical integers, the average is the count of each cell. Equal pressure makes
    each film minimal. Plateau geometry means three films meet at 120 degrees along an
    edge and the edges meet at the tetrahedral angle. The caller establishes those
    geometric and pressure hypotheses and counts each cell in one period once.
    The curved Kelvin foam attains fourteen faces. The bound concerns face count.
    """
    return face_counts[0] >= 14


@theorem
def kelvins_cell_attains_the_face_bound():
    """The curved Kelvin cell has six quadrilateral and eight hexagonal faces."""
    return minimum_faces_in_lattice_foam((6 + 8,), True, True)


@theorem
def a_mixture_of_face_counts_is_outside_the_per_cell_bound():
    """An average above thirteen can include a cell with thirteen faces."""
    return not minimum_faces_in_lattice_foam.applies((13, 15), True, True)
