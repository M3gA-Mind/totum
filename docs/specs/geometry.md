# Exact Euclidean geometry

`point` uses Totum's existing `Vector` with two or three exact coordinates. `distance_squared` and
`cosine` are ordinary scalar formulas, so claims about them use the existing `show` search and
certificate checker.

```python
from fractions import Fraction
from totum import distance_squared, point

assert distance_squared(point(0, 0), point(Fraction(3, 2), 2)) == Fraction(25, 4)
```

This squared distance is exactly `25/4`. The coordinates may also be unknown formulas; a claim about
the resulting squared distance is proved as a scalar claim.

`cosine(a, b)` is `dot(a, b) / sqrt(dot(a, a) * dot(b, b))`. Both vectors must be nonzero wherever a
claim uses the cosine. State `norm_squared(a) > 0` and `norm_squared(b) > 0` with `given` or prove
them with `show`; division by a length that could be zero is refused. The cosine remains a scalar
formula, and its range or other properties are proved with the usual `show` operation.

`crystallographic_restriction(transform, metric)` checks a 2 by 2 integer transform of determinant
one against a positive definite rational Gram matrix. The independent certificate checker verifies
the isometry equation `Tᵀ G T = G`, computes its integer trace, and gives the only possible finite
rotation order: trace `-2, -1, 0, 1, 2` gives order `2, 3, 4, 6, 1`. This checks an exact candidate
and its conclusion. The trace argument is the 2D restriction: an isometry has eigenvalues on the
unit circle, so its trace lies between -2 and 2; integrality leaves those five values. This does not
handle reflections, higher dimensions, noninteger transforms, or infer coordinates of a molecule.

Points are vectors of size two or three. Distances and cosines require matching sizes. Coordinates
must obey the exact scalar and unit rules of vectors; floats are refused. This adds no second vector
type and no angle approximation.
