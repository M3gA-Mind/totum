---
description: The checked ranges of isotropic elasticity and uniaxial Hooke laws.
---

# Elasticity law ranges

| Law | Program | Holds when |
| --- | --- | --- |
| `isotropic_hooke` | `elasticity` | The strain component has magnitude below 1/1000 and the diagonal trace below 3/1000. |
| `poisson_ratio` | `elasticity` | The bulk and shear moduli are positive, and Poisson's ratio is between -1 and 1/2. |
| `youngs_modulus` | `elasticity` | The bulk and shear moduli are positive. |
| `bulk_modulus_from_young` | `elasticity` | The two moduli are positive, and Poisson's ratio is between -1 and 1/2. |
| `shear_modulus_from_young` | `elasticity` | The two moduli are positive, and Poisson's ratio is between -1 and 1/2. |
| `bulk_modulus` | `elasticity` | The volume strain has magnitude below 3/1000 and the bulk modulus is positive. |
| `shear_modulus` | `elasticity` | The engineering shear strain has magnitude below 2/1000 and the shear modulus is positive. |
| `hooke` | `elasticity` | The strain has magnitude below one thousandth. |
| `beam_bending` | `elasticity` | Positive modulus, area moment and outer distance, with strain magnitude below 1/1000. |
| `euler_buckling` | `elasticity` | Young's modulus, the second area moment, and the effective column length are positive. |
| `_torsion_with_polar_moment` | `elasticity` | Positive radius, shear modulus and polar area moment, and surface strain below 2/1000. |
| `round_rod_torsion` | `elasticity` | The radius and shear modulus are positive and the surface shear strain is below 2/1000. |
| `p_wave_speed` | `elasticity` | Speed, bulk modulus, shear modulus, and density are positive. |
| `s_wave_speed` | `elasticity` | Speed, shear modulus, and density are positive. |
| `rayleigh_wave_speed` | `elasticity` | Rayleigh speed is positive and sub-shear, and the inferred bulk modulus is positive. |
| `griffith_fracture` | `elasticity` | Tensile stress, Young's modulus, crack half-length, and surface energy are positive. |
| `hooke` | `solids` | The strain has magnitude below one thousandth. |
