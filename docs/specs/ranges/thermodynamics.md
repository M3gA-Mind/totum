---
description: The checked ranges of thermodynamic laws and ensemble identities.
---

# Thermodynamic law ranges

| Law | Program | Holds when |
| --- | --- | --- |
| `heat_at_fixed_volume_or_pressure` | `thermodynamics` | The heat capacity is positive. |
| `ideal_gas_adiabatic_temperature` | `thermodynamics` | Temperatures and both volume factors are positive. |
| `otto_efficiency` | `thermodynamics` | The adiabatic compression temperature factor is greater than one. |
| `diesel_temperature_after_heat_input` | `thermodynamics` | Temperatures are positive, and the compression factor and cutoff ratio exceed one. |
| `diesel_temperature_after_expansion` | `thermodynamics` | Temperatures are positive, the cutoff ratio exceeds one, and the compression factor exceeds the cutoff factor, which exceeds one. |
| `diesel_heat_input` | `thermodynamics` | The thermal energy scale is positive, and compression, cutoff and gamma exceed one. |
| `diesel_heat_rejection` | `thermodynamics` | The thermal energy scale is positive, the cutoff ratio exceeds one, and the compression factor exceeds the cutoff factor, which exceeds one. |
| `diesel_efficiency` | `thermodynamics` | The cutoff ratio, cutoff volume factor and heat capacity ratio exceed one, and the compression volume factor exceeds the cutoff volume factor. |
| `reservoir_entropy` | `thermodynamics` | The reservoir temperature is positive. |
| `refrigerator_carnot_limit` | `thermodynamics` | COP is nonnegative, the hot reservoir is warmer than the cold one, and the cold reservoir is above 0 K. |
| `fundamental_differential` | `fundamental_thermodynamics` | Temperature, volume, and amount are positive. |
| `euler_energy` | `fundamental_thermodynamics` | Temperature, volume, and amount are positive. |
| `euler_differential` | `fundamental_thermodynamics` | Temperature, volume, and amount are positive. |
| `gibbs_duhem` | `fundamental_thermodynamics` | Temperature, volume, and amount are positive. |
| `phase_field_count` | `fundamental_thermodynamics` | At least one component and at least one phase coexist. |
| `one_constraint_per_phase` | `fundamental_thermodynamics` | At least one component and at least one phase coexist. |
| `freedom_after_constraints` | `fundamental_thermodynamics` | At least one component and at least one phase coexist. |
| `gibbs_phase_rule` | `fundamental_thermodynamics` | At least one component and at least one phase coexist. |
| `maxwell_internal_energy` | `fundamental_thermodynamics` | A twice continuously differentiable energy formula at positive amount. |
| `maxwell_enthalpy` | `fundamental_thermodynamics` | A smooth energy formula at positive amount with P_V nonzero at fixed S. |
| `maxwell_helmholtz` | `fundamental_thermodynamics` | A smooth energy formula at positive amount with T_S nonzero at fixed V. |
| `maxwell_gibbs` | `fundamental_thermodynamics` | A twice continuously differentiable energy formula at positive amount with a nonsingular (T, P) Jacobian. |
| `constant_volume_response` | `fundamental_thermodynamics` | Positive temperature. |
| `constant_pressure_response` | `fundamental_thermodynamics` | Positive temperature. |
| `heat_capacity_difference` | `fundamental_thermodynamics` | Positive temperature, nonzero U_SS, and a nonsingular fixed-amount energy Hessian. |
| `thermal_stability` | `fundamental_thermodynamics` | Positive temperature and positive entropy curvature at fixed volume and amount. |
| `mechanical_stability` | `fundamental_thermodynamics` | Positive volume and a positive definite fixed-amount energy Hessian. |
| `isothermal_enthalpy_response` | `fundamental_thermodynamics` | Positive volume, amount, and temperature. |
| `joule_thomson_coefficient` | `fundamental_thermodynamics` | Positive volume, amount, temperature, and isobaric heat capacity. |
| `ideal_gas_throttling` | `fundamental_thermodynamics` | Positive pressure, volume, amount, temperature, heat capacity, and isobaric volume slope. |
| `van_der_waals_inversion_numerator` | `fundamental_thermodynamics` | Positive T, a and b, and molar density from zero up to but below 1/b. |
| `dilute_van_der_waals_inversion` | `fundamental_thermodynamics` | Positive temperature and positive van der Waals constants a and b. |
| `van_t_hoff` | `heat_and_pressure` | The change in heat capacity times the temperature span is under a tenth of the heat. |
| `ideal_mixture_balance` | `heat_and_pressure` | The total pressure is at most 100 bar. |
| `canonical_mean_energy` | `canonical_ensemble` | Positive absolute temperature and a nonempty list or tuple of microstate energies. |
| `canonical_pressure` | `canonical_ensemble` | Positive absolute temperature and a nonempty list or tuple of differentiable levels. |
| `canonical_free_energy` | `canonical_ensemble` | The absolute temperature is positive. |
| `helmholtz_entropy` | `canonical_ensemble` | The absolute temperature is positive. |
| `canonical_entropy` | `canonical_ensemble` | The absolute temperature is positive. |
| `quadratic_equipartition` | `statistical_mechanics` | Positive stiffness in energy units and positive absolute temperature. |
| `monatomic_entropy` | `statistical_mechanics` | Positive amount, volume, particle mass and temperature, with fewer than one particle per 100 thermal cells. |
| `identical_gas_mixing` | `statistical_mechanics` | Both amounts are positive, at the same temperature and molar volume, and have fewer than one particle per 100 thermal cells. |
