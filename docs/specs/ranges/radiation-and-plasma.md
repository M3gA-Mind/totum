---
description: The checked ranges of radiation, electric multipoles, Maxwell stress, and plasma laws.
---

# Radiation and plasma ranges

These laws continue the [ranges catalog](../ranges.md#ranges-that-are-checked).

| Law | Program | Holds when |
| --- | --- | --- |
| `electric_multipoles` | `electrostatics` | The observation radius is positive and exceeds the radius of every source charge. |
| `lienard_wiechert` | `radiating_charges` | The observer is away from the retarded charge, whose speed is below the speed of light. |
| `lienard_wiechert_fields` | `radiating_charges` | The observer is away from the retarded charge, whose speed is below the speed of light. |
| `lienard_integrated_power` | `radiating_charges` | The flux scale is nonnegative, beta squared is in [0, 1), and the correction is in [0, beta_squared times scale]. |
| `larmor_at_rest` | `radiating_charges` | The flux scale is nonnegative. |
| `magnetic_dipole_radiation` | `radiating_charges` | The squared dipole acceleration is nonnegative and the vacuum coefficient is positive. Source size over reduced wavelength, reduced wavelength over distance, and source speed over c are each in [0, 1/40). |
| `vacuum_dipole_spin_down` | `neutron_stars` | Spin, inertia, squared transverse moment, vacuum coefficient and radius are positive. Surface speed is below c/40, and the magnitude of spin acceleration is at most Ω²/40. Vacuum, fixed dipole and fixed inertia must each be 1. |
| `vacuum_dipole_braking_index` | `neutron_stars` | The vacuum spin-down range holds and the spin rate is decreasing (Ω̇ < 0). |
| `tidal_deformability` | `neutron_stars` | The compactness is above zero and below a half, and the Love number is not below zero. |
| `cherenkov_angle` | `radiating_charges` | The phase index exceeds one and the particle is subluminal but faster than the wave. |
| `cherenkov_onset` | `radiating_charges` | The phase index exceeds one. |
| `synchrotron_critical_frequency` | `radiating_charges` | The curvature radius is positive and the Lorentz factor is at least ten. |
| `synchrotron_power` | `radiating_charges` | The Lorentz factor is at least one and the field is above zero. |
| `synchrotron_cooling` | `radiating_charges` | The Lorentz factor is at least ten and the field across the motion is above zero. |
| `synchrotron_spectral_index` | `radiating_charges` | The electron index p is above 1/3. |
| `inverse_compton` | `radiating_charges` | The Lorentz factor is at least one, the light has energy, and twice gamma times the photon energy is below m c^2. |
| `brightness_temperature_limit` | `radiating_charges` | The turnover frequency and the brightness temperature there are above zero, and the ratio of losses is a plain number. |
| `abraham_lorentz` | `radiating_charges` | Mass is positive, speed is below c/40, and the driving time exceeds 100 reaction times. |
| `maxwell_stress_component` | `electromagnetism` | The diagonal energy term is nonnegative, or zero for an off-diagonal entry. |
| `plane_wave_energy_flux` | `electromagnetism` | The cycle-averaged energy density is nonnegative. |
| `radiation_pressure` | `electromagnetism` | The intensity of the incident wave is nonnegative. |
| `vlasov` | `plasma_waves` | The species has strictly positive particle mass. |
| `ideal_mhd_momentum` | `plasma_waves` | Mass density and permeability are strictly positive. |
| `ideal_mhd_continuity_and_closure` | `plasma_waves` | The mass density is positive, the pressure is nonnegative, and gamma exceeds one. |
| `alfven_dispersion` | `plasma_waves` | A uniform ideal-MHD background has positive mass density and permeability. |
| `magnetosonic_dispersion` | `plasma_waves` | Sound and Alfvén speeds are nonnegative, and the propagation cosine is in [-1, 1]. |
| `bohm_gross` | `plasma_waves` | The cold plasma frequency is positive and 0 < k λ_D ≤ 0.1. |
| `landau_damping` | `plasma_waves` | The cold plasma frequency is positive and 0 < k λ_D ≤ 0.1. |
| `bennett_pinch` | `plasma_waves` | Integrated excess pressure is nonnegative and permeability is positive. |
| `cylinder_safety_factor` | `magnetic_confinement` | The radii, the field, and the current are above zero, and the column is thinner than the ring is wide: a below R. |
| `greenwald_limit` | `magnetic_confinement` | The current and the minor radius are above zero. |
| `knight_relation` | `ionosphere` | The density and the temperature of the source electrons are above zero, the drop is not below zero, and the field below is stronger than at the source: R_B above 1. |
| `wave_breaking_caps_the_wake` | `laser_plasma` | The density of electrons and the field are above zero. |
| `light_holds_an_electron_at_this_energy` | `laser_plasma` | The field and the frequency of the light are above zero, the energy is not below zero, and the normalized amplitude a_0 is below 1, so the electron quivers slower than light. |
| `the_field_leads_below_a_beta_of_one` | `plasma` | The pressure is above zero and the field is not zero, so the ratio means something. |
| `electrons_run_away_above_the_critical_field` | `plasma` | The field, the density and the Coulomb logarithm are above zero. |
| `light_stops_above_the_critical_density` | `plasma` | The density and the wavelength are above zero. |
| `spitzer` | `plasma` | The resistivity and the temperature are above zero, the charge is a whole number from 1 up, and the Coulomb logarithm is at least 5, so that far collisions outweigh near ones. |
