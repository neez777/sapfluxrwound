# sapfluxrwound 0.1.0

* First version. The numerical wound model, `model_wound_coefficients()` and
  the modelled coefficients for 6.5 to 10 mm needle spacing were moved out of
  sapfluxr (commit `f005594`), where they were developed. The solver and its
  settings are unchanged.
* The published 5 and 6 mm tables that the model is checked against hold only
  the 11 wound widths in Burgess et al. (2001). Rows for 0.25, 0.27 and
  0.29 cm, which are not in the paper, were removed, and six 6 mm *b* values
  that were 0.0001 too low were corrected. The modelled coefficients don't
  change.
* `wound_coefficients()` returns coefficients for a probe, from the shipped
  set when it covers the probe and from the model otherwise.
* `wound_coefficients(diffusivity = )` gives coefficients for wood with another
  thermal diffusivity. From 0.0014 to 0.0040 cm^2/s the shipped coefficients
  are adjusted, which takes no time; otherwise the model runs. For 0.0020 to
  0.0035 the adjusted coefficients are within about 2% of the full model for the
  linear equation and 3% for the cubic. They are only right for velocities
  calculated with the same diffusivity.
* `wound_coefficients()` returns the published tables (Burgess et al. 2001) for
  5 and 6 mm needle spacing with 1.3 mm needles, where it used to run the model.
  They cover wounds of 0.17 to 0.30 cm. `model_wound_coefficients()` still gives
  the modelled version.
* Coefficient tables and files have a new column, `diffusivity_cm2_s`, the
  thermal diffusivity they are for. Adjusted coefficients say so in `source` and
  have no `r_squared`.
* `save_wound_coefficients()` saves them, with the probe's needle spacing and
  diameter, as a CSV file for sapfluxr.
