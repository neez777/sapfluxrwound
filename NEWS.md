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
* `save_wound_coefficients()` saves them, with the probe's needle spacing and
  diameter, as a CSV file for sapfluxr.
