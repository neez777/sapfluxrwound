# sapfluxrwound 0.1.0

* First version. The numerical wound model, `model_wound_coefficients()` and
  the modelled coefficients for 6.5 to 10 mm needle spacing were moved out of
  sapfluxr (commit `f005594`), where they were developed. The solver and its
  settings are unchanged.
* `wound_coefficients()` returns coefficients for a probe, from the shipped
  set when it covers the probe and from the model otherwise.
* `save_wound_coefficients()` saves them, with the probe's needle spacing and
  diameter, as a CSV file for sapfluxr.
