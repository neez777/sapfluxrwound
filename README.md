# sapfluxrwound

Wound correction coefficients for heat ratio method (HRM) sap flow probes.

Drilling holes for the needles damages the sapwood around them, so a probe
under-reads the flow. Burgess et al. (2001) published correction coefficients
for needles 5 and 6 mm from the heater. sapfluxrwound makes them for other symmetrical
probes, with a numerical model of a heat pulse in wounded sapwood that
reproduces the published tables to within 2%. It is a companion to
[sapfluxr](https://github.com/neez777/sapfluxr), which applies the correction.

## Do you need it?

sapfluxr already has coefficients for 5, 6, 7.5 and 8 mm needle spacing, in wood
with a thermal diffusivity of 0.0025 cm²/s. Use sapfluxrwound for any other
spacing or diffusivity.

## Use

```r
library(sapfluxrwound)

# Needle spacing and diameter in mm
coefs <- wound_coefficients(spacing = 7, needle_diameter = 1.3)
save_wound_coefficients(coefs, "wound_7mm.csv")
```

Then in sapfluxr:

```r
x <- correct_wound(x, coefficients = "wound_7mm.csv")
```

Coefficients for these probes, with a 2 s pulse, are included and return at once:

| Needle spacing | Needle diameter | From |
|---|---|---|
| 5 and 6 mm | 1.3 mm | the tables of Burgess et al. (2001) |
| 6.5 to 10 mm | 1.0 to 2.0 mm | the model |

For any other probe the model runs, which takes about 50 minutes on one core
with 1.3 mm needles. Set `cores` to use more:

```r
coefs <- wound_coefficients(spacing = 12, needle_diameter = 2.4, cores = 8)
```

### Wood with another thermal diffusivity

Give the thermal diffusivity (cm²/s) that the velocities were calculated with:

```r
coefs <- wound_coefficients(spacing = 7, needle_diameter = 1.3, diffusivity = 0.0020)
save_wound_coefficients(coefs, "wound_7mm_k0.002.csv")
```

From 0.0014 to 0.0040 the included coefficients are adjusted, which takes no
time. For 0.0020 to 0.0035 they are within about 2% of a full run of the model
for the linear equation, and 3% for the cubic. Coefficients are only right for
velocities calculated with the same diffusivity, so sapfluxr warns when a file's
is different.

`model_wound_coefficients()` gives full control of the model's settings.

## Install

The package contains C++ code, so installing it from GitHub needs
[Rtools](https://cran.r-project.org/bin/windows/Rtools/) on Windows or the
Xcode Command Line Tools on macOS (`xcode-select --install`).

```r
# install.packages("remotes")
remotes::install_github("neez777/sapfluxrwound")
```

## References

Burgess S.S.O., Adams M.A., Turner N.C., Beverly C.R., Ong C.K., Khan A.A.H.
& Bleby T.M. (2001) An improved heat pulse method to measure low and reverse
rates of sap flow in woody plants. *Tree Physiology* 21, 589-598.
[doi:10.1093/treephys/21.9.589](https://doi.org/10.1093/treephys/21.9.589)

Swanson R.H. & Whitfield D.W.A. (1981) A numerical analysis of heat pulse
velocity theory and practice. *Journal of Experimental Botany* 32, 221-239.
[doi:10.1093/jxb/32.1.221](https://doi.org/10.1093/jxb/32.1.221)
