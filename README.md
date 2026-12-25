# sapfluxrwound

**How a heat pulse moves through wounded sapwood, and how to correct for it**

sapfluxrwound calculates wound correction coefficients for heat ratio method
(HRM) sap flow probes. It is a companion to
[sapfluxr](https://github.com/neez777/sapfluxr), which applies them.

This page explains the theory and the maths. If you only need coefficients, go to
[Using the package](#using-the-package).

![Animation of modelled temperature around three needles for 100 seconds after a heat pulse, without a wound and with a 2.4 mm wound. The heat drifts downstream in both, but in the wound the two needles warm by more similar amounts and the heat ratio method reads 9.8 instead of 18.6 cm per hour.](man/figures/heat-pulse.gif)

*A heat pulse in modelled sapwood, with sap carrying heat to the right at 20 cm/h
in both panels. The white dots drift at that velocity and stand still where no
sap flows (between the dashed lines). In the wound, the two needles warm by more
similar amounts, so HRM reports 9.8 cm/h. Temperatures are relative to the
highest rise at the downstream needle without a wound, and the colour scale is
logarithmic.*

## Summary

A heat pulse probe damages the wood it is installed in. Sap stops flowing around
the needles, and the probe reports about half of the true velocity. No exact
formula describes heat in wounded wood, so the correction has to come from a
numerical model. sapfluxrwound divides a slice of sapwood into 0.1 mm squares,
imposes a known velocity, follows a heat pulse through the wound and past the
needles, and calculates what the probe would report. Repeating the experiment at
nine velocities gives the coefficients that turn the reported velocity back into
the true one. The model reproduces the published coefficients for needles 5 and
6 mm from the heater (Burgess et al., 2001) to within 2%, and makes new ones for
other probes and other wood.

## 1. The heat ratio method in undamaged wood

An HRM probe has three needles in a line along the stem: a heater in the middle,
and a temperature sensor the same distance upstream and downstream of it. After a
short pulse of heat, moving sap warms the downstream needle more than the
upstream one.

In undamaged wood, the temperature rise around an ideal line heater has an exact
solution (Marshall, 1958). With *x* the distance along the stem, *y* the distance
around it and *t* the time since the pulse:

```math
T(x,y,t)=\frac{q}{4\pi t\sqrt{K_xK_y}}\,
\exp\left[-\frac{(x-Vt)^2}{4k_xt}-\frac{y^2}{4k_yt}\right]
\qquad (1)
```

where *q* is the heat released per unit length of heater, *K* is thermal
conductivity, *k* is thermal diffusivity (each along the stem, *x*, or around it,
*y*) and *V* is the heat pulse velocity. For needles at *x* = *s* and
*x* = −*s*, almost everything cancels when one temperature is divided by the
other:

```math
\frac{T_d}{T_u}=\exp\left(\frac{sV}{k_x}\right)
\quad\Rightarrow\quad
V=\frac{k_x}{s}\,\ln\left(\frac{T_d}{T_u}\right)
\qquad (2)
```

The ratio depends on neither the time nor the amount of heat, which is what makes
the method so useful, including for slow and reverse flow.

## 2. What a wound changes

Drilling and inserting needles cuts and crushes the vessels that carry sap
(Barrett et al., 1995). Heat must then cross a strip of still wood to reach the
needles, and equation 1 no longer applies. The model keeps the physics behind
that equation, the heat equation, but lets the properties of the wood change from
place to place:

```math
C\frac{\partial T}{\partial t}=
\underbrace{\frac{\partial}{\partial x}\left(K_x\frac{\partial T}{\partial x}\right)
+\frac{\partial}{\partial y}\left(K_y\frac{\partial T}{\partial y}\right)}_{\text{heat soaks}}
-\underbrace{C_s\,u\,\frac{\partial T}{\partial x}}_{\text{sap carries heat}}
+\underbrace{Q}_{\text{heater}}
\qquad (3)
```

```math
u(x,y)=
\begin{cases}
0 & \text{in the wound } (|y|\le w/2) \text{ or a needle}\\
V_c & \text{everywhere else}
\end{cases}
\qquad (4)
```

Here *C* is the heat capacity per unit volume (*C*<sub>s</sub> for sapwood), *Q*
is the heat released in the heater needle, *w* is the width of the wound and
*V*<sub>c</sub> is the true velocity. Following Swanson and Whitfield (1981), the
wound is a strip along the line of needles that conducts heat but carries no sap.
The needles are circles of stainless steel, which conducts heat far better than
wood.

| Input | Default | Source |
|---|---|---|
| Sapwood diffusivity along the stem, *k* | 0.0025 cm²/s | Marshall (1958) |
| Sapwood conductivity along the stem, *K*<sub>x</sub> | 0.0076 W/cm/K | Swanson & Whitfield (1981) |
| Conductivity along the stem over that around it, *K*<sub>x</sub>/*K*<sub>y</sub> | 1.61 | Calibrated (section 6) |
| Steel conductivity and heat capacity | 0.16 W/cm/K and 4.0 J/cm³/K | Typical values |
| Heat pulse | 2 s | Setting |
| Reading window | 60 to 100 s from the start of the pulse | Burgess et al. (2001) |

## 3. Solving it on a 0.1 mm grid

![Animation of the 0.1 mm squares around the heater needle for the first 10 seconds. Heat spreads from the needle across the wound and into the sapwood. A diagram beside it shows that every square exchanges heat with its four neighbours, and that sap also carries heat downstream except in the wound and needles.](man/figures/heat-grid.gif)

*The squares around the heater, one 0.1 s step at a time for the first 3 s and
faster after that. The dashed line is the edge of a 2.4 mm wound.*

The slice of sapwood is divided into squares 0.1 mm wide. In every square,
equation 3 becomes simple arithmetic with its four neighbours. For the square in
column *i* and row *j*, showing only the subscripts that change:

```math
C\frac{\mathrm{d}T}{\mathrm{d}t}=
\frac{K_{i+\frac12}(T_{i+1}-T_i)-K_{i-\frac12}(T_i-T_{i-1})}{\Delta x^2}
+\frac{K_{j+\frac12}(T_{j+1}-T_j)-K_{j-\frac12}(T_j-T_{j-1})}{\Delta y^2}
-C_s\,u\,\frac{T_{i+1}-T_{i-1}}{2\Delta x}+Q
\qquad (5)
```

The first two terms are the red arrows in the diagram, and the third is the blue
one. Between two squares of different material, the conductivity is their harmonic
mean, which gives the right rate of heat flow where wood meets steel:

```math
K_{i+\frac12}=\frac{2K_iK_{i+1}}{K_i+K_{i+1}}
\qquad (6)
```

A square that the edge of the wound passes through carries sap in proportion to
the part of it outside the wound, so wounds don't have to be a whole number of
squares wide.

Time moves in steps of 0.1 s. Working out each new temperature only from the old
ones can become unstable, so each step is split into two halves (Peaceman &
Rachford, 1955). The first half solves all the rows for their new temperatures at
once, and the second half does the same for the columns:

```math
\begin{aligned}
\left(1-\tfrac{\Delta t}{2}L_x\right)T^{*}&=\left(1+\tfrac{\Delta t}{2}L_y\right)T^{n}+\tfrac{\Delta t}{2}\tfrac{Q}{C}\\
\left(1-\tfrac{\Delta t}{2}L_y\right)T^{n+1}&=\left(1+\tfrac{\Delta t}{2}L_x\right)T^{*}+\tfrac{\Delta t}{2}\tfrac{Q}{C}
\end{aligned}
\qquad (7)
```

where *L*<sub>x</sub> and *L*<sub>y</sub> are the parts of equation 5 along and
around the stem, divided by *C*, and *T*\* is the temperature halfway through the
step.

One half of the slice mirrors the other, so only one half is calculated. The edges
are far enough away that heat never reaches them in a meaningful amount. For the
probe in the animation, one run has about 256,000 squares and 1,000 time steps.
Green et al. (2003) used the same square size and time step to model wounds for
two other heat pulse methods. Halving both changes the coefficients by less than
0.1%.

## 4. Reading the virtual probe

The model gives the temperature at the centre of each needle, which is treated
like a real reading. HRM is applied to 41 readings, one every second from 60 to
100 s:

```math
V_h=3600\,\frac{k}{s}\,\ln\left(\frac{1}{41}\sum_{t=60}^{100}\frac{T_d(t)}{T_u(t)}\right)
\qquad (8)
```

*V*<sub>h</sub> is the velocity the probe would report, in cm/h, with *k* in
cm²/s and *s* in cm. At a true velocity of 20 cm/h, with 1.3 mm needles 7.5 mm
from the heater:

| In the wood | HRM reports (cm/h) |
|---|---|
| Nothing (temperatures read without needles) | 20.0 |
| Needles, no wound | 18.6 |
| Needles in a 2.4 mm wound | 9.8 |

The first row shows that the model returns the right answer where the theory in
section 1 applies. The other two show that most of the error comes from the wound.

## 5. From velocities to coefficients

The experiment is repeated at nine true velocities from 2 to 40 cm/h. Two
equations are fitted to the nine pairs of true and reported velocity, both passing
through zero so that no flow stays no flow (Burgess et al., 2001):

```math
V_c=B\,V_h
\qquad\text{or}\qquad
V_c=b\,V_h+c\,V_h^2+d\,V_h^3
\qquad (9)
```

For the linear equation, least squares gives

```math
B=\frac{\sum V_c\,V_h}{\sum V_h^2}
\qquad (10)
```

<img src="man/figures/fitted-equations.png" width="620" alt="True velocity against the velocity the probe reports, for nine runs of the model. Both fitted equations pass close to the nine points, well above the line where no correction would be needed.">

*For this probe and wound, B = 2.10, or b = 2.02, c = −0.0027 and d = 0.00052.*

The points curve slightly. The linear equation is therefore a few percent high for
slow sap and a few percent low for fast sap, while the cubic follows the points
closely. One table of coefficients repeats this for each wound width, which takes
252 runs of the model for the default 28 widths.

## 6. Calibration and tests

Wood conducts heat better along the grain than across it, but the difference is
rarely measured. The ratio in the model, 1.61, was chosen to give the best match to
the tables published by Burgess et al. (2001). The highest velocity fitted, 40 cm/h,
also matched those tables well.

- All 22 published linear coefficients are reproduced to within 2%.
- Calibrated to the 5 mm table alone, the model predicts the 6 mm table with a
  typical (root mean square) error of 0.8%.
- In undamaged wood without needles, it returns the true velocity to within 0.02%.

## 7. Wood with another thermal diffusivity

In wood of low diffusivity, heat crosses the wound more slowly, so the wound has
more effect. Equation 3 shows by how much. It stays the same if the diffusivity
changes from 0.0025 to *k* while every length and every velocity is divided by

```math
\lambda=\sqrt{\frac{0.0025}{k}}
\qquad (11)
```

so a probe in wood of diffusivity *k* behaves like a probe λ times larger, in a
wound λ times wider, in the default wood. The coefficients rise almost exponentially
with the width of the wound and depend little on the probe, which leads to a simple
adjustment of the coefficient for the default wood, *B*<sub>0</sub>:

```math
B\approx B_0^{\,\lambda}
\qquad (12)
```

For example, wood with *k* = 0.0020 cm²/s has λ = 1.118, and *B* rises from 2.10 to
2.29. Between 0.0020 and 0.0035 cm²/s, adjusted coefficients are within about 2% of
a full run of the model for the linear equation, and 3% for the cubic.

## 8. Limits

- **The wound width has to be right.** An error of 0.1 mm changes the coefficient by
  about 3%. Moving the needles from 5 to 10 mm away from the heater only changes it
  by 4 to 5%. Measure the wound if you can.
- **The model is tested against another model.** The published tables also came from a
  numerical model. Neither has been checked here against measured flow.
- **The wound is simplified.** It is a strip of constant width with no flow, and the
  slice doesn't change with depth into the stem.
- **Coefficients belong to their settings.** They assume a symmetrical probe with
  steel needles, readings from 60 to 100 s, and velocities calculated with the same
  thermal diffusivity.

## Using the package

sapfluxr already has coefficients for needles 5, 6, 7.5 and 8 mm from the heater,
in wood with a thermal diffusivity of 0.0025 cm²/s. Use sapfluxrwound for any
other spacing or diffusivity.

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

For any other probe the model runs, which takes about 30 minutes on one core
with 1.3 mm needles. Set `cores` to use more:

```r
coefs <- wound_coefficients(spacing = 12, needle_diameter = 2.4, cores = 8)
```

Give the thermal diffusivity (cm²/s) that the velocities were calculated with if it
isn't 0.0025. From 0.0014 to 0.0040 the included coefficients are adjusted with
section 7's method, which takes no time:

```r
coefs <- wound_coefficients(spacing = 7, needle_diameter = 1.3, diffusivity = 0.0020)
save_wound_coefficients(coefs, "wound_7mm_k0.002.csv")
```

Coefficients are only right for velocities calculated with the same diffusivity,
so sapfluxr warns when a file's is different. `model_wound_coefficients()` gives
full control of the model's settings.

## Install

The package contains C++ code, so installing it from GitHub needs
[Rtools](https://cran.r-project.org/bin/windows/Rtools/) on Windows or the
Xcode Command Line Tools on macOS (`xcode-select --install`).

```r
# install.packages("remotes")
remotes::install_github("neez777/sapfluxrwound")
```

The animations are drawn from the package's own solver by
[`data-raw/readme_runs.R`](https://github.com/neez777/sapfluxrwound/blob/main/data-raw/readme_runs.R) and
[`data-raw/readme_figures.R`](https://github.com/neez777/sapfluxrwound/blob/main/data-raw/readme_figures.R).

## References

Barrett D.J., Hatton T.J., Ash J.E. & Ball M.C. (1995) Evaluation of the heat
pulse velocity technique for measurement of sap flow in rainforest and eucalypt
forest species of south-eastern Australia. *Plant, Cell & Environment* 18,
463-469. [doi:10.1111/j.1365-3040.1995.tb00381.x](https://doi.org/10.1111/j.1365-3040.1995.tb00381.x)

Burgess S.S.O., Adams M.A., Turner N.C., Beverly C.R., Ong C.K., Khan A.A.H.
& Bleby T.M. (2001) An improved heat pulse method to measure low and reverse
rates of sap flow in woody plants. *Tree Physiology* 21, 589-598.
[doi:10.1093/treephys/21.9.589](https://doi.org/10.1093/treephys/21.9.589)

Green S., Clothier B. & Jardine B. (2003) Theory and practical application of
heat pulse to measure sap flow. *Agronomy Journal* 95, 1371-1379.
[doi:10.2134/agronj2003.1371](https://doi.org/10.2134/agronj2003.1371)

Marshall D.C. (1958) Measurement of sap flow in conifers by heat transport.
*Plant Physiology* 33, 385-396.
[doi:10.1104/pp.33.6.385](https://doi.org/10.1104/pp.33.6.385)

Peaceman D.W. & Rachford H.H. Jr. (1955) The numerical solution of parabolic and
elliptic differential equations. *Journal of the Society for Industrial and
Applied Mathematics* 3, 28-41.
[doi:10.1137/0103003](https://doi.org/10.1137/0103003)

Swanson R.H. & Whitfield D.W.A. (1981) A numerical analysis of heat pulse
velocity theory and practice. *Journal of Experimental Botany* 32, 221-239.
[doi:10.1093/jxb/32.1.221](https://doi.org/10.1093/jxb/32.1.221)
