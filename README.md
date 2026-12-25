# sapfluxrwound

**Wound correction coefficients for heat pulse velocity sap flow sensors**

sapfluxrwound is an R package that calculates wound correction coefficients for
sap flow sensors that use the Heat Ratio Method (HRM). The coefficients are applied
in its companion package, [sapfluxr](https://github.com/neez777/sapfluxr), which
processes raw sensor data into whole-tree water use.

The sections below explain how the coefficients are calculated. Each step is described
in plain language first, followed by the equation. Readers who only need coefficients
can go straight to [Using the package](#using-the-package).

## Summary

Installing a heat pulse velocity (HPV) sensor damages the sapwood around its
probes, and the damaged tissue no longer conducts sap. The sensor therefore
underestimates HPV, by about 40 to 60 per cent for wounds 1.7 to 3.0 mm in diameter
(Burgess et al., 2001). A wound correction coefficient recovers the velocity that would
have been recorded in undamaged wood. However, no exact formula is known for the
coefficients, so they have to come from a numerical model. The tables published by
Burgess et al. (2001) cover probe spacings of 5 and 6 mm only.

sapfluxrwound provides an open model that calculates coefficients for other HRM
sensors. The model imposes a known velocity on a slice of wounded sapwood, follows a
heat pulse through it, and calculates the velocity that the sensor would record.
Comparing the two velocities gives the coefficient. The model reproduces the linear
coefficients of Burgess et al. (2001) to within 2 per cent.

## 1. Why a wound correction is needed

An HPV sensor measures sap flow by releasing a short pulse of heat into the sapwood
and tracking the heat as it passes nearby temperature probes. A typical HRM sensor
has three probes in a line along the stem. The heater probe is in the middle, with a
temperature probe the same distance upstream and downstream of it. That distance is
the probe spacing.

Heat moves outward from the heater by two mechanisms at the same time. The first is
conduction, in which heat spreads through the wood itself. The second is advection, in
which the moving sap carries heat with it (Forster, 2020). Conduction warms both
temperature probes equally, whereas advection warms the downstream probe more than the
upstream probe. The ratio of the two temperature increases therefore reveals the speed
and direction of sap flow (Burgess et al., 2001).

However, drilling the holes and inserting the probes cuts and crushes the xylem
vessels around them (Barrett et al., 1995). The result is a wound, a zone of tissue
that still conducts heat but no longer conducts sap. Heat can only cross the wound by
conduction, which warms both temperature probes more equally and makes the sap appear
to move more slowly than it does.

Figure 1 shows the effect in the model. The same velocity of 20 cm h⁻¹ is imposed on
both sides of the figure. Without a wound, HRM returns 18.6 cm h⁻¹. With a wound 2.4 mm
in diameter, HRM returns only 9.8 cm h⁻¹, which is less than half of the imposed
velocity.

![Animation of modelled temperatures around three probes for 100 seconds after a heat pulse, without a wound and with a 2.4 mm wound. Graphs below show the temperature increase at the upstream and downstream probes. The two probes warm by more similar amounts with a wound.](man/figures/heat-pulse.gif)

**Figure 1.** Modelled temperatures for 100 s after the start of a 2 s heat pulse,
without a wound (left) and with a wound (right). Sap moves from left to right. The white
dots move at the imposed velocity, and stay still inside the wound (between the dashed
lines). The graphs show the temperature increase at each temperature probe, and the grey
shading marks the period used by HRM. Temperature increases are relative to the highest
at the downstream probe without a wound. Probe spacing is 7.5 mm and probe diameter is
1.3 mm.

The underestimation is corrected by multiplying the recorded velocity by a coefficient
(Burgess et al., 2001):

```math
V_c = B \times V_h \qquad \text{(Equation 1)}
```

where *V*<sub>h</sub> is the heat pulse velocity recorded by the sensor (cm h⁻¹),
*V*<sub>c</sub> is the wound-corrected velocity (cm h⁻¹) and *B* is the correction
coefficient. In practical terms, *B* is the factor by which a recorded velocity must be
increased to recover the velocity in undamaged wood. For example, the sensor and wound
in Figure 1 need *B* = 2.10. The value of *B* depends mainly on the diameter of the
wound, and to a lesser extent on the sensor and the wood. The following sections explain
how sapfluxrwound calculates it.

## 2. The Heat Ratio Method in undamaged wood

The simplest place to start is undamaged wood, where theory provides an exact answer.
After a heat pulse, the temperature at any point depends on how far the heat has spread
by conduction and how far the sap has carried it by advection. Marshall (1958) described
both for an ideal heater (one that is infinitely thin and long):

```math
\Delta T = \frac{q}{4\pi t\sqrt{K_xK_y}}\,
\exp\left[-\frac{(x-Vt)^2}{4k_xt}-\frac{y^2}{4k_yt}\right]
\qquad \text{(Equation 2)}
```

where Δ*T* is the temperature increase, *x* is the distance from the heater along the
stem, *y* is the distance around the stem, *t* is the time since the heat pulse, *V* is
the heat pulse velocity and *q* is the heat released per unit length of heater. The
thermal conductivity (*K*) describes how readily the wood conducts heat, and the thermal
diffusivity (*k*) describes how quickly the heat spreads. Both have a value along the
stem (subscript *x*) and around it (subscript *y*), as wood conducts heat better along
the grain than across it (Swanson & Whitfield, 1981).

Equation 2 becomes much simpler when it is applied to two temperature probes at the same
spacing. Dividing the downstream temperature increase by the upstream one cancels almost
every term, which leaves the HRM equation (Burgess et al., 2001):

```math
V_h = \frac{k}{x}\,\ln\left(\frac{\Delta T_d}{\Delta T_u}\right) \times 3600
\qquad \text{(Equation 3)}
```

where Δ*T*<sub>d</sub> and Δ*T*<sub>u</sub> are the temperature increases at the
downstream and upstream probes, *k* is the thermal diffusivity along the stem (cm² s⁻¹),
*x* is the probe spacing (cm) and 3600 converts seconds to hours. The amount of heat and
the time since the pulse have both cancelled out, so neither needs to be known. However,
Equation 3 assumes that sap moves past the probes at the same velocity everywhere. A
wound breaks that assumption.

## 3. Representing the wound

A wound cannot be added to Equation 2, so the model returns to the heat equation from
which Equation 2 is derived. In words, the temperature at any point in the sapwood
changes for three reasons. Heat arrives or leaves by conduction, sap carries heat past by
advection, and the heater adds heat during the pulse. The heat equation adds the three
together:

```math
C\,\frac{\partial T}{\partial t} =
\underbrace{\frac{\partial}{\partial x}\left(K_x\frac{\partial T}{\partial x}\right)
+ \frac{\partial}{\partial y}\left(K_y\frac{\partial T}{\partial y}\right)}_{\text{conduction}}
- \underbrace{C_s\,u\,\frac{\partial T}{\partial x}}_{\text{advection}}
+ \underbrace{Q}_{\text{heater}}
\qquad \text{(Equation 4)}
```

where *T* is temperature, *C* is the volumetric heat capacity (the heat needed to warm a
volume of material by one degree), *C*<sub>s</sub> is its value for sapwood, *u* is the
velocity at that point and *Q* is the heat released by the heater.

The advantage of Equation 4 is that the velocity and the material can differ from place
to place. Following Swanson and Whitfield (1981), the model represents the wound as a
band of tissue along the line of probes, as wide as the diameter of the wound. The band
conducts heat in the same way as sapwood, but the velocity inside it is zero. The
velocity is also zero inside the probes, which are represented as circles of stainless
steel:

```math
u =
\begin{cases}
0 & \text{inside the wound or a probe}\\
V_c & \text{everywhere else}
\end{cases}
\qquad \text{(Equation 5)}
```

where *V*<sub>c</sub> is the velocity imposed on the model. The other inputs are listed
in Table 1.

**Table 1.** Default inputs to the model.

| Input | Value | Source |
|---|---|---|
| Thermal diffusivity of sapwood along the stem, *k* | 0.0025 cm² s⁻¹ | Marshall (1958) |
| Thermal conductivity of sapwood along the stem, *K*<sub>x</sub> | 0.0076 W cm⁻¹ K⁻¹ | Swanson & Whitfield (1981) |
| Ratio of conductivity along the stem to around it, *K*<sub>x</sub>/*K*<sub>y</sub> | 1.61 | Calibrated (Section 7) |
| Thermal conductivity of stainless steel | 0.16 W cm⁻¹ K⁻¹ | Typical value |
| Volumetric heat capacity of stainless steel | 4.0 J cm⁻³ K⁻¹ | Typical value |
| Duration of the heat pulse | 2 s | Default setting |
| Period used by HRM, from the start of the pulse | 60–100 s | Burgess et al. (2001) |

## 4. Following the heat through a 0.1 mm grid

No exact solution is known for Equation 4 once it includes a wound and probes, so the
model solves it numerically. The sapwood is divided into a grid of squares 0.1 mm wide,
and each square has its own temperature. Time is divided into steps of 0.1 s. In every
step, the model calculates how much heat each square exchanges with its four neighbours
(Figure 2). Conduction moves heat from warmer squares to cooler ones in all directions.
Advection moves heat downstream only, and only outside the wound and probes.

![Animation of the 0.1 mm squares around the heater probe for 10 seconds after the start of a heat pulse. Heat spreads from the probe through the wound and into the sapwood. A diagram shows conduction between each square and its four neighbours, and advection downstream.](man/figures/heat-grid.gif)

**Figure 2.** Modelled temperatures around the heater probe for 10 s after the start of a
2 s heat pulse. Every 0.1 s time step is shown for the first 3 s, and fewer after that.
The dashed line is the edge of a wound 2.4 mm in diameter. The diagram on the right shows
how one square exchanges heat with its neighbours.

The calculation for a single square is short. Naming its neighbours after compass points,
with east (E) downstream, west (W) upstream, and north (N) and south (S) to either side,
the rate at which its temperature (*T*) changes is:

```math
\begin{aligned}
C\,\frac{\mathrm{d}T}{\mathrm{d}t} ={}&
\underbrace{\frac{K_E(T_E-T)+K_W(T_W-T)+K_N(T_N-T)+K_S(T_S-T)}{\Delta^2}}_{\text{conduction}}\\
&-\underbrace{C_s\,u\,\frac{T_E-T_W}{2\Delta}}_{\text{advection}}
+\underbrace{Q}_{\text{heater}}
\end{aligned}
\qquad \text{(Equation 6)}
```

where *T*<sub>E</sub> is the temperature of the east neighbour, *K*<sub>E</sub> is the
thermal conductivity between the two squares (lower to the north and south, as wood
conducts less heat around the stem), and Δ is the width of a square. For example, *K*<sub>E</sub>(*T*<sub>E</sub> − *T*) is positive when the east neighbour is
warmer, so heat flows in from that side. Equation 6 is Equation 4 written for one small
square instead of for a point.

A single calculation is simple, but many are needed. For example, each side of Figure 1
required about 256,000 squares and 1,000 time steps. Green et al. (2003) used the same
grid and time step to model wounds for two other HPV methods. Halving both changes *B* by
less than 0.1 per cent, so a finer grid is not needed. The [appendix](#appendix-numerical-details)
gives further numerical details.

## 5. Calculating the velocity the sensor would record

The grid provides the temperature increase at both temperature probes, in the same way
that a sensor would record them in a tree. HRM is then applied to the modelled
temperatures. The ratio of the two temperature increases is averaged over 41 readings,
taken every second from 60 to 100 s after the start of the pulse:

```math
V_h = \frac{k}{x}\,\ln\left(\frac{1}{41}\sum_{t=60}^{100}\frac{\Delta T_d}{\Delta T_u}\right) \times 3600
\qquad \text{(Equation 7)}
```

where *t* is the time of each reading (s). Table 2 compares the velocity returned by HRM
with an imposed velocity of 20 cm h⁻¹.

**Table 2.** Heat pulse velocity returned by HRM for an imposed velocity of 20 cm h⁻¹,
with a probe spacing of 7.5 mm and a probe diameter of 1.3 mm.

| Included in the model | *V*<sub>h</sub> (cm h⁻¹) |
|---|---|
| Sapwood only | 20.0 |
| Sapwood and probes | 18.6 |
| Sapwood, probes and a 2.4 mm wound | 9.8 |

With sapwood only, HRM returns the imposed velocity, so the model agrees with the theory
in Section 2. Adding the steel probes lowers the velocity by 7 per cent. Adding the wound
lowers it to less than half, which shows that the wound causes most of the
underestimation.

## 6. Calculating the correction coefficient

One run of the model provides one pair of velocities, but a coefficient has to work
across a range of velocities. The model is therefore run at nine imposed velocities from
2 to 40 cm h⁻¹, and Equation 1 is fitted to the nine pairs (Figure 3). The value of *B*
with the smallest squared error is:

```math
B = \frac{\sum V_c V_h}{\sum V_h^2}
\qquad \text{(Equation 8)}
```

where *V*<sub>c</sub> is the imposed velocity and *V*<sub>h</sub> is the velocity
returned by HRM. Burgess et al. (2001) also published coefficients for a polynomial
equation, which is fitted in the same way:

```math
V_c = b\,V_h + c\,V_h^2 + d\,V_h^3
\qquad \text{(Equation 9)}
```

where *b*, *c* and *d* are the correction coefficients. Both equations pass through zero,
so a velocity of zero is still zero after correction.

<img src="man/figures/fitted-equations.png" width="620" alt="Imposed velocity against the heat pulse velocity from HRM for nine model runs. The linear and polynomial equations both pass close to the nine points, well above the 1:1 line.">

**Figure 3.** Imposed velocity against the heat pulse velocity returned by HRM for nine
model runs (points), with the fitted linear equation (*B* = 2.10) and polynomial equation
(*b* = 2.02, *c* = −0.0027, *d* = 0.00052). The dashed line is where the two velocities
are equal.

The nine points follow a slight curve, so the two equations perform differently. The
linear equation is up to 5 per cent too high at low velocities and 2 per cent too low at
40 cm h⁻¹. The polynomial equation stays within 0.3 per cent of every imposed velocity.
Repeating the nine runs for a range of wound diameters produces a lookup table, in which
each row holds the coefficients for one wound diameter.

## 7. Testing the model against published coefficients

Two settings in the model were not known in advance and were chosen by calibration. The
first is how much better sapwood conducts heat along the stem than around it, which
controls how quickly heat crosses the wound. A ratio of 1.61 gave the best match to the
tables of Burgess et al. (2001). The second is the highest velocity used in the fit.
Values of 40 and 45 cm h⁻¹ matched the tables about equally well, and 40 cm h⁻¹ was used.

After calibration, the model reproduced all 22 linear coefficients in the published tables
to within 2 per cent. A stricter test is to predict a table that was not used in the
calibration. When the model was calibrated to the 5 mm table alone, it predicted the
coefficients in the 6 mm table with a typical (root mean square) error of 0.8 per cent.
However, the published coefficients were also generated by a numerical model. The
agreement shows that the two models are consistent, but neither has been tested here
against sap flow measured in a tree.

## 8. Adjusting for thermal diffusivity

The coefficients described so far apply to sapwood with a thermal diffusivity of 0.0025
cm² s⁻¹, the default in sapfluxr. Heat takes longer to cross a wound in wood with a lower
diffusivity, so the wound has a larger effect and *B* increases. Running the model again
for every tree would be slow, but Equation 4 provides a shortcut. A sensor and wound in
wood with a different diffusivity behave like a slightly larger or smaller sensor and
wound in the default wood. Their size changes by a factor of:

```math
\lambda = \sqrt{\frac{0.0025}{k}}
\qquad \text{(Equation 10)}
```

where *k* is the thermal diffusivity of the wood (cm² s⁻¹). In the model, the logarithm
of *B* increases almost in proportion to the diameter of the wound and depends little on
the probe spacing. A wound that is in effect λ times larger therefore needs a
coefficient of approximately:

```math
B \approx B_0^{\,\lambda}
\qquad \text{(Equation 11)}
```

where *B*<sub>0</sub> is the coefficient at 0.0025 cm² s⁻¹. For example, a diffusivity of
0.0020 cm² s⁻¹ gives λ = 1.12, which increases *B* from 2.10 to 2.29 for the sensor and
wound in Figure 1. Between 0.0020 and 0.0035 cm² s⁻¹, the adjusted coefficients are
within about 2 per cent of a full run of the model for the linear equation and 3 per cent
for the polynomial equation.

## 9. Limitations

The accuracy of a coefficient depends most on the wound diameter. An error of only 0.1 mm
changes *B* by about 3 per cent, whereas increasing the probe spacing from 5 to 10 mm
changes it by only 4 to 5 per cent. The wound diameter should therefore be measured where
possible, for example when the sensor is removed.

The model also simplifies the wound. A real wound may vary in shape and with
depth into the stem, whereas the model uses a band with straight edges in uniform sapwood.
In addition, the coefficients only apply to stainless steel probes at equal spacings, to
HRM averaged from 60 to 100 s, and to velocities calculated with the same thermal
diffusivity as the coefficients.

## Using the package

sapfluxr already includes coefficients for probe spacings of 5, 6, 7.5 and 8 mm at a
thermal diffusivity of 0.0025 cm² s⁻¹. sapfluxrwound is only needed for other probe
spacings, probe diameters or diffusivities. For example, the following code saves the
coefficients for a probe spacing of 7 mm and a probe diameter of 1.3 mm:

```r
library(sapfluxrwound)

# Probe spacing and probe (needle) diameter in mm
coefs <- wound_coefficients(spacing = 7, needle_diameter = 1.3)
save_wound_coefficients(coefs, "wound_7mm.csv")
```

The saved file is then used for the wound correction in sapfluxr:

```r
x <- correct_wound(x, coefficients = "wound_7mm.csv")
```

Coefficients for the sensors in Table 3 are included in the package, so they are returned
immediately.

**Table 3.** Sensors with coefficients included in the package, for a 2 s heat pulse.

| Probe spacing | Probe diameter | Source |
|---|---|---|
| 5 and 6 mm | 1.3 mm | Tables of Burgess et al. (2001) |
| 6.5–10 mm | 1.0–2.0 mm | Model |

For any other sensor the model has to be run, which takes about 30 minutes on one
processor core for 1.3 mm probes. The `cores` argument shares the work between several
cores:

```r
coefs <- wound_coefficients(spacing = 12, needle_diameter = 2.4, cores = 8)
```

If the velocities were calculated with a thermal diffusivity other than 0.0025 cm² s⁻¹,
the same value should be given to `wound_coefficients()`. Between 0.0014 and 0.0040
cm² s⁻¹, the included coefficients are adjusted as described in Section 8:

```r
coefs <- wound_coefficients(spacing = 7, needle_diameter = 1.3, diffusivity = 0.0020)
save_wound_coefficients(coefs, "wound_7mm_k0.002.csv")
```

A warning is given in sapfluxr if the diffusivity of the coefficients does not match that
of the velocities. Users who need to change other settings in the model can do so with
`model_wound_coefficients()`.

## Installation

sapfluxrwound contains C++ code, so installing it from GitHub requires
[Rtools](https://cran.r-project.org/bin/windows/Rtools/) on Windows or the Xcode Command
Line Tools on macOS (`xcode-select --install`).

```r
# install.packages("remotes")
remotes::install_github("neez777/sapfluxrwound")
```

## Appendix: numerical details

The appendix describes how Equation 6 is solved, for readers who want to check or adapt
the code. The solver is in
[`src/wound_model.cpp`](https://github.com/neez777/sapfluxrwound/blob/main/src/wound_model.cpp).

**Conductivity between two squares.** Where two neighbouring squares are different
materials, such as wood and steel, the conductivity between them is the harmonic mean of
the two. The harmonic mean gives the correct rate of heat flow through two materials in a
row:

```math
K_E = \frac{2\,K_1 K_2}{K_1 + K_2}
\qquad \text{(Equation A1)}
```

where *K*<sub>1</sub> and *K*<sub>2</sub> are the conductivities of the two squares.

**Edge of the wound.** The edge of a wound can pass through the middle of a square. The
velocity in that square is reduced in proportion to the part of it inside the wound, so
wound diameters do not have to match the grid.

**Time steps.** Calculating each new temperature from the previous temperatures alone can
become unstable, which means that small errors grow at every step. The model avoids the
problem by splitting each time step into two halves (Peaceman & Rachford, 1955). The first
half solves for conduction and advection along the stem, and the second half solves for
conduction around the stem:

```math
\begin{aligned}
\left(1-\frac{\Delta t}{2}L_x\right)T^{*} &= \left(1+\frac{\Delta t}{2}L_y\right)T^{n}+\frac{\Delta t}{2}\,\frac{Q}{C}\\
\left(1-\frac{\Delta t}{2}L_y\right)T^{n+1} &= \left(1+\frac{\Delta t}{2}L_x\right)T^{*}+\frac{\Delta t}{2}\,\frac{Q}{C}
\end{aligned}
\qquad \text{(Equation A2)}
```

where *T*<sup>n</sup> is the temperature at the start of the step, *T*<sup>\*</sup> is the
temperature halfway through and *T*<sup>n+1</sup> is the temperature at the end.
*L*<sub>x</sub> and *L*<sub>y</sub> are the parts of Equation 6 along and around the stem,
divided by *C*, and Δ*t* is the time step.

**Size of the grid.** The two sides of the line of probes are mirror images, so only one
side is calculated. The outer edges of the grid are placed far enough away that the heat
reaching them is negligible.

**Figures.** The animations are drawn from the package's own solver by
[`data-raw/readme_runs.R`](https://github.com/neez777/sapfluxrwound/blob/main/data-raw/readme_runs.R) and
[`data-raw/readme_figures.R`](https://github.com/neez777/sapfluxrwound/blob/main/data-raw/readme_figures.R).

## References

Barrett, D. J., Hatton, T. J., Ash, J. E., & Ball, M. C. (1995). Evaluation of the heat
pulse velocity technique for measurement of sap flow in rainforest and eucalypt forest
species of south-eastern Australia. *Plant, Cell & Environment*, 18, 463–469.
https://doi.org/10.1111/j.1365-3040.1995.tb00381.x

Burgess, S. S. O., Adams, M. A., Turner, N. C., Beverly, C. R., Ong, C. K., Khan,
A. A. H., & Bleby, T. M. (2001). An improved heat pulse method to measure low and reverse
rates of sap flow in woody plants. *Tree Physiology*, 21, 589–598.
https://doi.org/10.1093/treephys/21.9.589

Forster, M. A. (2020). The importance of conduction versus convection in heat pulse sap
flow methods. *Tree Physiology*, 40, 683–694. https://doi.org/10.1093/treephys/tpaa009

Green, S., Clothier, B., & Jardine, B. (2003). Theory and practical application of heat
pulse to measure sap flow. *Agronomy Journal*, 95, 1371–1379.
https://doi.org/10.2134/agronj2003.1371

Marshall, D. C. (1958). Measurement of sap flow in conifers by heat transport. *Plant
Physiology*, 33, 385–396. https://doi.org/10.1104/pp.33.6.385

Peaceman, D. W., & Rachford, H. H., Jr. (1955). The numerical solution of parabolic and
elliptic differential equations. *Journal of the Society for Industrial and Applied
Mathematics*, 3, 28–41. https://doi.org/10.1137/0103003

Swanson, R. H., & Whitfield, D. W. A. (1981). A numerical analysis of heat pulse velocity
theory and practice. *Journal of Experimental Botany*, 32, 221–239.
https://doi.org/10.1093/jxb/32.1.221
