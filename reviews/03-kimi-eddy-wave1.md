> **Provenance:** Electromagnetic skin-depth, spatial-harmonic eddy drag, finite-sheet $\tanh(q)/q$ diffusion, and catalogue 400 V GaN / KEMET film-capacitor ledger by **Kimi** (Wave 1). Note: as analysed in Wave 2 (`docs/05-first-principles-design-space.md`), this brief anchored on Lofstrom's 1985 iron rotor, $0.10\,\text{m}$ coil pitch, and a commercial $0.084\,\text{J/g}$ packaged capacitor at $10\%$ droop rather than intrinsic dielectric / superconducting limits.

# Electromagnetic eddy-current coupling, rotor-joint transients, and track power-electronics ledger

## Executive result

- At 14,000 m/s, adjacent 0.10 m D coils and 2 m track coils produce fundamental electrical frequencies of **140 kHz** and **7 kHz**. The corresponding solid-iron skin depths are **30.08/15.04 µm** at the D magnets and **134.51/67.26 µm** at the track, for `mu_r=1000/4000` and `sigma=2e6 S/m`.
- A drag power is not determined by coil pitch and force alone. It also requires current mismatch, gap field, effective pole width, and a lamination/current boundary condition. I use `r=delta_I/I0`, adjacent currents `I0 +/- delta_I`, and state every additional assumption below.
- In the gap-filtered, solid-iron surface-impedance model, **1% current mismatch** gives **17.18 GW and 682 K/pass** over the 14-km-radius D path (`mu_r=1000`), and **183 MW and 7.25 K/pass** over 4,000 km of track. All drag power, force, and heating values scale as `r^2`. At 0.1% mismatch those two cases become **171.8 MW, 6.82 K/pass** and **1.827 MW, 0.0725 K/pass**. These large values show why current matching and lamination geometry are critical.
- A 0.25 mm lamination is **8.3–16.6 skin depths thick at 140 kHz**, so the familiar thin-lamination formula is not valid there. Laminations parallel to flux and perfectly insulated can strongly reduce loss in an ideal fixed-flux fundamental calculation, but a fixed-current stack calculation gives much larger loss because many sheet surfaces are exposed. “Laminated iron” therefore does not have a unique drag coefficient without a 2-D/3-D stack and winding design.
- The literal **25 J/m local capacitor-storage case does not fit 300 g/m**. Using real 40 µF, 450 V, 38.19 g film capacitors at 400 V requires 16 per 2 m section: **305.52 g/m for capacitors alone**, and **350.14 g/m** for the complete ledger.
- Lofstrom's actual controller-sizing assumption is 80% propagation/recovery and **5 J/m handled in 2 ms**, not necessarily 25 J/m dissipated or locally stored. With four capacitors per section and nearly complete capacitor discharge, the example recovered-energy design totals **120.28 g/m and $43.89/m**. With a more realistic 10% DC-bus droop, it needs 17 capacitors per section and totals **368.51 g/m**. Thus 300 g/m closes only in the optimistic recovered/full-discharge component-level case.
- Vacuum radiation is not the main mass problem at the calculated standby load. At 350 K against 300 K, an emissivity-0.9 surface radiates **352.45 W/m² net**; a 1 W/m radiator allowance needs only **28.37 cm²/m**, or **1.915 g/m** of 0.25 mm aluminum. Multi-kW magnetic throughput must not be confused with multi-kW semiconductor heat.
- The off-the-shelf optical sensor in the ledger is only a mass/power placeholder. A VL53L1X provides roughly 50 Hz ranging and millimetre-scale resolution, not the track's 1 kHz update rate and micron-scale gap-control needs. A custom interferometric or triangulation sensor remains an unclosed design item.

## 1. Sources, conventions, and missing design inputs

Lofstrom's 2009 paper gives the round 5 cm rotor, approximately 2.4 mm wall and 3 kg/m mass in §8; sliding 2 m segments and laminated or woven construction in §11; and the 25 J/m, 2 ms, 80% recovery and 5 J/m controller calculation in §10. The 300 g/m “Electronics, etc.” line is in §14 (the PDF's acceleration-track mass table). The 1985 paper has the same controller and mass-budget assumptions in §§12–13. Local source texts:

- `paperbin/2009-lofstrom-the-launch-loop-space-elevator-conf.txt`, especially lines 608–610, 1067–1095, 1159–1175, and 1504–1536.
- `paperbin/1985-lofstrom-the-launch-loop-aiaa-85-1368.txt`, especially lines 765–783 and 1023–1047.

The calculations use:

| Quantity | Value |
|---|---:|
| Rotor speed `v` | 14,000 m/s |
| Rotor mass/length `m_r` | 3 kg/m |
| Rotor iron heat capacity `c_p` | 600 J/(kg K), Lofstrom's value |
| Iron density | 7,874 kg/m³ |
| Iron cross-section `A_Fe=m_r/rho` | 3.81000762e-4 m² |
| Electrical conductivity `sigma` | 2e6 S/m |
| Small-signal relative permeability | 1,000 and 4,000 |
| Lamination thickness `d` | 0.25 mm |
| D path length | 150 km |
| Track length, forward plus return | 4,000 km |

The force density does not uniquely determine field and pole area. For normal attractive Maxwell stress,

\[
f_0=\frac{B_0^2}{2\mu_0}w,
\qquad
B_0=\sqrt{\frac{2\mu_0 f_0}{w}}.
\]

I choose effective total pole widths `w=0.10 m` for the D magnets and `w=0.05 m` for the track. These are plausible multiples of the 5 cm rotor diameter, not dimensions supplied by Lofstrom. The resulting fields are:

| Zone | `f0` | Assumed `w` | Derived `B0` |
|---|---:|---:|---:|
| D, `R_D=14 km` | 42 kN/m | 0.10 m | 1.027412 T |
| D, `R_D=6 km` | 98 kN/m | 0.10 m | 1.569398 T |
| Track | 68.6 N/m | 0.05 m | 0.058721 T |

The final solid-iron loss can be rewritten in terms of `f0`, so `B0` and `w` cancel from that particular result. They remain explicit in the laminated-sheet calculations.

**Linear-model limitations.** Permeability and conductivity are held constant; hysteresis, saturation, temperature dependence, mechanical contact resistance, and 2-D fringing are omitted. The 6 km D field is already near iron saturation, and large calculated temperature rises would invalidate constant-material extrapolation. The large-mismatch numbers are scaling diagnostics, not survivable operating predictions.

## 2. Magnetic diffusion and skin depth

In a linear conducting magnetic material, neglecting displacement current,

\[
\nabla\times\mathbf H=\mathbf J=\sigma\mathbf E,
\qquad
\nabla\times\mathbf E=-\frac{\partial\mathbf B}{\partial t},
\qquad \mathbf B=\mu\mathbf H.
\]

Taking the curl of Ampère's law and using `div B=0` gives the magnetic-diffusion equation

\[
\frac{\partial\mathbf H}{\partial t}
=\frac{1}{\mu\sigma}\nabla^2\mathbf H.
\]

For `H(y,t)=H_s exp(i omega t-gamma y)` in a half-space,

\[
\gamma=\sqrt{i\omega\mu\sigma}=\frac{1+i}{\delta_{skin}},
\qquad
\boxed{\delta_{skin}=\sqrt{\frac{1}{\pi f\mu_0\mu_r\sigma}}}.
\]

The field magnitude falls as `exp(-y/delta_skin)` and its temporal phase lags by `y/delta_skin` radians. At a depth much greater than one skin depth, the local phase lag relative to the surface field tends to 45°.

| Spatial feature | Fundamental `f=v/p` | `delta_skin`, `mu_r=1000` | `delta_skin`, `mu_r=4000` |
|---|---:|---:|---:|
| D coil pitch, 0.10 m | 140 kHz | 30.077 µm | 15.039 µm |
| Track coil or 2 m joint pitch | 7 kHz | 134.510 µm | 67.255 µm |
| 10 m bolted-segment pitch | 1.4 kHz | 300.775 µm | 150.387 µm |

The 2.4 mm solid wall is 18–160 skin depths thick in these cases, justifying a deep-skin surface model. A 0.25 mm sheet, however, is 8.31/16.62 D-frequency skin depths and 1.86/3.71 track-frequency skin depths for `mu_r=1000/4000`. It is not a thin electromagnetic sheet at 140 kHz.

The D controller's 340 kHz sample rate gives only **2.43 samples per 140 kHz fundamental**. This does not remove physical spatial harmonics as the rotor crosses fixed coils; it only limits what the digital controller can synthesize or observe without aliasing.

## 3. Current steps, eddy drag, and rotor heating

### 3.1 Spatial harmonic spectrum

Let adjacent coils carry `I0+delta_I` and `I0-delta_I`, and define `r=delta_I/I0`. In the linear regime `B0=K I0`, so the perturbation is a spatial square wave of peak amplitude `r B0`, with spatial period `2p`. Its fundamental temporal frequency is `v/p`. For odd `n`, the field reaching the rotor is approximated by

\[
B_n=\frac{4B_0r}{\pi n}\exp(-n\pi g_0/p),
\qquad n=1,3,5,\ldots
\]

Here `k_n=n\pi/p`; the exponential is the quasistatic free-space decay of a spatial harmonic across gap `g0`. This gap filter is important: omitting it overcounts the loss from the ideal square wave's arbitrarily high harmonics.

For a deep conducting half-space, the surface impedance and real surface resistance are

\[
Z_s=(1+i)R_s,
\qquad
R_s=\sqrt{\frac{\pi f\mu}{\sigma}}=\frac{1}{\sigma\delta_{skin}}.
\]

With peak phasors, the average loss on one exposed face is

\[
\frac{P}{A}=\frac12 R_s|H|^2,
\qquad H_n=\frac{B_n}{\mu_0}.
\]

Strictly, the half-space surface-impedance solution applies to tangential surface field. Identifying the thin-gap normal-field amplitude with this driving `H` is a one-dimensional design-scale proxy for the curved, normally magnetized rotor. A 2-D cylindrical solution can change geometry-dependent prefactors; it does not change the skin depths, `r²` scaling, or the need for a specified mismatch.

Since `R_{s,n}=R_{s,1}sqrt(n)`, total solid-iron loss per magnet length is

\[
\boxed{
p_s=\frac{wR_{s,1}}2\left(\frac{B_0}{\mu_0}\right)^2
\left(\frac{4r}{\pi}\right)^2 S_g
}
\]

where

\[
S_g=\sum_{n\ odd}n^{-3/2}e^{-2n\pi g_0/p}
=\begin{cases}
1.271516,&p=0.10\ \mathrm m,\ g_0=1\ \mathrm{mm},\\
1.388082,&p=2.0\ \mathrm m,\ g_0=10\ \mathrm{mm}.
\end{cases}
\]

Using `w B0²=2 mu0 f0` eliminates the assumed width:

\[
\boxed{p_s=\frac{R_{s,1}f_0}{\mu_0}
\left(\frac{4r}{\pi}\right)^2S_g}.
\]

Total drag power, tangential braking force, and adiabatic rotor temperature rise per passage are

\[
P_D=p_sL,\qquad F_D=P_D/v,
\qquad
\boxed{\Delta T=\frac{P_D}{v m_r c_p}}.
\]

The last expression follows because a rotor element spends `L/v` in the magnet zone and each metre has heat capacity `m_r c_p`. The rotor heat-capacity flow is

\[
v m_r c_p=14{,}000\times3\times600
=25.2\ \mathrm{MW/K}.
\]

### 3.2 Verified solid-iron results at 1% mismatch

All entries below use `r=0.01`; multiply power, force, and temperature rise by `(r/0.01)^2`.

| Zone | `mu_r` | Loss per magnet length | Total drag power | Braking force | Rotor heating/pass |
|---|---:|---:|---:|---:|---:|
| D, 14 km | 1000 | 114.528 kW/m | 17,179.1 MW | 1,227.08 kN | 681.71 K |
| D, 14 km | 4000 | 229.055 kW/m | 34,358.3 MW | 2,454.16 kN | 1,363.42 K |
| D, 6 km | 1000 | 267.231 kW/m | 40,084.7 MW | 2,863.19 kN | 1,590.66 K |
| D, 6 km | 4000 | 534.462 kW/m | 80,169.4 MW | 5,726.38 kN | 3,181.32 K |
| Track, 4,000 km | 1000 | 45.663 W/m | 182.652 MW | 13.047 kN | 7.248 K |
| Track, 4,000 km | 4000 | 91.326 W/m | 365.303 MW | 26.093 kN | 14.496 K |

For scale, at **0.1% mismatch**, the `mu_r=1000` 14 km D case is 171.791 MW, 12.271 kN and 6.817 K/pass; the track case is 1.8265 MW, 130.47 N and 0.07248 K/pass. At **0.01% mismatch**, they are 1.7179 MW and 0.06817 K/pass, and 18.265 kW and 0.0007248 K/pass, respectively.

These are incremental-current losses only. They do not include Lofstrom's baseline magnet power, vehicle-launch drag, hysteresis, residual-gas drag, or motor losses.

## 4. Laminated sheets and diffusion phase lag

### 4.1 Exact finite-sheet solution

For a sheet of thickness `d`, symmetrically exposed on both sides, put `y=0` at its centre, `a=d/2`, and `q=gamma a=(1+i)a/delta_skin`. The field solution is

\[
H(y)=H_s\frac{\cosh(\gamma y)}{\cosh q}.
\]

The sheet-average flux response to surface field is

\[
\boxed{\mathcal H_B\equiv\frac{B_{avg}}{\mu H_s}
=\frac{\tanh q}{q}}.
\]

In the deep-skin limit `q` is large, `tanh q/q≈1/q`, so the average field approaches 45° lag. The phase of normal Maxwell stress, proportional to `B²`, is twice the field phase. The computed fundamental values are:

| Zone | `mu_r` | `|B_avg/(mu H_s)|` | Field lag | Stress phase lag |
|---|---:|---:|---:|---:|
| D, 140 kHz | 1000 | 0.170181 | 44.975° | 89.950° |
| D, 140 kHz | 4000 | 0.085072 | 45.000° | 90.000° |
| Track, 7 kHz | 1000 | 0.829749 | 27.965° | 55.929° |
| Track, 7 kHz | 4000 | 0.396285 | 46.516° | 93.033° |

The slightly greater-than-90° stress phase in the last finite-sheet case is a property of the exact `tanh(q)/q` transfer function, not a typo. A solid deep-skin layer has the asymptotic **45° field / 90° stress** lag.

There is an important boundary-condition qualification: normal `B` is continuous at an iron/air boundary. The actual coil-current-to-air-gap-normal-stress phase therefore requires the full winding, gap, and eddy-current boundary solution; it is not universally 90°. The table gives the canonical sheet-average diffusion transfer, not a substitute for that 2-D control model.

### 4.2 Laminated loss depends on what is held fixed

For fixed surface field `H_n`, the exact loss per sheet area, including both faces, is

\[
p_{sheet,n}=|H_n|^2\frac{\Re[\gamma_n\tanh q_n]}{\sigma}.
\]

The total sheet area per rotor length in this ideal stack is `A_Fe/d`, giving

\[
p_{lam,H}=\frac{A_{Fe}}d\sum_{n\ odd}|H_n|^2
\frac{\Re[\gamma_n\tanh q_n]}{\sigma}.
\]

This is a direct fixed-current/surface-field estimate. It exposes all insulated sheets to the applied field and can produce more loss than one solid outer surface.

For an optimistic comparison, hold the **fundamental average sheet flux** fixed instead. Eliminating `H_s` gives the exact fundamental loss density

\[
p_{v,B}=
\frac{|B_1|^2}{\mu^2d\sigma}
\left|\frac{q}{\tanh q}\right|^2
\Re[\gamma\tanh q].
\]

For `|q|<<1`, this reduces to the familiar thin-sheet expression

\[
p_{v,B}\rightarrow\frac{\omega^2\sigma d^2|B_1|^2}{24}
=\frac{\pi^2f^2\sigma d^2|B_1|^2}{6},
\]

but that limit is not valid for the D-frequency sheets here. The fixed-flux result below includes **only the fundamental**, so it is an optimistic lower estimate rather than a full square-wave drag prediction.

| Zone | `mu_r` | Fixed-H, all harmonics: MW (K/pass) | Fixed-average-B, fundamental only: MW (K/pass) |
|---|---:|---:|---:|
| D, 14 km | 1000 | 523,535 (20,775) | 13.350 (0.5298) |
| D, 14 km | 4000 | 1,047,243 (41,557) | 6.680 (0.2651) |
| D, 6 km | 1000 | 1,221,581 (48,475) | 31.151 (1.2361) |
| D, 6 km | 4000 | 2,443,567 (96,967) | 15.586 (0.6185) |
| Track | 1000 | 9,137.66 (362.61) | 0.008165 (0.0003240) |
| Track | 4000 | 23,328.34 (925.73) | 0.006613 (0.0002624) |

The enormous fixed-H entries are linear extrapolations showing that simply slicing a rotor into sheets does not guarantee lower drag under fixed coil current. They are not physically attainable steady-state predictions. The useful design conclusion is the spread between boundary conditions: winding coupling, insulation, flux orientation, and allowed average flux must be designed together.

Laminations suppress loops only when their planes contain the flux and insulation interrupts the relevant current loop. Concentric tube laminations crossed by radial gap flux do not provide the same suppression. Woven wire requires separate longitudinal and circumferential conductivity tensors and loop-length statistics; scalar solid-iron `sigma` is not sufficient.

## 5. Rotor-joint transients

A 2 m sliding-joint pattern crosses a fixed point at **7 kHz**, while a 10 m bolted-segment pattern crosses at **1.4 kHz**. Their solid-iron skin depths are listed in §2. These frequencies coincide with track-coil scales, so joint reluctance/conductivity modulation can alias with 7 kHz coil-current perturbations.

A numerical joint-drag value requires joint overlap, contact area, resistance, axial insulation, and circumferential current-path geometry. Sliding insulated joints can interrupt axial eddy loops while preserving circumferential induction-motor paths; conductive bolt contacts can do the opposite locally. Neither “2 m sliding” nor “10 m hexagonal bolt” alone specifies those quantities. The correct next model is a periodic 2-D resistor/reluctance network, not an arbitrary extra MW allowance.

## 6. Track H-bridge and capacitor sizing

### 6.1 Energy and power are different ledger items

For each 2 m section, with a 2 ms energy-change interval and 400 V bus,

\[
P_{section}=\frac{E_{per\,m}(2\ \mathrm m)}{2\ \mathrm{ms}},
\qquad I_{pk}=P_{section}/400.
\]

| Case | Energy per metre | Energy per 2 m | Peak throughput per section | Current at 400 V |
|---|---:|---:|---:|---:|
| Literal field-energy change | 25 J/m | 50 J | 25 kW | 62.5 A |
| Lofstrom 80% recovery/propagation | 5 J/m | 10 J | 5 kW | 12.5 A |

The 5 J/m is controller energy throughput, not a statement that 5 J/m becomes heat.

The example uses an H-bridge for each 2 m coil section and one controller/sensor group per 10 m. The switch is Infineon's active **IGLD65R110D2**, a 650 V CoolGaN device with 14 A continuous and 30 A pulse rating, 110 mΩ typical/140 mΩ maximum room-temperature `RDS(on)` ([Infineon product table](https://www.infineon.com/product-table/gan-transistors-gan-hemts), [distributor ratings](https://www.digikey.my/en/products/detail/infineon-technologies/IGLD65R110D2AUMA1/25902230)). Two paralleled devices per switch position give 28 A continuous rating for the recovered case; five per position give 70 A for the raw case. Thus one bridge needs eight or twenty FETs respectively. At 400 V, the 650 V devices have 250 V voltage headroom before layout overshoot, which still requires a low-inductance design.

Each bridge uses two **TI UCC21520** dual isolated drivers, rated 4 A source/6 A sink and 5.7 kVrms isolation ([TI datasheet](https://www.ti.com/lit/ds/symlink/ucc21520.pdf)). Parallel FETs need individual gate resistors and checked dynamic current sharing.

With a conservative hot `RDS(on)=0.21 ohm` per device, two devices conduct in each current path:

| Case | Parallel devices per position | Hot path resistance | Conduction power during pulse | Heat per section/passage |
|---|---:|---:|---:|---:|
| Recovered, 12.5 A | 2 | 0.210 Ω | 32.81 W | 0.0656 J |
| Raw, 62.5 A | 5 | 0.084 Ω | 328.13 W | 0.6563 J |

Switching, gate-drive, capacitor-ESR and winding losses must be added, but these figures demonstrate why the 5/25 kW throughput is not the radiator's continuous heat load.

### 6.2 Real film-capacitor energy density and droop

The selected component is **KEMET C4AQGBW5400P3FK**, a 40 µF, 450 VDC metallized-polypropylene DC-link capacitor. The distributor lists **38.19 g gross mass** and a 58-piece price of **$8.30** ([TME mass and specifications](https://www.tme.com/us/en-us/details/c4aqgbw5400p3fk/tht-film-capacitors/kemet/), [Mouser price](https://www.mouser.com/en/ProductDetail/KEMET/C4AQGBW5400P3FK?qs=iLbezkQI%252BsgWT5FJGALhAA%3D%3D)). At a 400 V operating voltage,

\[
E_{cap}=\frac12CV^2=3.200\ \mathrm J.
\]

If the bus may fall only from 400 to 360 V (10% voltage droop), usable energy is much smaller:

\[
E_{usable}=\frac12C(400^2-360^2)=0.608\ \mathrm J.
\]

Thus 10% voltage droop releases only `1-0.9²=19%` of stored energy. Integer counts per 2 m section are:

| Case | Full-discharge capacitors | 10%-droop capacitors |
|---|---:|---:|
| Recovered 10 J/section | 4 | 17 |
| Raw 50 J/section | 16 | 83 |

Even the worst-case ripple allocation is modest: 12.5/4=3.125 A per capacitor in the recovered full-discharge case and 62.5/16=3.906 A in the raw case. Capacitor mass and droop, not capacitance-current rating, are the binding constraints. Film-capacitor standby leakage is negligible in the quiescent ledger; ESR loss occurs during energy transfer.

Class-2 high-voltage ceramic capacitors are not silently substituted for this bank: their large DC-bias capacitance loss would require a separate voltage-bias dataset. Small ceramic parts are included only for decoupling and snubbing.

## 7. Exact component-level mass and cost ledger

Prices are current distributor tiers in USD, not production quotations. The GaN price is **$1.69 at 3,000 pieces** ([Future Electronics](https://www.futureelectronics.com/c/semiconductors/discretes--transistors--gallium-nitride-mosfets-gan-mosfets/products?q=%3Arelevance&text=Infineon)); the UCC21520 price is **$2.63 at 2,000** ([price aggregation of Mouser tiers](https://www.oemstrade.com/search/UCC21520)); the **STM32G474RET6** MCU is $4.86 at 960 ([Mouser tiers](https://www.oemstrade.com/search/stm32g474re)); and the VL53L1X sensor allocation uses $3.60 at 3,600 ([SnapEDA distributor listing](https://www.snapeda.com/parts/VL53L1CXV0FY/1/STMicroelectronics/view-part/)).

The capacitor's 38.19 g is a distributor-listed mass. Small-IC masses are conservative package-based estimates, not manufacturer-certified masses. PCB, converters, passives, connectors and assembly are explicit engineering allowances, so this is a reproducible component-level ledger, not a production bill of materials.

### 7.1 Recovered-energy, full-discharge reference design

| Item | Quantity basis | Mass, g/m | Cost, $/m |
|---|---|---:|---:|
| C4AQ 40 µF/450 V film capacitors | 4 per 2 m | 76.380 | 16.600 |
| IGLD65R110D2 GaN FETs | 8 per 2 m | 0.480 | 6.760 |
| UCC21520 dual isolated drivers | 2 per 2 m | 0.400 | 2.630 |
| Isolated bias converters | allowance | 1.000 | 4.000 |
| STM32G474RET6 controller | 1 per 10 m | 0.050 | 0.486 |
| VL53L1X optical-module placeholder | 1 per 10 m, 0.5 g module | 0.050 | 0.360 |
| PCB and copper | 50 cm²/m, four 35 µm copper layers plus FR-4, rounded allowance | 25.000 | 8.000 |
| Ceramic decoupling/snubbers | allowance | 5.000 | 2.000 |
| Anodized 0.25 mm Al radiator | 1 W/m at 350 K | 1.915 | 0.050 |
| Connectors and harness | allowance | 10.000 | 3.000 |
| **Total** | | **120.275** | **43.886** |

The four scenarios compare as follows:

| Architecture | Capacitor mass, g/m | Total mass, g/m | Total cost, $/m | 4,000 km mass | 4,000 km cost |
|---|---:|---:|---:|---:|---:|
| Recovered, full discharge | 76.380 | **120.275** | **43.886** | 481.1 t | $175.54 M |
| Raw 25 J/m, full discharge | 305.520 | **350.135** | **103.826** | 1,400.5 t | $415.30 M |
| Recovered, 10% droop | 324.615 | **368.510** | **97.836** | 1,474.0 t | $391.34 M |
| Raw 25 J/m, 10% droop | 1,584.885 | **1,629.500** | **381.876** | 6,518.0 t | $1,527.50 M |

Only the first fits Lofstrom's 300 g/m line. The raw case fails even before switches and sensors; both regulated 10%-droop cases fail decisively. A distributed bus that supplies most energy from elsewhere would reduce local capacitance, but then its cable mass, fault protection and pulse-current delivery must enter the ledger instead.

### 7.2 Quiescent standby and radiation

The UCC21520 datasheet gives typical quiescent currents of 1.5 mA on the 5 V input and 1.0 mA per 12 V output channel. The MCU allocation uses 35 mA at 3.3 V; the sensor uses the VL53L1X datasheet's 16 mA typical long-distance ranging current at 2.8 V ([ST MCU datasheet](https://www.st.com/resource/en/datasheet/stm32g474cb.pdf), [ST sensor datasheet](https://www.st.com/resource/en/datasheet/vl53l1x.pdf)).

| Standby item | Power, mW/m |
|---|---:|
| Two drivers per section, including 80%-efficient output bias | 37.500 |
| MCU, one per 10 m | 11.550 |
| Continuously active ToF sensor, one per 10 m | 4.480 |
| Isolated-supply no-load allowance | 50.000 |
| Network/passives allowance | 20.000 |
| **Total** | **123.530 mW/m** |

Across 4,000 km this is **0.494 MW** standby. Actual sleep-state power can be lower, but continuously ready control electronics should not be assigned an unverified zero.

In vacuum, convection is absent. Net radiated power from effective radiating area `A` is

\[
P/A=\epsilon\sigma_{SB}(T^4-T_s^4).
\]

For `epsilon=0.9`, `T=350 K`, and surroundings `Ts=300 K`, this is **352.449 W/m²**. A 1 W/m design allowance needs `A=0.0028373 m²/m=28.373 cm²/m`. At 0.25 mm aluminum thickness (`rho=2700 kg/m³`), its mass is **1.915 g/m**. This area is total effective radiating area; a sheet radiating from two sides needs half the plan area.

At 300 K with 300 K surroundings, net radiation is zero, so a finite temperature rise is mandatory. Peak pulse energy can be buffered by component/PCB heat capacity and radiated later; sizing a radiator for 25 kW instantaneous throughput would be a category error.

### 7.3 Optical sensing remains an engineering gap

The VL53L1X integrates a 940 nm VCSEL and SPAD receiver in a 4.9 x 2.5 x 1.56 mm package, but its public datasheet supports only up to 50 Hz ranging, and typical carrier modules specify millimetre resolution. A 0.5 g carrier mass is documented for the related Pololu VL53L0X module ([module mass/current](https://www.pololu.com/product-info-merged/2490)). It is therefore useful only as a concrete lower-bound optical-module placeholder.

The track controller described by Lofstrom updates each 2 m section every 1 ms and needs gap measurements far finer than 1 mm. A credible implementation needs a custom high-bandwidth optical triangulation or interferometric head, radiation/vacuum-qualified optics, calibration, and target reflectivity analysis. Its mass and cost are not established by the present inputs. Consequently, the 120.275 g/m result proves **component-level mass plausibility for the recovered/full-discharge architecture**, not a complete, qualified 300 g/m controller.

## 8. Verification

Two standard-library Python scripts in this directory reproduce every derived table:

```bash
python3 electromagnetic.py
python3 electronics_ledger.py
```

`electromagnetic.py` directly evaluates the diffusion solution, gap-filtered spatial harmonics, exact finite-sheet hyperbolic functions, solid and laminated loss models, drag forces, and heating. Its assertions check the odd-harmonic zeta sum, the exact-to-thin-sheet limit, harmonic convergence, and the force-only/surface-loss algebraic identity.

`electronics_ledger.py` directly evaluates section power/current, stored and usable capacitor energy, integer component counts, per-metre mass/cost, 4,000 km totals, standby power, Stefan–Boltzmann radiator sizing, and pulse conduction heat. Assertions check capacitor energy, droop fraction, power sizing, and capacitor ripple-current allocation.

Both scripts completed successfully with all checks passing.

## Bottom line

A solid or poorly oriented/woven rotor sees severe diffusion screening and potentially unacceptable eddy drag at even modest coil-current mismatch. The most useful normalized relation is the `r²` solid-iron formula in §3, not a single unconditional MW number. Laminated rotor performance cannot be certified without flux-oriented stack geometry and the winding boundary condition.

The 300 g/m electronics line is not inherently absurd, but it closes only with energy recovery and optimistic local-capacitor discharge. Literal 25 J/m local storage exceeds the budget with capacitors alone, and 10% bus droop makes even the 5 J/m case exceed it. Radiator mass is manageable at sub-watt standby; sensor performance, distributed energy delivery, fault tolerance and qualified assembly mass remain the important unclosed items.
