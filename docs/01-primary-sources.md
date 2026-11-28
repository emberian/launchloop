# Primary-Source Audit

Every outside claim in `README.md`, `START.md`, and `sources/` was checked against primary texts before writing the equations of motion or any controller analysis. This document records what was read in full, what could not be retrieved, and where the secondary summaries in `sources/` diverge from the primary equations. *(Adversarially audited against primary texts by **GPT-6.2 Astra** in [`reviews/01-astra-audit-wave1.md`](../reviews/01-astra-audit-wave1.md), which caught Birch Table 8 Note 3's per-ring load factor of 2.)*

---

## 1. Primary sources read in full

### Keith Lofstrom (`launchloop.com` and papers)

Primary texts were retrieved from `launchloop.com`, raw (`id_`) Internet Archive captures, and a 2026-11-21 full-text crawl of `launchloop.com` (live HTTP on `launchloop.com` refused connections intermittently at session start and answered later in the session, matching the archived PDFs byte-for-byte):

1. **Keith H. Lofstrom, *"The Launch Loop: A Low Cost Earth-to-High-Orbit Launch System,"* AIAA-85-1368** (21st AIAA/SAE/ASME/ASEE Joint Propulsion Conference, Monterey, CA, July 8–10, 1985; author's 32-page typeset reissue dated March 17, 2002, attached at `launchloop.com/LaunchLoop?action=AttachFile&do=get&target=launchloop.pdf`, 72 labeled equation displays numbered 1–71 with `(44)` used twice). **Read in full (all 32 pages).**
2. **Keith Lofstrom, *"The Launch Loop: A Low Cost Earth-to-High-Orbit Launch System,"* 2009 Space Elevator Conference edition** (dated July 31, 2009, hosted at `slides.launchloop.com/launchloop.pdf`, 40 pages, 72 labeled displays numbered 1–71; prepends narrative §1 *"A trip to Geosynchronous Orbit"*, adds an elevator section, and updates the rotor from a $5\,\text{cm} \times 7.6\,\text{mm}$ flat ribbon to a $5\,\text{cm}$-diameter, $2.4\text{–}2.5\,\text{mm}$-wall hollow iron cylinder). **Read in full (all 40 pages).**
3. **`launchloop.com/NumericalSimulation`** (last edited `2011-05-25 13:29:38` by contributor `77`) **and its attached 441-line C++ source `main.cpp`** (by Kristian Andresen, `20,776` bytes). **Read in full.**
4. **`launchloop.com/ShortIntro`** (last edited `2022-01-24 17:28:20` by `KeithLofstrom`). **Read in full.**
5. **`launchloop.com/Stability`** (last edited `2011-02-27 07:17:58` by `KeithLofstrom`). **Read in full.**
6. **`launchloop.com/TrackTension`** (last edited `2017-07-06 01:56:08` by `KeithLofstrom`) **and `SE2017` abstract `launchloop2.0`** (*"Launch Loop 2.0 - Space Launch without Unobtainium"*, `2,784` bytes). **Read in full.**
7. **`launchloop.com/CenterOfMassWave`** (last edited `2022-10-22 05:05:57` by `KeithLofstrom`). **Read in full.**
8. **`launchloop.com/Radial Control`** (last edited `2020-07-13 19:23:18` by `KeithLofstrom`). **Read in full.**
9. **`launchloop.com/DynamicStructures`** (last edited `2018-05-07 17:53:23` by `KeithLofstrom`). **Read in full.**
10. **`launchloop.com/DomesticStructures`**, **`launchloop.com/OrbitalRings`**, and **`launchloop.com/LaunchLoop`**. **Read in full.**

### Paul Birch (*Journal of the British Interplanetary Society* facsimile scans)

Retrieved from the Paul Birch Web Archive (`orionsarm.com/fm_store/`) and read page-by-page from the facsimile page images:

1. **Paul Birch, *"Orbital Ring Systems and Jacob's Ladders – I,"* *JBIS*, Vol. 35, pp. 475–497 (1982)** (`OrbitalRings-I.pdf`, 24 PDF pages including p. 474 frontispiece; part of §3 on pp. 482 and 483 was transposed during final preparation for printing, as noted at the end of Part II, p. 128, and §6.2 on p. 491 is misnumbered `7.2` between `6.1` and `6.3`). **Read in full (all 24 pages).**
2. **Paul Birch, *"Orbital Ring Systems and Jacob's Ladders – II,"* *JBIS*, Vol. 36, pp. 115–128 (1983)** (`OrbitalRings-II.pdf`, 14 PDF pages; Birch's HTML index lists the year as 1982, whereas the journal masthead on p. 115 is 1983). **Read in full (all 14 pages).**
3. **Paul Birch, *"Orbital Ring Systems and Jacob's Ladders – III,"* *JBIS*, Vol. 36, pp. 231–238 (1983)** (`OrbitalRings-III.pdf`, 8 PDF pages; masthead is 1983). **Read in full (all 8 pages).**
4. **Paul Birch, *"Dynamic Compression Members,"* *JBIS*, Vol. 42, pp. 501–508 (1989)** (`DynamicCompressionMembers.pdf`, 8 PDF pages). **Read in full (all 8 pages).**

### What could not be checked against primary text

- **`launchloop.com/VelocityTransformer` and the prospective long 2017 PDF**: `SE2017`'s `launchloop2.0` abstract states *"The pdf paper will be long"* (prospective); `VelocityTransformer` returned HTTP 403 and was not in the text crawl, so the two short quotes in `sources/04-claude-sf-and-untouched.md` (#9) could not be matched to a standalone 2017 paper.
- **Arnold et al., *"Mass Drivers II: Structural Dynamics,"* in *Space Resources and Space Settlements*, NASA SP-428, pp. 87–157 (1979)**: Cited by Birch (Part I, p. 491, Ref. 3 on p. 497) for the capped-tube static balance $(T/r_c) - F = 0$. Birch's reproduction in Eqs. (144)–(146) was read directly rather than NASA SP-428 itself.
- **Unrelated megastructure entries in `sources/`** (Ringworld, beamriders, space runways, vacuum balloons, Taylor–Couette gravity balloons): Outside the scope of the Launch Loop / Orbital Ring control problem.

---

## 2. Verification of the 180-microsecond figure

### Primary text

In the **1985 AIAA-85-1368 paper, §7 (*"Stability of a Magnetically Deflected Ribbon"*, p. 9)**—and essentially verbatim in the **2009 edition, §8 (p. 12)**—Lofstrom writes:

> "Assuming a ribbon speed of $14\,\text{km/s}$, and a deflector radius of $14\,\text{km}$, the deflection acceleration on the ribbon is $14{,}000\,\text{m/s}^2$, or $1430\,g$'s. If the nominal gap between the magnet and the ribbon is $1\,\text{mm}$, a perturbation of only $1\,\mu\text{m}$ results in a perturbation acceleration of $28\,\text{m/s}^2$, which increases the perturbation still further. For the parameters given, perturbations double every 180 microseconds, or every 2.5 meters of travel down the deflector."

On the next page (1985 p. 10, Eqs. 9–12; 2009 p. 13, Eqs. 9–12), Lofstrom linearises the attractive reluctance force $f = W_P \mu_0 I^2 / (4 g^2)$ at nominal gap $g_0$ and nominal centrifugal acceleration $a_0 = V_r^2 / R_D$ in the frame $\hat{x} = x - V_r t$ moving with the rotor:

$$\frac{d^2 \hat{z}_r}{dt^2} = \left(\frac{2 a_0}{g_0}\right) \hat{z}_r, \qquad \hat{z}_r(t) = \hat{z}_{r0}\, e^{\pm t / \tau}, \qquad \tau \equiv \left(\frac{g_0}{2 a_0}\right)^{1/2} \tag{Lofstrom 11–12}$$

followed immediately by the sentence:

> "The doubling time for the perturbation is $(\tau \ln 2)$."

Then in **1985 §9, p. 12** (2009 §9/10, p. 16), comparing the $80\,\text{km}$ track to the D-deflector, Lofstrom writes:

> "The characteristic time $\tau \equiv (g_0 m_r / 2 f_0)^{1/2}$ is much longer than the $\tau$ of the D magnets; 30 milliseconds versus 180 microseconds."

### Audit of the numbers

Evaluating Lofstrom's own formulas at $V_r = 14{,}000\,\text{m/s}$, $R_D = 14{,}000\,\text{m}$, and $g_0 = 10^{-3}\,\text{m}$:

1. **Nominal centrifugal acceleration**:
   $$a_0 = \frac{V_r^2}{R_D} = \frac{(1.4 \times 10^4\,\text{m/s})^2}{1.4 \times 10^4\,\text{m}} = 14{,}000\,\text{m/s}^2 = 1427.1\,g \approx 1430\,g.$$
2. **Earnshaw instability rate and $1\,\mu\text{m}$ perturbation acceleration**:
   $$\gamma_D^2 = \frac{2 a_0}{g_0} = \frac{28{,}000\,\text{m/s}^2}{10^{-3}\,\text{m}} = 2.8 \times 10^7\,\text{s}^{-2} \implies \ddot{\hat{z}}_r(1\,\mu\text{m}) = 28\,\text{m/s}^2 \quad (\text{exact}).$$
3. **$e$-folding time $\tau$ vs. doubling time**:
   $$\tau_D = \gamma_D^{-1} = \sqrt{\frac{10^{-3}}{28{,}000}} = 1.8898 \times 10^{-4}\,\text{s} = \mathbf{189.0\,\mu\text{s}}, \qquad V_r \tau_D = 2.646\,\text{m}.$$
   - For the pure growing exponential mode $e^{+t/\tau_D}$, the **doubling time** is
     $$t_{\text{double, exp}} = \tau_D \ln 2 = 0.69315 \times 188.98\,\mu\text{s} = \mathbf{131.0\,\mu\text{s}} \quad (1.834\,\text{m}\text{ of rotor travel}).$$
   - For a static offset released from rest ($\hat{z}_r(0) = \delta z$, $\dot{\hat{z}}_r(0) = 0$), $\hat{z}_r(t) = \delta z \cosh(t/\tau_D)$, so the displacement doubles at
     $$t_{\text{double, cosh}} = \tau_D \operatorname{arccosh}(2) = 1.31696 \times 188.98\,\mu\text{s} = \mathbf{248.9\,\mu\text{s}} \quad (3.484\,\text{m}\text{ of rotor travel}).$$

**Verdict on the 180 $\mu$s figure:** The quote is genuinely in Lofstrom's primary paper (1985 §7 p. 9; 2009 §8 p. 12), **but Lofstrom conflated his rounded $e$-folding time $\tau_D \approx 180\,\mu\text{s}$ ($189.0\,\mu\text{s}$ exact, confirmed on 1985 p. 12 where he explicitly writes "the $\tau$ of the D magnets; ... 180 microseconds") with the doubling time** in his prose summary on p. 9, despite writing the correct relation $t_{\text{double}} = \tau \ln 2 = 131.0\,\mu\text{s}$ ten lines later. Moreover, on `ShortIntro` (2022), Lofstrom tightened the ambit turn radius from $14\,\text{km}$ to $6\,\text{km}$, which raises $a_0$ to $32{,}667\,\text{m/s}^2$ ($3{,}330\,g$) and shrinks $\tau_D$ at a $1\,\text{mm}$ gap to **$123.7\,\mu\text{s}$** ($\tau_D \ln 2 = \mathbf{85.8\,\mu\text{s}}$, $1.20\,\text{m}$ of rotor travel).

### Four additional errors/slips caught in Lofstrom's primary equations

Checking every numbered equation in both the 1985 and 2009 editions turned up four concrete mathematical/typographical issues that must be corrected before analysis:

1. **80 km track $\tau$ value (`30 milliseconds`, 1985 p. 12 / 2009 p. 16)**: At the 80 km prograde launch track, $V_r = 14{,}000\,\text{m/s}$, $V_o \approx 7{,}400\,\text{m/s}$ (surface-relative equatorial orbital speed), $m_r = 3\,\text{kg/m}$, $f_0 = 68.5\,\text{N/m}$ ($a_0 = f_0 / m_r = 22.83\,\text{m/s}^2$), and $g_0 = 0.01\,\text{m}$. The exact rigid-track Earnshaw time constant is
   $$\tau_{\text{track}} = \sqrt{\frac{g_0 m_r}{2 f_0}} = \sqrt{\frac{0.01 \times 3}{2 \times 68.5}} = \mathbf{14.80\,\text{ms}},$$
   and when coupled to a free sheath of mass $m_s = 7.1\,\text{kg/m}$ ($\mu = m_s/m_r = 2.37$), the $k \to 0$ relative-gap growth time is $\tau_{\text{gap}} = \tau_{\text{track}} / \sqrt{1 + 1/\mu} = \mathbf{12.40\,\text{ms}}$ ($\tau_{\text{gap}} \ln 2 = 8.60\,\text{ms}$)—roughly $2.4\times$ faster than Lofstrom's rounded `30 milliseconds` figure.
2. **Bending cutoff wavelength $\lambda_c$ in the 2009 tubular-rotor edition (2009 Eq. 20, p. 14–15)**:
   - In the **1985 flat-ribbon paper** ($\delta = 7.6\,\text{mm}$, $C_{\text{Fe}} = 5{,}177\,\text{m/s}$, $g_0 = 1\,\text{mm}$, $a_0 = 14{,}000\,\text{m/s}^2$ in the D-magnet), Eq. (20) gives
     $$\lambda_c = 2\pi \left(\frac{g_0 C_{\text{Fe}}^2 \delta^2}{24 a_0}\right)^{1/4} = 2\pi \left(\frac{10^{-3} \times 5177^2 \times 0.0076^2}{24 \times 14000}\right)^{1/4} = \mathbf{0.290\,\text{m}} \approx 30\,\text{cm},$$
     matching Lofstrom's `31 cm` / `30 cm` statement for the D-deflector.
   - In the **2009 tubular-rotor paper** ($5\,\text{cm}$ diameter $\implies R = 0.025\,\text{m}$, wall $2.4\,\text{mm}$), Lofstrom kept the prose `wavelengths less than 30 cm` on p. 12, then on p. 15 evaluated Eq. (20) at the launch track ($g_0 = 0.01\,\text{m}$, $a_0 = 9.81\,\text{m/s}^2$) by writing `R = 0.25 m` in the text while computing $(g_0 C_{\text{Fe}}^2 R^2 / (4 a_0))^{1/4}$ with $R = 0.025\,\text{m}$ **and omitting the factor of $2\pi$** ($(4.269)^{1/4} = 1.437\,\text{m} \to \text{"144 cm"}$ instead of $2\pi \times 1.437 = 9.03\,\text{m}$, or $7.31\,\text{m}$ at the true $a_0 = 22.83\,\text{m/s}^2$; in the D-magnet, the $5\,\text{cm}$ tube has $\lambda_c = 2\pi (10^{-3} \times 5177^2 \times 0.025^2 / 56{,}000)^{1/4} = \mathbf{0.826\,\text{m}}$).
3. **Coriolis cross-term sign error in fixed-frame Eq. (24) and Earnshaw sign inversion in Eqs. (23)–(33) (1985 p. 12–13; 2009 p. 16–17)**: Transforming $\hat{z}_r(\hat{x}, t)$ with $\hat{x} = x - V_r t$ to laboratory coordinates $z_r(x, t) = \hat{z}_r(x - V_r t, t)$ replaces $\partial_t|_{\hat{x}}$ by the convective derivative $(\partial_t + V_r \partial_x)$, giving
   $$\left(\frac{\partial}{\partial t} + V_r \frac{\partial}{\partial x}\right)^2 z_r = \frac{\partial^2 z_r}{\partial t^2} \mathbf{+} 2 V_r \frac{\partial^2 z_r}{\partial x \partial t} + V_r^2 \frac{\partial^2 z_r}{\partial x^2}.$$
   Lofstrom's Eq. (24) prints $-2 V_r \frac{\partial^2 z_r}{\partial x \partial t}$ (wrong sign, though Eq. 27 uses $(\omega - V_r k)^2$). In addition, Eqs. (23)–(28) print $-(2 f_0 / g_0)(z_r - z_s)$ where $+ (2 f_0 / g_0)(z_r - z_s)$ is required for destabilizing Earnshaw attraction, Eq. (32) drops the momentum-conservation minus sign in $z_r = -\mu \omega^2 / (\omega - \omega_k)^2\, z_s$, and Eqs. (35)–(36) give $f(\xi) = (a_0 + \gamma \mu \omega_k^2)/(a_0 + \mu \omega_k^2) \ne \gamma$ unless the $\xi^2$ gain in Eq. (36) is divided by $\gamma$.
4. **Tension subscript typo in Eq. (25) and orbital-decay dimensional typo in Eq. (45)**: Eq. (25) ends with $-T_s \frac{\partial^2 z_r}{\partial x^2}$ instead of $-T_s \frac{\partial^2 z_s}{\partial x^2}$ (corrected to $+T_s k^2 z_s$ in Eq. 28), and Eq. (45) prints $\partial E / \partial h = 0.5 M_d a_g h$ with an extraneous factor of $h$. Note also that in Eqs. (30)–(36), Lofstrom re-uses $a_0$ to denote $\alpha_0 / m_r = 2 f_0 / (m_r g_0)$ (units $\text{s}^{-2}$).

---

## 3. Verification of Paul Birch's 1982 proof and 1989 retraction

### Birch's 1982 "dynamically neutral" proof (*JBIS* 35, p. 491)

In *Orbital Ring Systems and Jacob's Ladders – I*, §6.2 (printed as `7.2 Stability of a Continuous Skyhook ORS`, p. 491), Birch models a stationary continuous skyhook tube of line density $m_t$ enclosing two counter-rotating orbital rings, each of line density $m_s$ and speed $V_0$:

> "We examine the effect of bending the tube and therefore the fluid streams by taking a small section of the tube as in Fig. 24, in which the radius of curvature of the element is $r_c$. The streams are allowed to rebound elastically at the ends; this is equivalent to letting each stream enter and leave the element.
> Let the tension at the ends (due to the rebound) be $T$ and let the outwards centrifugal force be $F$ per unit length.
> Now
> $$T = 2 m_s V_0^2 \quad (144) \qquad \text{and} \qquad F = 2 m_s V_0^2 / r_c \quad (145)$$
> The net force per unit length, acting to straighten the tube, is
> $$(T / r_c) - F = 0 \quad (146)$$
> That is, the tube is dynamically neutral in the absence of external forces. It will not try to straighten itself or to kink. This problem is treated more fully in Ref. 3 [Arnold et al., NASA SP-428, 1979], from which this result is taken."

Birch then perturbs only the uniform breathing mode $r \to r + dr$ under angular-momentum conservation ($dV_0/dr = -V_0/r$), obtaining radial orbital oscillation at $\omega = (g_r / r)^{1/2}$ (Eq. 158, p. 492), and concludes:

> "To sum up, the combination of neutral stability for fluid streams inside a tube and the stability of the ORS 'orbit' prove that the continuous-skyhook ORS is a dynamically stable structure."

### Birch's 1989 caution/retraction (*JBIS* 42, p. 502) and the May 1983 Princeton origin

In *Dynamic Compression Members* (*JBIS* 42, pp. 501–508, 1989), §2, p. 502 (right column, second paragraph), Birch writes verbatim:

> "The stability of Orbital Ring Systems has been considered in some detail [2] but readers should be cautioned that some of the analysis was in error and that additional instabilities exist which must be countered.
> A full analysis of the stability problems of dynamic compression members would be both complicated and strongly dependent upon the specific configuration; it is to be expected that the major part of the effort in designing practical structures using dynamic compression members would have to be expended on it."

Reference `[2]` on p. 508 is *Orbital Ring Systems and Jacob's Ladders – I*, *JBIS* 35, 475 (1982).

Furthermore, Keith Lofstrom's primary historical note on `launchloop.com/DynamicStructures` (originally written July 2005, last edited 2018-05-07) documents the exact meeting where Birch discovered the error, six months after Part I appeared:

> "In May 1983, I met with Ken [Brakke] and Paul [Birch] at the 6th Princeton Space Manufacturing Conference. None of our papers were accepted, but we took over a classroom for a couple of days afterwards to formalize some analysis conventions and do some calculus together. There we explored the 'two stream instability', with Paul becoming convinced that we could never make it work."

### Diagnosis of Birch's 1982 error (our structural & dynamic audit of Eqs. 144–148)

Note that Birch's 1989 paragraph above states only that *"some of the analysis was in error and that additional instabilities exist which must be countered"*—it does not name a specific equation, nor does it claim that an orbital ring cannot be stabilized (rather, that countering those instabilities is a primary design task). Comparing Birch's 1982 Eqs. (144)–(148) directly against continuum mechanics confirms and sharpens the diagnosis sketched in `sources/03-carbon-sf.md`:

1. **Phantom end-cap tension ($T_{\text{tube}} = 2 m_s V_0^2$ vs. $T_{\text{tube}} = 0$)**: In Fig. 24, closing an isolated tube segment with end-caps against which the $\pm V_0$ streams rebound elastically transfers an outward longitudinal force $T = 2 m_s V_0^2$ onto the **tube wall**, placing the stationary casing under enormous mechanical tension. That identity holds for a self-contained capped hydraulic strut whose casing carries the return tension of its own end-reflectors (as in Fig. 1 of Birch 1989), and is the classical static Bourdon-tube / capped-pipe cancellation. **In an Orbital Ring encircling a planet, there are no end-caps.** Immediately after Eq. (146), Birch writes the radial equilibrium of the ring around Earth (Eqs. 147–148):
   $$W = (m_t + 2 m_s) g_r = F = \frac{2 m_s V_0^2}{r}.$$
   Here the outward centrifugal thrust $2 m_s V_0^2 / r$ of the super-orbital rings is balanced by **gravity $W$** (and suspended Jacob's Ladder loads), while the stationary geosynchronous skyhook casing sits in **zero hoop tension** ($T_t = 0$). Had the stationary casing actually carried tension $T_t = +2 m_s V_0^2$, its inward hoop force $T_t / r = 2 m_s V_0^2 / r$ would cancel $100\%$ of the stream's centrifugal lift, leaving zero net force to support either $(m_t + 2 m_s) g_r$ or any payload!
2. **Omission of non-zero-frequency transverse wave dynamics (two-stream / Kelvin–Helmholtz / Paidoussis instability)**: Even if a fraction of longitudinal tension $T_t$ is present in the stationary sheath, Eq. (146) sets $\partial_t = 0$ and treats only static curvature $1/r_c$. For transverse waves $y(x, t) \propto e^{i(\omega t - k x)}$ at wavelength $\lambda = 2\pi/k \ll 2\pi r$:
   - Locking the two counter-rotating streams ($\pm V_0$) rigidly to the tube ($y_+ = y_- = y_t = y$) gives
     $$(m_t + 2 m_s) \partial_t^2 y + (2 m_s V_0^2 - T_t) \partial_x^2 y + EI_{\text{eff}} \partial_x^4 y = 0 \implies \omega^2 = \frac{(T_t - 2 m_s V_0^2) k^2 + EI_{\text{eff}} k^4}{m_t + 2 m_s}.$$
     Whenever $T_t < 2 m_s V_0^2$—which is **mandatory** for the ring to support positive net radial weight $W = (2 m_s V_0^2 - T_t)/r > 0$—every wavenumber below $k_c = \sqrt{(2 m_s V_0^2 - T_t)/EI_{\text{eff}}}$ has $\omega^2 < 0$ (exponential buckling/firehose blowup).
   - Allowing the moving ring(s) and stationary sheath to displace separately across a finite magnetic suspension gap (even with **repulsive** superconducting levitation of positive stiffness $k_m > 0$, as in Birch Part I §3.5–3.6, Eq. 80, $z_0 = 2.5\text{–}5.0\,\text{cm}$) produces the full **two-stream Kelvin–Helmholtz instability** explored at Princeton in May 1983, derived in `docs/02-linearised-equations.md`.

---

## 4. Verification of `NumericalSimulation`, `ShortIntro`, `Stability`, and `Radial Control`

| Claim in `sources/` | Primary source check | Verdict |
|---|---|---|
| `NumericalSimulation` states passive stability requires $T > \rho_r v_r^2$ while lofting requires $T < \rho_r v_r^2$ | `NumericalSimulation` §*Stability Issues* (`2011-05-25`, last edited by `77`; attached `main.cpp` credits Kristian Andresen): *"The fundamental condition of stability for a launch loop is that the track tension is greater than the rotor density times the square of the rotor velocity. ... Interestingly, if you reverse the sign of the condition of stability, it becomes the condition which must hold for the loop to have any ability to loft itself, which is of course a problem, and this is why active stabilization is needed."* | **Confirmed** (authored by Kristian Andresen / `77`; note that $T > \rho_r v_r^2$ is the static buckling / positive fixed-frame energy threshold, whereas the free-span locked temporal Kelvin–Helmholtz threshold for a single stream is $T > \frac{\rho_r \rho_s}{\rho_r + \rho_s} v_r^2$). |
| `NumericalSimulation` used an Euler point-mass composite model with `"no divergence between sheath and rotor at any location"` that heated up | `NumericalSimulation` prose and `main.cpp` (lines 48–75, 157–272): 200-segment composite point-mass model (`40 km` apex, `100 km` span, `v_r = 2,000 m/s` apex, `1 kg/m` rotor, iterated `~10 kg/m` track, 4 helical tracks with artificial guy-wire springs, split gravity + mass-transfer updates), assuming `"no divergence between sheath and rotor at any location"` and listing energy conservation as unfinished (`To do: - Conservation of energy`). | **Confirmed** (`main.cpp` read in full). |
| `ShortIntro` says lateral stability is governed by *"eight coupled, fourth order, nonlinear partial differential equations"* still unsolved | `ShortIntro` (`2022-01-24`, by `KeithLofstrom`): *"Be aware that lateral stability is described by eight coupled, fourth order, nonlinear partial differential equations. Without proper control, involving whole system measurement and rapid computed optimization, these equations can be unstable and diverge rapidly. I am still working on this complex mathematical problem."* `ShortIntro` does not write out those eight PDEs; one natural physical count in the elevated-return design is 2 transverse axes ($z, y$) $\times$ {rotor, sheath} $\times$ {forward, return} = 8 fourth-order fields. | **Confirmed, with structural note.** |
| Long-baseline curvature sensing hits a geometric conditioning wall (`Stability`) | `Stability` (`2011-02-27`, by `KeithLofstrom`): proposes curvature-rate damping $\propto \partial_t \partial_L^2 z$ and computes shallow-triangle sensitivity $\partial D / \partial A \approx A / (2D)$. **Arithmetic slip caught in `Stability`:** for $A = 100\,\text{km}$ and $D = 1\,\text{cm}$, $A/(2D) = \mathbf{5 \times 10^6}$ (not $5 \times 10^5$ as printed on the wiki!), so a $20\,\text{nm}$ ($2 \times 10^{-13}$ fractional) range error maps to **$100\,\text{mm}$** of height error (and nominal sag closure $A + B - C \approx D^2/A$ is only $1\,\text{nm}$, making linear triangulation over $100\,\text{km}$ even more ill-conditioned than Lofstrom's estimate; hence his shift to multi-tier $20\,\text{m} / 4\,\text{km}$ laser trusses). | **Confirmed, and conditioning is $10\times$–$100\times$ tighter than printed on `Stability`.** |
| Local controllers lack bandwidth for global state (`Radial Control`) | `Radial Control` (`2020-07-13`, by `KeithLofstrom`): opens with *"Handwaving Warning!"* and states *"There is not enough bandwidth to provide local controllers with the global state of the loop."* | **Confirmed.** |
| Orion's Arm *Mass-Stream Technology* asserts safety in one sentence despite Birch's withdrawal (`47-claude-orions-arm.md`) | Birch's four papers on `orionsarm.com/fm_store/` confirm OA hosts both Birch 1982 and Birch 1989 (`DynamicCompressionMembers.pdf`), where p. 502 explicitly warns that the 1982 ORS stability analysis was in error. | **Confirmed.** |
