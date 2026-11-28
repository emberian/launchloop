# Open

The hard things that remain. A result counts as progress only if it closes or narrows one of these.

1. **Hold Birch's ring with real authority.** The linearised two-hop law is stable; with its own ±40 A trim
   the nonlinear model loses the 50 mm gap for a 0.2 mm long wave or a static frame load of 0.02 N/m
   (`reviews/08`). Open: a law whose basin is a useful fraction of the gap, with the ladder cable, its 85.7 s
   return and the ram limits inside the stability analysis rather than outside it, and with sensors that exist
   in orbit (no surveyed inertial datum).

2. **Get the rotor out of a deflector and onto a track.** The deflector's suspension is 25 to 120 times stiffer
   in frequency than the track's. A sub-millimetre bounce in the turn leaves it as a pointing error; the track
   accepts about $\Omega_T g_0 / v \approx 5\times10^{-5}$ rad. Open: the matching section (how long, how
   stiff, what field uniformity) and whether it survives every speed of the spin-up, when the resonant error
   wavelength $2\pi v/\Omega_D$ sweeps from metres to tens of metres (`docs/10`). All five spin-ups in
   `docs/10` end in wall contact near a junction; the perfect-field run (11.9 km/s) is undiagnosed, and no
   vehicle launch has been simulated.

3. **Take thrust from a cold rotor.** Momentum passed to a vehicle moving at $v_{veh}$ from a rotor moving at
   $v_r$ releases $F(v_r - v_{veh})$; if it is released in the rotor, each metre of rotor receives the thrust
   $F$ in joules. At 150 kN that is 150 kJ/m against 1.75 kJ/m of enthalpy between 40 K and current sharing
   and 20 mW/m of radiation. Open: a coupling that puts the heat somewhere that can take 2 GW, or a
   suspension that does not need a cold rotor on the launch track (`docs/10`).

4. **The lofted track at long wavelength.** A rotor-frame damper alone cannot remove the flutter between the
   rotor's slow wave and the sheath's bounce: it needs lab-frame loss on the sheath too
   ($\gamma_r \gamma_s > g^2$, `docs/10`). The model supplies it with moving ballast of finite stroke and
   with tension-only anchors on spreader footprints. Open: the anchor cables as delayed lines, the inclines
   and the 80 km of altitude, deployment from the surface, and the stroke budget under a vehicle.

5. **Short waves under a delayed actuator.** A stationary coil with lag and latency anti-damps rotor waves
   shorter than about $v\sqrt{\tau\tau_d}$ (30 m here). The model removes them with a material-frame estimate
   that rides with the rotor. Open: the rotor's own material and joint loss, which nothing in the repository
   measures, and the Doppler sensor's noise floor.

6. **Proofs about solutions, not plane waves.** `lean/LaunchLoop/PlaneWave.lean` proves the two-frame
   threshold, the rigid-span buckling condition and the damping by a rotor-carried loop for plane waves only.
   Open: an energy estimate or well-posedness statement for the initial-value problem, and the claim of
   `docs/06` that no bounded passive internal damper removes long-wave buckling of the flexible two-field
   system (only the rigid-coupling limit is proved).

7. **`docs/04`, `docs/05`, `docs/06` have had no independent re-derivation.** Their suites run and their
   headline algebra is checked in Lean, but nobody other than the authors has recomputed the fault envelopes,
   the design-space floors or the information rates.

8. **The rotor as a structure.** Joints are soft hinges on a 1 m mesh and the shell is one ovalisation mode.
   Open: a joint model that resolves the sleeve, axial sliding under vehicle drag (the closing speed across a
   joint is $F/(m_r(v_r - v_{veh}))$, 3.6 to 17 m/s), and a superconducting joint that slides.
