# From `47-claude-orions-arm`

Collected 2026-11-27. See the note in README.md on what is reliable here.

### 22. Mass streams, dynamic compression members, and why nobody builds Paul Birch's machines
The setting's megastructures stand on streams of magnetically deflected pellets rather than on material strength. The
articles lean on Birch's JBIS papers; the forum asks the obvious question.
- Sources: "Mass-Stream Technology", https://www.orionsarm.com/eg-article/47e1bb1fc898c (Drashner, Bowers, notes by
  Sandberg; 2001-12-12): "Despite the apparent vulnerability of such systems to possible power failures, they are
  actually quite safe and reliable." Forum, https://www.orionsarm.com/forum/showthread.php?tid=796 (2014-02-23),
  Drashner: "There's also issues of trusting large, expensive structure to be supported by inherently unstable
  systems." Rynn: "ask any engineer if the path from paper-to-product is an easy 1:1 mapping and they'll laugh hysterically."
  The site hosts a Paul Birch archive (https://www.orionsarm.com/fm_store/Paul%20Birch's%20Page.htm).
- How far: the encyclopedia asserts safety in one sentence; the thread gives the reason for doubt in one sentence. The
  2020 consolidation thread (tid=4562) is about titles. Nobody on the project has done the stability analysis of a
  deflected pellet stream carrying a compressive load.
- Building it: the control problem, for real. A dynamic compression member is a column whose stiffness is a feedback
  law: pellets at km/s, deflector stations with finite field and finite sensing, a load that sways. First hard problem:
  the delay-differential dynamics of a stream (errors propagate downstream at pellet speed and come back around the
  loop). Made of: a multibody simulator with pellet-level resolution and a controller with a stability proof. At the
  end: a simulated space fountain that stays up through deflector failures, with a certified envelope.
- Opens: the Lofstrom loop, the orbital ring, the Supra-Jupiter shell at 100,000 km, and the stellar engine's
  "dynamic compression members extending behind the star" are all this one controller at different scales.

---

### 23. The beamrider network: smart pellets that home on the ship
- Source: "Beamrider Network", https://www.orionsarm.com/eg-article/460c3685cd4c4 (Drashner, 2002-08-10; amended 2019
  and 2025). "The Network uses arrays of mass beam projectors (also known as Boostbeams) to magnetically accelerate
  self-maneuvering 'smart dust' micropellets to near light speed and direct them toward a vessel equipped with a
  powerful magnetic plasma sail." Steve Bowers in tid=3540 (2018-05-03): "The 'smart pellets' used by OA's Beamriders
  are also capable of 'homing in' onto the target spacecraft, but the details of this process are somewhat beyond
  predictable technology."
- How far: network design is worked (cycler ships that never stop, booster stations at brown dwarfs and rogue planets,
  pods matched to passing ships every six months to three years; a canonical 0.124c crossing in 73 years). The pellet
  is the admitted hole. Bowers's own extension in the same thread: launch a thousand 1 kg probes and let them
  "assemble on route, like Legos."
- Building it: the pellet. A gram-scale object at 0.1c or more that must correct its course by metres over light-years:
  what it senses, what it pushes against (photon pressure from the beam laser, as in Kare's SailBeam, or Limbach's
  2018 self-guided beam), and how much cross-range it can buy. First hard problem: guidance with millinewton authority
  and a closing speed that gives you one look. At the end: a guidance law and an error budget for a pellet stream.
- Opens: a real interstellar architecture with no fuel on the ship; the en-route assembly problem is a swarm robotics
  problem at 0.1c that nobody has posed formally.

---

### 70. Supramundane worlds: a floor above Jupiter where gravity is one g
- Source: "Supramundane and Suprastellar Worlds", https://www.orionsarm.com/eg-article/4847416b8b0ad (AI Vin,
  2004-09-16; after Paul Birch). "he proposed creating a new surface above Jupiter at 100,000 km from Jupiter's center
  of mass, where gravity is felt at Earth standard. This surface would be suspended using so-called Mass Stream Technology."
- How far: Birch's JBIS papers have the statics. Catalogue 14 flagged the construction order as unmined; it still is.
- Building it: the erection sequence. Every intermediate state (one ring, a band, a lattice, a shell with a hole) has
  to be stable under find 22's controller. First hard problem: the first ring, alone, at 100,000 km, with nothing to brace against.
- Opens: a shell of 300 Earth-areas; and the general problem of building dynamically supported things incrementally.

---

### 34. Space runways
- Source: "Space Runways", https://www.orionsarm.com/eg-article/6026bf4b007c9 (Tardigrada, 2021-02-12). "The basic
  principle behind a space runway is that it is much easier to reach orbital altitude than to reach orbital altitude
  and orbital velocity. If a spacecraft is lifted up to orbital altitude even temporarily, it can dock with a space
  runway and then be accelerated by it (using the linear eddy current braking effect) to orbital velocity."
- How far: the concept (an orbiting track that trades its own momentum to a suborbital hopper and is reboosted
  electrically) with ring-sized variants as interplanetary accelerators. Heating of the eddy-current shoe at 7 km/s
  relative speed is not treated.
- Building it: the rendezvous and the brake. A vehicle with zero horizontal speed meets a track passing at orbital
  speed and must couple without touching. First hard problem: the thermal load in the reaction plate (the whole
  kinetic energy difference appears as heat in one of the two bodies). At the end: a sized runway for a 10 tonne hopper.
- Opens: launch with a sounding rocket; the orbital-ring idea in a form small enough to start.

---

### 32. Vacuum balloons, magnetic and momentum-stiffened
- Source: "Vacuum Balloons", https://www.orionsarm.com/eg-article/48586cc9eb91a (Liam Jones, rewritten 2025 from
  Drashner's 2004 original). "With magnetic pressure, the interior skin of the balloon is a charged superconducting
  solenoid, inflated by the magnetic pressure inside it ... With momentum pressure, two or more loops rotate at high
  velocity inside the envelope, serving as momentum-stiffened compression members."
- How far: two mechanisms and a pressure ceiling (the article puts the quench limit near 200 GPa). No mass budget: is
  the hoop plus its cryogenics lighter than the air it displaces at one atmosphere?
- Building it: that mass budget, with today's REBCO tape numbers, and a buckling analysis of a magnetically inflated
  membrane. At the end: the smallest vacuum balloon that floats, which is a thing one could then try to make.
- Opens: lighter-than-air without lifting gas, on Venus and Titan as well as Earth.

---

### 28. Gravity balloons: the friction of a spinning habitat inside an air-filled asteroid
- Source: https://www.orionsarm.com/forum/showthread.php?tid=629 (2014). The inventor, AlanSE, 2014-05-24: "Seriously,
  I've actually done this calculation. For a 2.3 km diameter, energy loss is around 700 W/m^2. Maaaybe you could
  tolerate this, and you'll just be feeding several kW per every inhabitant."
- How far: his fix is nested co-rotating "flow dividers" that step the velocity down in stages; Miller counters with a
  single shell; the helium-gap variant dies on the moving seal. The article (https://www.orionsarm.com/eg-article/54a180bebfacc)
  records the concept without the losses.
- Building it: Taylor-Couette flow at Reynolds numbers nobody has run (kilometre gaps, 100 m/s walls, many nested
  cylinders with free rotation rates). First hard problem: turbulence between freely rotating shells whose speeds are
  themselves unknowns. At the end: the power to keep a town spinning in open air, and the divider count that minimises it.
- Opens: the only large-habitat design that needs no structural shell; whether it works is a fluid dynamics result.
