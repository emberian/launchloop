# From `04-claude-sf-and-untouched`

Collected 2026-11-27. See the note in README.md on what is reliable here.

### 8. The Ringworld is unstable, and so is everything else Niven built
MIT students chanted it at the 1971 Worldcon; Niven wrote attitude jets into the sequel.
- **Source.** `rec.arts.sf.science::Fb7vGn7MguQJ`, Erik Max Francis, 1996-08-01: "A solid Dyson sphere is not dynamically unstable (though it will still exhibit drifting as the original poster describes above if disturbed), but a Niven ring is dynamically unstable -- once disturbed, it will push itself off center more and more." `rec.arts.sf.written::EQ7JVxBTUZEJ`, Douglas Muir, 2001-06-14: "the puppeteers' Fleet of Worlds is unstable, and Niven should have known that."
- **Why not then.** Each megastructure got one linear-stability paper (rings, Klemperer rosettes, Dyson shells, Birch's orbital rings and "supramundane planets", the Smoke Ring gas torus) and no controller.
- **What changed.** Sum-of-squares and barrier-certificate synthesis; flexible-body dynamics on GPU; proof assistants with ODE flow libraries.
- **The crack.** For each structure: the equations of motion as a Lean object, a synthesised controller (the attitude jets), and a certificate of bounded excursion under a stated disturbance class, with the actuator budget as the output. The check: the certificate type-checks, and the uncontrolled model reproduces the published instability growth rate.
- **Opens.** A catalogue of megastructures ordered by the control authority they need, which is the first quantitative answer to "which of these could a civilisation actually hold together".

---

### 9. The Launch Loop
Keith Lofstrom's 1981 design: a 2,000 km iron ribbon at 14 km/s inside a magnetically deflected sheath, held at 80 km altitude by its own momentum, launching five-tonne vehicles at $3/kg.
- **Source.** launchloop.com (Lofstrom's wiki, 26,651 crawled pages, still edited in 2026); his 2017 paper there: "Lightning is an unsolved problem." and "The launch loop can be constructed with existing engineering" (sentence cut in my excerpt). `sci.space.tech::39dcca1d.1135780485@news.gte.net`, Robert Munck, 2000-10-05: "I suggested an idea like this on this group in the early '80s, as a variant on the Lofstrom Launch Loop ... They might be able to damp out instabilities more easily."
- **Why not then.** The structure is dynamically unstable at every scale and exists only under active control at kilohertz rates along 2,000 km; one engineer has carried the analysis alone for 45 years.
- **What changed.** The control problem is exactly the kind a distributed, formally specified controller on FPGAs is for.
- **The crack.** A full dynamic model (rotor, sheath, deflectors, cables, weather) on GPU; a distributed controller written once in Lean and lowered to RTL; a proof of stability for the linearised modes and falsification search over the nonlinear model. The check: the loop survives the failure cases on Lofstrom's own list (magnet section loss, rotor breach) in closed loop, or the search exhibits the one that kills it.
- **Opens.** Space fountains, orbital rings and any other "dynamic structure" (Forward's term): buildings that are standing only because a proof is running.
