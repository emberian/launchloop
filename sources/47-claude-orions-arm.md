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
