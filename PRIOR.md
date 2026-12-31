# What is being reused

The engineering question is whether a single two-polarity voltage relation can survive ten levels of feedback through receiver charge, with different behavior on each branch, and still give useful timing. The specific evidence here is a checked example, with an explicit charge model, a 520-row relation, time bounds that tolerate retreat and a restart test. This is a focused comparison. It does not establish historical priority.

## Contracts and feedback

Analog design already treats loading as part of the interface. [Compositional Design of Analog Systems Using Contracts](https://www2.eecs.berkeley.edu/Pubs/TechRpts/2011/EECS-2011-49.html) treats interface assumptions and feedback circuits. [Saoud, Girard and Fribourg](https://lsv.ens-paris-saclay.fr/Publis/PAPERS/PDF/SGF-ecc18.pdf) distinguish weak and strong contract semantics for composing invariants in continuous time. The same logical issue occurs here. Simultaneous promises about the future of neighboring voltages would be circular. We use guard membership strictly before a tested time to compute instantaneous rate bounds, then discharge endpoint promises by depth. The charge calculation specifically keeps the child's dependence on the parent's derivative.

## Reachable sets and waveform bounds

[Yan and Greenstreet](https://www.cecs.uci.edu/~papers/aspdac08/pdf/p410_5A-3.pdf) develop circuit reachability with low-dimensional projections and face bounds. [Dang, Donzé and Maler](https://www-verimag.imag.fr/~tdang/Papers/fmcad04.pdf) consider sets of inputs in analog verification. [Althoff](https://archive.air.in.tum.de/Main/Publications/Althoff2014c.pdf) addresses compositional reachability of systems with nonlinear differential and algebraic constraints. [Ni and coauthors](https://mason.gmu.edu/~spudukot/Files/TCAD16.pdf) study eye diagrams, variation and jitter using macromodels. Our representation keeps an adjacent voltage relation, interval coefficients from solving the current balance, and implications between threshold times. It deliberately drops many correlations. The numerical comparison gives no ranking against these methods.

## Simulation relations and parameterised verification

A simulation relation compares allowed behaviors of systems. [Shali and coauthors](https://arxiv.org/abs/2209.01844) use that order to reason about implementations and series composition of linear dynamical systems. Here every concrete trajectory has to obey a collection of inequalities. We do not construct a bisimulation, or claim that each abstract trace has a physical realization. Numerical transient simulation is a separate diagnostic.

[Clarke, Grumberg and Jha](https://www.cs.cmu.edu/~emc/papers/Papers%20In%20Refereed%20Journals/Verifying%20Parameterized%20Networks.pdf) use a process invariant and network grammars for families of systems, including trees. Here the logical induction applies at arbitrary finite depth, while every electrical and temporal check for the headline number uses depth ten. There is no cutoff theorem extending that deadline to deeper trees. Repeated subtree specifications permit reuse of universal bounds even when actual trajectories differ.

## Static and formal timing

[McDonald and Bryant](https://cecs.uci.edu/~papers/compendium94-03/papers/1999/iccad99/pdffiles/10a_1.pdf) already combine symbolic functional and timing checks at transistor level. [Chung and Jiang](https://alcom.ee.ntu.edu.tw/assets/publications/dac12.pdf) use functional timing analysis to exclude false critical paths. [Ain and Hasan](https://ohasan.seecs.nust.edu.pk/Journals_25/Journals/MM-2024.pdf) use timed automata and model checking to verify gate-level timing. This clock has one path to each output and no path sensitization problem. The comparison here is between adding local bounds and retaining voltage schedules within the same electrical model. Scale, propagating timing windows and cancelling a common clock prefix are familiar ideas. We claim no speedup over a timing tool or guarantee for routed clocks.
