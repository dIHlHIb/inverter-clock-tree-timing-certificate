# Timing a 59,048-transistor clock tree

*Written and checked with heavy use of AI systems. An AI reader separate from the author reviewed it and rewrote parts. No human expert or journal has reviewed it.*

In this ten-level inverter-tree model, every one of the 19,683 sinks crosses 500 mV exactly once per alternating clock edge, at most **275.648 ps** after the input crosses 500 mV. Every node reaches its new logic region by **300 ps from ramp start** and is ready for the next launch by **360 ps**.

| Input edge | Insertion range (ps) | All-sink skew at most (ps) | Sibling skew at most (ps) |
|---|---:|---:|---:|
| Rising | 111.611186–271.150025 | 159.538839 | 21.061051 |
| Falling | 112.229514–275.647392 | 163.417878 | 19.419125 |

One 520-row table relates input and output voltages for both polarities of an inverter. All 29,524 inverters use it. The electrical loads and timing bounds are recomputed at each depth. Receiver gates feed charge back to the driver, and siblings can move differently. Preserving timing information across stages puts the model inside a 280 ps insertion budget. Adding the ten local upper bounds would give 300.849727 and 305.699751 ps. A 100 ps global skew target remains unresolved. See [per-level results](RESULTS.md).

## Limits of the result

* Full ternary tree with ten inverting levels and lumped loads. The claim is specific to a 27 °C, 1 µm by 45 nm, BSIM4-derived equation model. There is no extracted interconnect or silicon validation.
* Fixed shunts of 9–11 fF per branch and 18–22 fF per leaf. Independent fixed gate offsets in [−30,30] mV per transistor. Ground at zero, local supplies in [980,1020] mV with speed at most 2 mV/ps. Injected current magnitude at most 5 µA per driven node.
* Ideal 0–1000 mV ramps in 25 ps, then hold. Input midpoint is 12.5 ps after launch. Alternate directions with each launch spacing in [360,500] ps. Start within 50 mV of the correct old nominal voltages. Logic means ≥800 or ≤200 mV. Ready means within 50 mV of the new nominal voltage through the next launch. A single threshold crossing allows motion in either direction elsewhere.
* These are universal bounds conditional on the equations and their enclosures. **The private device input is absent.** Public replay starts with combined inverter port bounds. Lean checks the composition and event arguments under local hypotheses. The device calculations, numerical tables, circuit interpretation and existence proof remain outside Lean.

## Replay

From the repository root, with Python 3.10 or newer and a C++17 compiler supporting signed overflow traps, run

```sh
python3 replay.py
```

The command checks file integrity, the shared and separate guards, the electrical and timing calculations, exact decimal tables and saved numerical summaries. It works offline. It writes only scratch products under `work/` apart from ordinary compiler or interpreter caches. Use LF line endings. The reference environment used Python 3.12, Clang and Lean 4.19.0 with matching prebuilt Mathlib.

* To include the conditional proofs in the same command, set `MATHLIB_ROOT` to the root of that built Mathlib checkout and put `lean` on PATH. Alternatively pass `--lean` with an existing `LEAN_PATH`. Absent those settings the command explicitly reports that Lean was skipped.
* Add `--synth` to regenerate both guards. Search is unnecessary for checking them.
* Only for readers already holding the specified private input, set `CARD` to its filename and add `--device` to rebuild all 168,000 device rectangles and compare both conversions with the public bounds. Add `--samples` to repeat the point and transient tests. These optional byte comparisons depend on the numerical environment. Keep the input and scratch directory private.

[Method and proof obligations](METHOD.md) · [Stress tests and evidence guide](EVIDENCE.md) · [Prior work](PRIOR.md) · [Code provenance](NOTICE.md)
