"""Offline replay. The public numerical proof needs no device file."""
import argparse
import hashlib
import os
from pathlib import Path
import re
import shlex
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
E, W = Path("evidence"), Path("work")
PORTS, GUARD = E/"ports.txt", E/"inverter.guard"
PY = [sys.executable, "-B"]

def check(ok, msg):
    if not ok:
        raise RuntimeError(msg)

def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def check_files():
    for line in Path("SHA256SUMS").read_text().splitlines():
        value, path = line.split("  ", 1)
        check(digest(Path(path)) == value, "changed file " + path)

def run(args, data=None, batch=False):
    # Optional serial launcher for long workers on shared machines.
    prefix = shlex.split(os.environ.get("REPLAY_RUNNER", "")) if batch else []
    return subprocess.run(prefix+args, input=data, stdout=subprocess.PIPE, check=True).stdout

def build(name):
    exe = W/name
    run([os.environ.get("CXX","c++"), "-std=c++17", "-O3", "-ftrapv",
         "-fno-fast-math", "-ffp-contract=off", "-Ivendor", "-Ivendor/law",
         name+".cpp", "-o", exe])
    return exe

def replay():
    exe = build("Clock")
    expanded = W/"expanded"
    expanded.write_bytes(run(PY+["expand.py", GUARD]))
    for name, guard in [("clock",expanded),("separate",E/"separate.guard")]:
        got = run([exe, PORTS, "check", guard])
        check(got==(E/(name+".txt")).read_bytes(), "C++ mismatch " + name)
        print("PASS C++", name, flush=True)
    check(run(PY+["tables.py"])==Path("RESULTS.md").read_bytes(), "published decimals")
    print("PASS exact decimal conversions", flush=True)
    log = run(PY+["audit.py"], batch=True).decode()
    print(log.splitlines()[0])
    print(log.splitlines()[-1])
    check("Independent integer replay agrees" in log, "incomplete integer replay")
    check(run(PY+["stats.py", E/"pilot.csv", E/"search.csv"])==(E/"samples.txt").read_bytes(),
          "sample summary")
    print("PASS saved sample summary", flush=True)

def lean():
    root = os.getenv("MATHLIB_ROOT")
    paths = [W.resolve()]
    if root:
        lake = Path(root).resolve()/".lake"
        paths += [lake/"build/lib/lean", *sorted(lake.glob("packages/*/.lake/build/lib/lean"))]
    if os.getenv("LEAN_PATH"):
        paths.append(os.environ["LEAN_PATH"])
    os.environ["LEAN_PATH"] = os.pathsep.join(map(str,paths))
    os.environ["LEAN_NUM_THREADS"] = "1"
    output = b""
    for name in ("Tree", "Events"):
        src = Path(name+".lean")
        log = run(["lean", "-j1", "-DwarningAsError=true", "-o", W/(name+".olean"), src])
        output += log
        for theorem in re.findall(r"^theorem (\w+)",src.read_text(),re.M):
            pat = r"'Tree\."+theorem+r"' depends on axioms: \[([^\]]+)\]"
            hit = re.search(pat, " ".join(log.decode().split()))
            check(hit and set(hit[1].split(", ")) <= {"propext","Classical.choice","Quot.sound"},
                  "unexpected axioms for "+theorem)
    check(output.split()==(E/"lean.txt").read_bytes().split(), "Lean transcript")
    print("PASS conditional Lean results", flush=True)

def device(data):
    run(PY+["vendor/law/series.py"])
    temp = W/"chart"
    run([build("tiles"), "5", "3", temp], data, batch=True)
    check(digest(temp)=="97ac8254eba5578cfbdcfe7d68550ca4e0cf72da8051f9658278b0ee8a89988b",
          "per-device enclosure mismatch")
    check(run([build("export"),temp])==PORTS.read_bytes(), "C++ port mismatch")
    import audit
    audit.export_chart(temp, W/"ports")
    check(digest(W/"ports")==digest(PORTS), "Python port mismatch")
    print("PASS private device input through both port conversions", flush=True)

def synth():
    candidate, pooled = W/"candidate", W/"pooled"
    check(run([W/"Clock",PORTS,"make",candidate])==(E/"separate.txt").read_bytes(),"search")
    check(digest(candidate)==digest(E/"separate.guard"),"level guards")
    run([build("pool"), PORTS, candidate, pooled])
    check(digest(pooled)==digest(GUARD),"pooled guard")
    print("PASS regenerated guards", flush=True)

def samples(data):
    check(run([build("probe")],data)==(E/"probe.txt").read_bytes(), "device point checks")
    exe = build("stress")
    for mode, count, file in [("0","64","pilot.csv"),("6","128","search.csv")]:
        got = run([exe, GUARD, mode, count],data,batch=True)
        (W/file).write_bytes(got)
        check(got==(E/file).read_bytes(), "platform-sensitive numerical comparison " + file)
    print("PASS point checks and transient reproduction")

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--lean", action="store_true", help="require Lean 4.19 and built Mathlib")
    p.add_argument("--device", action="store_true", help="rebuild port bounds using CARD")
    p.add_argument("--samples", action="store_true", help="regenerate numerical samples using CARD")
    p.add_argument("--synth", action="store_true", help="regenerate the two guard witnesses")
    args = p.parse_args()
    check(__debug__, "Python assertions are required")
    os.chdir(ROOT)
    W.mkdir(exist_ok=True)
    os.environ.update(TL="27",TH="27",TMPDIR=str(W.resolve()),
                      CLANG_MODULE_CACHE_PATH=str(W.resolve()/"modules"))
    check_files()
    if args.device or args.samples:
        from feed import device_input
        data = device_input(os.environ["CARD"])
    if args.device:
        device(data)
    else:
        print("INPUT supplied combined inverter bounds. Private device step skipped.",flush=True)
    replay()
    if args.synth:
        synth()
    if args.lean or os.getenv("MATHLIB_ROOT"):
        lean()
    else:
        print("Lean skipped. Set MATHLIB_ROOT or use --lean with LEAN_PATH.")
    if args.samples:
        samples(data)
    print("PASS requested checks. The circuit-to-inequality argument requires review.")

if __name__ == "__main__":
    main()
