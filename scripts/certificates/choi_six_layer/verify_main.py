"""Replay the complete computer-assisted premise of the depth lower bound.

Run with unoptimized Python 3.10+ and a C++17 compiler (CXX or c++).
All proof comparisons are exact. The ordinary support recurrence is
implemented independently by two programs. No optimizer is needed.
"""
import os
from pathlib import Path
import shlex
import subprocess
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parent

def replay():
    if not __debug__:
        raise RuntimeError("The proof checkers require Python assertions enabled.")
    # The children must also have assertions enabled.
    env = {k:v for k,v in os.environ.items() if k != "PYTHONOPTIMIZE"}
    env["LC_ALL"]="C"
    compiler = shlex.split(env.get("CXX","c++"))
    if not compiler:
        raise ValueError("CXX is empty.")
    def run(args, capture=False):
        return subprocess.run(args,cwd=ROOT,env=env,check=True,
                              stdout=subprocess.PIPE if capture else None)
    with TemporaryDirectory(prefix="tree-frame-replay-") as d:
        tmp=Path(d)
        for source in ("local_envelope.cpp","verify_envelope_independent.cpp"):
            exe=tmp/Path(source).stem
            run([*compiler,"-std=c++17","-O3",source,"-o",str(exe)])
            if source=="local_envelope.cpp":
                output=run([str(exe)],capture=True).stdout
                if output != (ROOT/"local_envelope.txt").read_bytes():
                    raise AssertionError("Primary enumeration did not reproduce the archived text.")
                print("Primary C++ enumeration matches its archived output.",flush=True)
            else:
                run([str(exe),"local_envelope.txt"])
        for script in ("verify_local_envelope.py","verify_four_phase_envelope.py",
                       "verify_four_phase_independent.py","verify_grid_tolerance.py"):
            run([sys.executable,script])
    print("All finite premises of the four-bit certificate passed.",flush=True)

if __name__=="__main__":
    replay()
