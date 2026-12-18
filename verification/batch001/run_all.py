"""Run the four independent verifiers; each writes its own JSON output."""
from pathlib import Path
import subprocess
import sys
root=Path(__file__).resolve().parent
for filename in ["verify_PH1_001.py","verify_PH1_014_023_067.py","verify_PH1_102_108_121.py","verify_PH1_126_128_133.py"]:
    p=subprocess.run([sys.executable,str(root/filename)],cwd=root,text=True,capture_output=True)
    (root/(filename+".log")).write_text(p.stdout+p.stderr)
    print(filename+": "+("PASS" if p.returncode==0 else "FAIL"))
    if p.returncode: raise SystemExit(p.returncode)
